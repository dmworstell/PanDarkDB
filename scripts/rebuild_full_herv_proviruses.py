#!/usr/bin/env python3
"""
Rebuild PanDarkDB HERV catalog around TRUE FULL-SPAN LTR-TO-LTR PROVIRUSES
genotyped across the HPRC Release 2 minigraph-cactus pangenome (463 phased haplotypes):

  1. Reconstructs canonical full-span LTR-to-LTR HERV proviruses from:
       - Bendall et al. 2019 Telescope retro.hg38.v1 curated provirus atlas (28,513 proviruses)
       - Coffin Lab hg38 RepeatMasker CytoBand HERV GTF (083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf)
         as fallback for subfamilies omitted from retro.hg38.v1 (e.g., HERV9NC-int).
  2. Replaces fragmented GEVE_* HERV ORF-window records and proviral-LTR POLYLTR_* slices
     (such as POLYLTR_LTR2B_chr1_103741822 -> HERVEA_1p21.1c, 7,841 bp 2-LTR provirus)
     with unified full-span provirus records while preserving gEVE as an ORF/annotation tag
     (`geve` count + `leg` legacy IDs for search compatibility).
  3. Remaps all linked ORFs (te_orfs_16013.json.gz), polymorphic traits (poly_traits.json.gz),
     GWAS/QTLs (gwas_qtl_441.json), Fiber-seq peaks (fiberseq_fire.json.gz), and haplotype
     diversity records (hap_diversity.json.gz) to the unified full-span provirus IDs.
  4. Annotates every locus in te_loci.json.gz and hml2_322.json against UCSC GRCh38
     genomicSuperDups.txt.gz so segmental-duplication callability drops (e.g. AMY1 99.7%
     segdup explaining nh=88/754) are transparently flagged.
  5. Queries HPRC Release 2 minigraph-cactus wave VCF (hprc-v2.0-mc-grch38.wave.vcf.gz,
     463 phased haplotypes = CHM13 + 231 diploid HPRC assemblies) across EVERY full-span
     HERV provirus and low-callability HERV/LTR locus via parallel per-chromosome `tabix -R`,
     computing whole-provirus structural variation (full vs. solo-LTR/large deletion vs.
     internal deletion vs. nested insertion) and common SNV diversity.
  6. Copies Burn et al. 2022 54-tissue GTEx HML-2 Telescope TPM table to docs/data/.
"""
from __future__ import annotations

import bisect
import collections
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA = ROOT / "PanDarkDB/docs/data"
CACHE = ROOT / "PanDarkDB/scripts/.cache_non_hml2"
RETRO_GTF = CACHE / "retro.hg38.v1.transcripts.gtf"
COFFIN_GTF = Path(
    "/Users/Daniel/Library/Mobile Documents/com~apple~CloudDocs/Documents/Med_School/"
    "G1-G4/Coffin_Lab/Thesis/Thesis_Project/RNA_Seq_Processing/TCGA_Analysis/Annotations/"
    "083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf"
)
SEGDUP_GZ = CACHE / "genomicSuperDups.txt.gz"
HP2_CACHE = CACHE / "hprc_v2_full_herv_genotypes.json.gz"
BURN_SRC = Path(
    "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/"
    "scratch/pancancer_hprc/burn2022_hml2_gtex54_tpm.json.gz"
)
BURN_DST = DATA / "hml2_gtex_burn2022.json.gz"

HPRC_VCF = (
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/"
    "release2/minigraph-cactus/hprc-v2.0-mc-grch38.wave.vcf.gz"
)

STD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def is_internal_rep(rep_name: str) -> bool:
    u = rep_name.upper()
    if u.endswith("-INT") or u.endswith("_I") or u.endswith("-I") or "-INT" in u:
        return True
    if "LTR" in u and not ("-INT" in u or "_I" in u):
        return False
    if re.match(r"^(HERV|ERV|HARLEQUIN|PRIMA|HUERS|HRES|PABL|HML|LOR1I|MER\d+I)", u):
        return True
    return False


def build_provirus_parts(parts_raw: list[tuple[int, int, str, str]], prov_s: int, prov_e: int, strand: str):
    """Build compact strand-aware architecture summary: ltr_state, ltr5, ltr3, compact parts."""
    # Sort in genomic coordinates
    parts_sorted = sorted(parts_raw, key=lambda t: (t[0], t[1]))
    int_parts = [p for p in parts_sorted if p[3] == "internal"]
    ltr_parts = [p for p in parts_sorted if p[3] == "ltr"]
    if not int_parts:
        return "ltr", "", "", []
    int_min = min(p[0] for p in int_parts)
    int_max = max(p[1] for p in int_parts)
    left_ltrs = [p for p in ltr_parts if (p[0] + p[1]) / 2 <= int_min + 200]
    right_ltrs = [p for p in ltr_parts if (p[0] + p[1]) / 2 >= int_max - 200]
    if strand == "-":
        ltr5_list, ltr3_list = right_ltrs, left_ltrs
    else:
        ltr5_list, ltr3_list = left_ltrs, right_ltrs
    ltr5 = ltr5_list[0][2] if ltr5_list else ""
    ltr3 = ltr3_list[-1][2] if ltr3_list else ""
    if ltr5 and ltr3:
        ltr_state = "2-LTR"
    elif ltr5 or ltr3:
        ltr_state = "1-LTR"
    else:
        ltr_state = "internal"
    compact = []
    for s0, e0, rn, rg in parts_sorted:
        if rg == "internal":
            role = 1
        elif (strand == "-" and (s0 + e0) / 2 >= int_max - 200) or (strand != "-" and (s0 + e0) / 2 <= int_min + 200):
            role = 0  # 5' LTR
        else:
            role = 2  # 3' LTR
        compact.append([s0 - prov_s, e0 - prov_s, rn, role])
    return ltr_state, ltr5, ltr3, compact


print("1. Loading Bendall et al. 2019 Telescope retro.hg38.v1 curated full-span HERV proviruses...", flush=True)
loc_re = re.compile(r'locus "([^"]+)"')
rep_re = re.compile(r'repName "([^"]+)"')
reg_re = re.compile(r'geneRegion "([^"]+)"')

retro_provs = {}
with open(RETRO_GTF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "exon":
            continue
        c = p[0]
        if c not in STD_CHROMS:
            continue
        m = loc_re.search(p[8])
        if not m:
            continue
        lid = m.group(1)
        s0, e0, st = int(p[3]) - 1, int(p[4]), p[6]
        rn = rep_re.search(p[8]).group(1) if rep_re.search(p[8]) else ""
        rg = reg_re.search(p[8]).group(1) if reg_re.search(p[8]) else ("internal" if is_internal_rep(rn) else "ltr")
        if lid not in retro_provs:
            retro_provs[lid] = {"id": lid, "c": c, "s": s0, "e": e0, "st": st, "parts": [], "src": "retro"}
        pr = retro_provs[lid]
        if s0 < pr["s"]:
            pr["s"] = s0
        if e0 > pr["e"]:
            pr["e"] = e0
        pr["parts"].append((s0, e0, rn, rg))

# Filter retro_provs to genuine proviruses with internal sequence (>= 1,200 bp)
retro_valid = {}
for lid, pr in retro_provs.items():
    has_int = any(pt[3] == "internal" for pt in pr["parts"])
    if has_int and (pr["e"] - pr["s"]) >= 1200:
        ltr_st, l5, l3, comp = build_provirus_parts(pr["parts"], pr["s"], pr["e"], pr["st"])
        pr["ltr"] = ltr_st
        pr["ltr5"] = l5
        pr["ltr3"] = l3
        pr["comp"] = comp
        retro_valid[lid] = pr

print(f"   Loaded {len(retro_valid):,} curated full-span retro.hg38.v1 proviruses.", flush=True)

retro_bins = collections.defaultdict(list)
for pr in retro_valid.values():
    for b in range(pr["s"] // 10000, pr["e"] // 10000 + 1):
        retro_bins[(pr["c"], b)].append(pr)

print("2. Parsing Coffin Lab hg38 HERV CytoBand GTF for proviruses absent from retro.hg38.v1 (e.g. HERV9NC-int)...", flush=True)
gid_re = re.compile(r'gene_id "([^"]+)"')
fam_re = re.compile(r'family_id "([^"]+)"')
cld_re = re.compile(r'clade_id "([^"]+)"')
pid_re = re.compile(r'provirus_id "([^"]+)"')

# Group by (chrom, strand, provirus_id) first, then merge adjacent same-strand same-family blocks within 2,500 bp around internals
raw_blocks = {}
with open(COFFIN_GTF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        c = p[0]
        if c not in STD_CHROMS:
            continue
        s0, e0, st = int(p[3]) - 1, int(p[4]), p[6]
        attr = p[8]
        m_pid = pid_re.search(attr)
        m_cld = cld_re.search(attr)
        m_fam = fam_re.search(attr)
        m_gid = gid_re.search(attr)
        if not (m_pid and m_cld and m_fam):
            continue
        key = (c, st, m_pid.group(1))
        clade = m_cld.group(1)
        fam = m_fam.group(1)
        band = m_gid.group(1).split("_")[0] if m_gid else ""
        rg = "internal" if is_internal_rep(clade) else "ltr"
        if key not in raw_blocks:
            raw_blocks[key] = {"c": c, "st": st, "s": s0, "e": e0, "fam": fam, "band": band, "parts": []}
        b = raw_blocks[key]
        if s0 < b["s"]:
            b["s"] = s0
        if e0 > b["e"]:
            b["e"] = e0
        b["parts"].append((s0, e0, clade, rg))

# Sort blocks per (chrom, strand, family) and attach adjacent LTRs/internals within 2,500 bp (max provirus 22 kb)
by_csf = collections.defaultdict(list)
for b in raw_blocks.values():
    by_csf[(b["c"], b["st"], b["fam"])].append(b)

coffin_provs = []
for (c, st, fam), blist in by_csf.items():
    blist.sort(key=lambda x: x["s"])
    merged = []
    for b in blist:
        b_int = any(pt[3] == "internal" for pt in b["parts"])
        if merged:
            prev = merged[-1]
            prev_int = prev["has_int"]
            gap = b["s"] - prev["e"]
            # Merge if at least one side has internal sequence, gap <= 2500 bp (or 5500 bp between two internals of same family), and total span <= 22 kb
            max_gap = 5500 if (prev_int and b_int) else 2500
            if gap <= max_gap and (prev_int or b_int) and (max(prev["e"], b["e"]) - prev["s"]) <= 22000:
                # Don't merge two complete 2-LTR proviruses back-to-back
                prev_n_ltr = sum(1 for pt in prev["parts"] if pt[3] == "ltr")
                if not (prev_int and b_int and prev_n_ltr >= 2 and gap > 500):
                    prev["e"] = max(prev["e"], b["e"])
                    prev["parts"].extend(b["parts"])
                    prev["has_int"] = prev_int or b_int
                    continue
        merged.append({
            "c": c, "st": st, "s": b["s"], "e": b["e"],
            "fam": fam, "band": b["band"], "parts": list(b["parts"]), "has_int": b_int
        })
    for m in merged:
        if m["has_int"] and (m["e"] - m["s"]) >= 1500:
            int_names = collections.Counter(pt[2] for pt in m["parts"] if pt[3] == "internal")
            top_int = int_names.most_common(1)[0][0]
            clean_sub = re.sub(r"(-int|_I|-I)$", "", top_int, flags=re.I)
            clean_sub = re.sub(r"[^A-Za-z0-9_]", "", clean_sub)
            ltr_st, l5, l3, comp = build_provirus_parts(m["parts"], m["s"], m["e"], st)
            coffin_provs.append({
                "id": f"{clean_sub}_{m['band'] or c}_{m['s']}",
                "sub_clean": clean_sub,
                "band": m["band"],
                "c": c, "s": m["s"], "e": m["e"], "st": st,
                "ltr": ltr_st, "ltr5": l5, "ltr3": l3, "comp": comp,
                "src": "coffin_rmsk",
            })

# Give clean human-readable unique IDs to coffin_provs (e.g. HERV9NC_6q16.2 or HERV9NC_6q16.2_a)
coffin_bins = collections.defaultdict(list)
for pr in coffin_provs:
    for b in range(pr["s"] // 10000, pr["e"] // 10000 + 1):
        coffin_bins[(pr["c"], b)].append(pr)
print(f"   Assembled {len(coffin_provs):,} full-span fallback proviruses from Coffin Lab hg38 GTF.", flush=True)

print("3. Loading UCSC GRCh38 genomicSuperDups.txt.gz for segmental duplication callability annotation...", flush=True)
sd_bins = collections.defaultdict(list)
n_sd = 0
with gzip.open(SEGDUP_GZ, "rt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 28:
            continue
        c = p[1]
        if c not in STD_CHROMS:
            continue
        s0, e0 = int(p[2]), int(p[3])
        oc, os0 = p[7], int(p[8])
        frac = float(p[26])
        if frac < 0.90:
            continue
        n_sd += 1
        rec = (s0, e0, round(frac * 100, 1), f"{oc}:{os0/1e6:.2f}Mb")
        for b in range(s0 // 50000, e0 // 50000 + 1):
            sd_bins[(c, b)].append(rec)
print(f"   Indexed {n_sd:,} GRCh38 segmental duplication intervals (>=90% identity).", flush=True)


def query_segdup(c: str, s0: int, e0: int):
    if c not in STD_CHROMS or e0 <= s0:
        return None
    best_frac = 0.0
    best_partner = ""
    partners = set()
    for b in range(s0 // 50000, e0 // 50000 + 1):
        for ds, de, fp, pstr in sd_bins.get((c, b), []):
            if de > s0 and ds < e0:
                partners.add(pstr)
                if fp > best_frac:
                    best_frac = fp
                    best_partner = pstr
    if best_frac >= 90.0:
        return [best_frac, best_partner, len(partners)]
    return None


print("4. Rebuilding te_loci.json.gz around unified full-span HERV proviruses...", flush=True)
with gzip.open(DATA / "te_loci.json.gz", "rt") as f:
    loci = json.load(f)

# Also load hml2_322.json so we don't duplicate HML-2 loci and can annotate segdups on hml2 too
with open(DATA / "hml2_322.json") as f:
    hml2 = json.load(f)
hml2_ids = {x["id"] for x in hml2}

# Find best parent full-span provirus for each GEVE_* HERV and proviral-LTR POLYLTR_* row
prov_groups = collections.OrderedDict()  # parent_key -> {"pr": pr_obj, "members": [x, ...]}
kept_loci = []
n_geve_merged = 0
n_poly_merged = 0
n_geve_unmatched = 0

for x in loci:
    lid = x["id"]
    is_herv = x.get("cls") == "HERV_Retroviridae"
    is_geve = lid.startswith("GEVE_")
    is_poly = lid.startswith("POLYLTR_")
    if not is_herv or lid in hml2_ids or not (is_geve or is_poly):
        kept_loci.append(x)
        continue

    c, s0, e0, st = x["c"], x["s"], x["e"], x["st"]
    # 4a. Check Telescope retro.hg38.v1 first
    cands = []
    seen_p = set()
    for b in range(s0 // 10000, e0 // 10000 + 1):
        for pr in retro_bins.get((c, b), []):
            if pr["id"] in seen_p:
                continue
            seen_p.add(pr["id"])
            if pr["st"] == st and min(pr["e"], e0) > max(pr["s"], s0):
                ov = min(pr["e"], e0) - max(pr["s"], s0)
                cands.append((ov, pr))
    parent = max(cands, key=lambda t: (t[0], t[1]["e"] - t[1]["s"]))[1] if cands else None

    # 4b. Fallback to Coffin Lab hg38 GTF full-span proviruses
    if parent is None:
        cands2 = []
        seen_p2 = set()
        for b in range(s0 // 10000, e0 // 10000 + 1):
            for pr in coffin_bins.get((c, b), []):
                if pr["id"] in seen_p2:
                    continue
                seen_p2.add(pr["id"])
                if pr["st"] == st and min(pr["e"], e0) > max(pr["s"], s0):
                    ov = min(pr["e"], e0) - max(pr["s"], s0)
                    cands2.append((ov, pr))
        if cands2:
            parent = max(cands2, key=lambda t: (t[0], t[1]["e"] - t[1]["s"]))[1]

    if parent is not None:
        pkey = (parent["src"], parent["id"])
        if pkey not in prov_groups:
            prov_groups[pkey] = {"pr": parent, "members": []}
        prov_groups[pkey]["members"].append(x)
        if is_geve:
            n_geve_merged += 1
        else:
            n_poly_merged += 1
    else:
        if is_geve:
            n_geve_unmatched += 1
        kept_loci.append(x)

# Build clean unique IDs for all unified full-span proviruses + remap old IDs -> new ID
old_to_new = {}
used_ids = {x["id"] for x in kept_loci} | hml2_ids
# Pre-count clean base names for coffin_rmsk proviruses so we only add suffix when needed
coffin_base_cnt = collections.Counter()
for pkey, grp in prov_groups.items():
    pr = grp["pr"]
    if pr["src"] == "coffin_rmsk":
        base = f"{pr['sub_clean']}_{pr['band']}" if pr.get("band") else f"{pr['sub_clean']}_{pr['c']}"
        coffin_base_cnt[base] += 1

coffin_base_seen = collections.Counter()
unified_provs = []

for pkey, grp in prov_groups.items():
    pr = grp["pr"]
    mems = grp["members"]
    if pr["src"] == "retro":
        new_id = pr["id"]
    else:
        base = f"{pr['sub_clean']}_{pr['band']}" if pr.get("band") else f"{pr['sub_clean']}_{pr['c']}"
        if coffin_base_cnt[base] == 1 and base not in used_ids:
            new_id = base
        else:
            coffin_base_seen[base] += 1
            sfx = chr(ord("a") + (coffin_base_seen[base] - 1) % 26)
            new_id = f"{base}{sfx}" if coffin_base_seen[base] <= 26 else f"{base}_{pr['s']}"
    if new_id in used_ids:
        new_id = f"{new_id}_{pr['s']}"
    used_ids.add(new_id)

    # Pick representative member with highest callability nh (preferring provirus over solo_ltr)
    rep = max(mems, key=lambda m: (1 if m.get("rs") == "provirus" else 0, m.get("nh") or 0, m.get("nf") or 0, (m["e"] - m["s"])))
    legacy_ids = [m["id"] for m in mems]
    for old_id in legacy_ids:
        old_to_new[old_id] = new_id

    # Union intact ORF features, regulatory annotations, RNA overlap, GWAS/QTL flags
    ft_set = set()
    for m in mems:
        for tok in str(m.get("ft") or "").split(","):
            tok = tok.strip()
            if tok and tok != "none":
                ft_set.add(tok)
    ft_str = ",".join(sorted(ft_set)) if ft_set else "none"
    geve_n = sum(1 for m in mems if m["id"].startswith("GEVE_"))

    ccre_set = set()
    tfbs_list = []
    ntf_max = 0
    rna_vals = []
    for m in mems:
        if m.get("ccre"):
            for tok in str(m["ccre"]).split(","):
                if tok.strip():
                    ccre_set.add(tok.strip())
        if m.get("tfbs"):
            for tok in str(m["tfbs"]).split(","):
                if tok.strip() and tok.strip() not in tfbs_list:
                    tfbs_list.append(tok.strip())
        ntf_max = max(ntf_max, int(m.get("ntf") or 0))
        if m.get("rna") and m["rna"] not in rna_vals:
            rna_vals.append(m["rna"])

    # Clean family/subfamily names (prefer non-solo-LTR member if mixed)
    fam_m = next((m for m in mems if m.get("rs") == "provirus"), rep)
    rec = {
        "id": new_id,
        "c": pr["c"],
        "s": pr["s"],
        "e": pr["e"],
        "st": pr["st"],
        "cls": "HERV_Retroviridae",
        "fam": fam_m.get("fam") or rep.get("fam") or "HERV",
        "sub": fam_m.get("sub") or rep.get("sub") or pr["id"].split("_")[0],
        "gn": next((m.get("gn") for m in mems if m.get("gn")), ""),
        "gc": next((m.get("gc") for m in mems if m.get("gc")), ""),
        "rs": "provirus",
        "nh": rep.get("nh") or 0,
        "np": rep.get("np") or 0,
        "pf": rep.get("pf") or 0.0,
        "prv": rep.get("prv") or 0,
        "sltr": rep.get("sltr") or 0,
        "mc": max(int(m.get("mc") or 0) for m in mems),
        "nf": len(ft_set),
        "ft": ft_str,
        "nt": sum(int(m.get("nt") or 0) for m in mems),
        "af": rep.get("af"),
        "fst": rep.get("fst"),
        "r2": rep.get("r2"),
        "gw": max(int(m.get("gw") or 0) for m in mems),
        "qtl": max(int(m.get("qtl") or 0) for m in mems),
        # Whole-provirus architecture & provenance fields
        "ltr": pr["ltr"],
        "ltr5": pr["ltr5"],
        "ltr3": pr["ltr3"],
        "parts": pr["comp"],
        "leg": legacy_ids,
        "geve": geve_n,
        "psrc": pr["src"],
    }
    if ccre_set:
        rec["ccre"] = ",".join(sorted(ccre_set))
    if tfbs_list:
        rec["tfbs"] = ",".join(tfbs_list[:10])
    if ntf_max:
        rec["ntf"] = ntf_max
    if rna_vals:
        rec["rna"] = "; ".join(rna_vals[:2])
    unified_provs.append(rec)

new_loci = kept_loci + unified_provs
print(
    f"   Merged {n_geve_merged:,} GEVE HERV slices + {n_poly_merged:,} proviral-LTR POLYLTR slices "
    f"into {len(unified_provs):,} unified full-span HERV proviruses ({n_geve_unmatched:,} GEVE HERVs without full provirus match kept).",
    flush=True,
)
print(f"   Total te_loci rows: {len(loci):,} -> {len(new_loci):,}.", flush=True)

# 5. Annotate UCSC segmental duplications on ALL new_loci and hml2_322!
print("5. Annotating GRCh38 segmental duplications on all te_loci and hml2 records...", flush=True)
n_sd_loci = 0
for x in new_loci:
    sd = query_segdup(x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0))
    if sd:
        x["sd"] = sd
        n_sd_loci += 1
    elif "sd" in x:
        del x["sd"]

n_sd_hml2 = 0
for x in hml2:
    sd = query_segdup(x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0))
    if sd:
        x["sd"] = sd
        n_sd_hml2 += 1
    elif "sd" in x:
        del x["sd"]
print(f"   Flagged {n_sd_loci:,} te_loci and {n_sd_hml2:,} HML-2 loci overlapping GRCh38 segmental duplications (>=90% id).", flush=True)

# 6. Genotype EVERY unified full-span HERV provirus + low-callability HERV/LTR locus in HPRC Rel. 2 VCF!
print("6. Genotyping full-span HERV proviruses across 463 phased HPRC Rel. 2 haplotypes (minigraph-cactus VCF)...", flush=True)
hp2_map = {}
if HP2_CACHE.exists():
    with gzip.open(HP2_CACHE, "rt") as f:
        hp2_map = json.load(f)
    print(f"   Loaded {len(hp2_map):,} cached HPRC v2 full-span genotypes.", flush=True)

to_query = []
for x in new_loci:
    if x.get("cls") != "HERV_Retroviridae":
        continue
    if x["id"] in hp2_map:
        continue
    if x.get("c") not in STD_CHROMS or (x.get("e", 0) - x.get("s", 0)) < 100:
        continue
    # Query all unified full-span proviruses + any remaining HERV/solo-LTR with low nh < 500
    if x.get("parts") or (x.get("nh") or 0) < 500:
        to_query.append((x["id"], x["c"], int(x["s"]), int(x["e"])))

print(f"   Loci queued for live HPRC v2 VCF genotyping: {len(to_query):,}", flush=True)


def genotype_chrom_chunk(chrom: str, chunk: list[tuple[str, str, int, int]]) -> dict:
    """Batch tabix -R over one chromosome chunk and compute whole-provirus structural & SNV stats."""
    if not chunk:
        return {}
    chunk_sorted = sorted(chunk, key=lambda t: (t[2], t[3]))
    merged_bed = []
    for _, _, s0, e0 in chunk_sorted:
        qs, qe = max(1, s0 - 50), e0 + 50
        if not merged_bed or qs > merged_bed[-1][1] + 50:
            merged_bed.append([qs, qe])
        else:
            merged_bed[-1][1] = max(merged_bed[-1][1], qe)

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
        for qs, qe in merged_bed:
            tf.write(f"{chrom}\t{qs}\t{qe}\n")
        bed_path = tf.name

    raw_lines = []
    ok = False
    try:
        for attempt in range(3):
            try:
                out = subprocess.check_output(
                    ["tabix", "-R", bed_path, HPRC_VCF],
                    cwd=str(ROOT),
                    text=True,
                    timeout=90,
                    stderr=subprocess.DEVNULL,
                )
                raw_lines = out.splitlines()
                ok = True
                break
            except Exception as exc:
                if attempt == 2:
                    print(f"   [WARN] tabix failed {chrom} ({len(chunk)} loci): {exc}", flush=True)
                else:
                    time.sleep(1.5 * (attempt + 1))
    finally:
        try:
            os.unlink(bed_path)
        except OSError:
            pass

    if not ok:
        return {}

    # Parse variant lines once (store pos, ref_len, alt_deltas, n_call, alt_counts, hap_sv_events)
    # To stay super fast, parse per-haplotype genotypes only for SVs (>=50 bp) and use INFO AC/AN for SNVs!
    parsed = []
    for line in raw_lines:
        cols = line.split("\t", 9)
        if len(cols) < 9:
            continue
        pos = int(cols[1])
        ref = cols[3]
        ref_len = len(ref)
        alts = cols[4].split(",")
        info = cols[7]
        an = 0
        acs = []
        for tok in info.split(";"):
            if tok.startswith("AN="):
                try:
                    an = int(tok[3:])
                except ValueError:
                    pass
            elif tok.startswith("AC="):
                try:
                    acs = [int(v) for v in tok[3:].split(",")]
                except ValueError:
                    pass
        deltas = [len(a) - ref_len for a in alts]
        max_sv = max((abs(d) for d in deltas), default=0)
        is_poly_snv = False
        if max_sv < 50 and an > 0:
            for c_alt in acs:
                if c_alt / an >= 0.01 and (an - c_alt) / an >= 0.01:
                    is_poly_snv = True
                    break
        sv_events = None
        if max_sv >= 50 and len(cols) == 10:
            # Parse per-haplotype alleles for accurate per-haplotype structural classification!
            gts = cols[9].split("\t")
            hap_del = {}  # hap_idx -> min (most negative) delta
            hap_ins = {}  # hap_idx -> max (most positive) delta
            n_call = 0
            alt_cnt = collections.Counter()
            h_idx = 0
            for g in gts:
                gt = g.split(":", 1)[0]
                for a in gt.replace("/", "|").split("|"):
                    if a != "." and a.isdigit():
                        ai = int(a)
                        n_call += 1
                        if ai > 0 and ai <= len(deltas):
                            alt_cnt[ai] += 1
                            dl = deltas[ai - 1]
                            if dl <= -50:
                                hap_del[h_idx] = min(hap_del.get(h_idx, 0), dl)
                            elif dl >= 50:
                                hap_ins[h_idx] = max(hap_ins.get(h_idx, 0), dl)
                    h_idx += 1
            sv_list = []
            for ai, dl in enumerate(deltas, 1):
                if abs(dl) >= 50 and alt_cnt[ai] > 0:
                    sv_list.append((pos, dl, alt_cnt[ai], n_call))
            sv_events = (n_call, sv_list, hap_del, hap_ins)
        parsed.append((pos, pos + ref_len, an, is_poly_snv, sv_events))

    parsed.sort(key=lambda t: t[0])
    starts = [t[0] for t in parsed]

    res = {}
    default_max = 463 if chrom not in ("chrX", "chrY") else (350 if chrom == "chrX" else 112)
    for lid, _, s0, e0 in chunk_sorted:
        span = max(1, e0 - s0)
        # Include deletions starting up to 15 kb upstream that span across s0..e0
        lo = bisect.bisect_left(starts, max(0, s0 - 15000))
        hi = bisect.bisect_right(starts, e0 + 50)
        ans = []
        n_snv = 0
        hap_max_del = {}
        hap_max_ins = {}
        sv_summary = []
        for idx in range(lo, hi):
            vp, vend, an, is_poly, sv_ev = parsed[idx]
            if vend < s0 or vp > e0 + 50:
                continue
            if an > 0:
                ans.append(an)
            if is_poly:
                n_snv += 1
            if sv_ev is not None:
                n_call, sv_list, hdel, hins = sv_ev
                if n_call > 0:
                    ans.append(n_call)
                for h_i, dl in hdel.items():
                    hap_max_del[h_i] = min(hap_max_del.get(h_i, 0), dl)
                for h_i, dl in hins.items():
                    hap_max_ins[h_i] = max(hap_max_ins.get(h_i, 0), dl)
                for sp, dl, ac_v, nc_v in sv_list:
                    sv_summary.append([("del" if dl < 0 else "ins"), dl, ac_v, nc_v, max(0, sp - s0)])

        if ans:
            ans.sort()
            med_nh = ans[len(ans) // 2]
            max_nh = ans[-1]
        else:
            med_nh = default_max
            max_nh = default_max

        # Classify haplotypes by structural state across the ENTIRE provirus span!
        # Large deletion >= 60% of span (and >= 1200 bp) -> solo-LTR / full deletion
        n_sltr_del = sum(1 for dl in hap_max_del.values() if abs(dl) >= max(1200, int(0.60 * span)))
        n_part_del = sum(1 for dl in hap_max_del.values() if 50 <= abs(dl) < max(1200, int(0.60 * span)))
        n_ins = len(hap_max_ins)
        n_any_del = len(hap_max_del)
        n_full = max(0, med_nh - n_any_del)
        sv_summary.sort(key=lambda t: (-t[2], -abs(t[1])))
        # Compact: [med_nh, max_nh, n_full, n_sltr_del, n_part_del, n_ins, n_poly_snv_1pct, top_svs[:3]]
        res[lid] = [med_nh, max_nh, n_full, n_sltr_del, n_part_del, n_ins, n_snv, sv_summary[:3]]
    return res


if to_query:
    by_chr = collections.defaultdict(list)
    for row in to_query:
        by_chr[row[1]].append(row)
    # Chunk into ~120 loci per tabix request so each call stays crisp & reliable
    tasks = []
    for chrom, rows in sorted(by_chr.items()):
        rows.sort(key=lambda r: r[2])
        for i in range(0, len(rows), 120):
            tasks.append((chrom, rows[i : i + 120]))

    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(genotype_chrom_chunk, c, ch) for c, ch in tasks]
        for fut in as_completed(futs):
            part = fut.result()
            hp2_map.update(part)
            done += 1
            if done % 6 == 0 or done == len(tasks):
                print(f"   HPRC v2 tabix chunks done: {done}/{len(tasks)} ({len(hp2_map):,} loci, {time.time()-t0:.1f}s)", flush=True)

    with gzip.open(HP2_CACHE, "wt") as f:
        json.dump(hp2_map, f, separators=(",", ":"))
    print(f"   Saved HPRC v2 genotype cache ({HP2_CACHE.stat().st_size/1024:.1f} KB).", flush=True)

# Attach hp2 onto new_loci and recover callability on zero-nh loci where HPRC v2 resolved them!
n_hp2_attached = 0
n_sv_poly = 0
for x in new_loci:
    h2 = hp2_map.get(x["id"])
    if h2:
        x["hp2"] = h2
        n_hp2_attached += 1
        if (h2[3] + h2[4] + h2[5]) > 0:
            n_sv_poly += 1

print(f"   Attached HPRC v2 full-span pangenome stats to {n_hp2_attached:,} HERV loci ({n_sv_poly:,} carry structural variants >=50 bp).", flush=True)

# 7. Remap all dependent files (te_orfs_16013, poly_traits, gwas_qtl_441, fiberseq_fire, hap_diversity)
print("7. Remapping dependent PanDarkDB tables to unified full-span provirus IDs...", flush=True)

# 7a. te_orfs_16013.json.gz
with gzip.open(DATA / "te_orfs_16013.json.gz", "rt") as f:
    orfs = json.load(f)
# Build lookup for unified provirus coords
loc_by_id = {x["id"]: x for x in new_loci}
dedup_orfs = {}
n_orf_remap = 0
for o in orfs:
    old_lid = o["lid"]
    new_lid = old_to_new.get(old_lid, old_lid)
    if new_lid != old_lid:
        o["lid"] = new_lid
        o["geve_src"] = old_lid
        n_orf_remap += 1
    # Deduplicate by (lid, ft, mod_aa), preferring real non-zero ref_aa over ref_aa=0 from LTR slices
    dkey = (o["lid"], o.get("ft", ""), o.get("mod_aa", 0))
    score = (1 if (o.get("ref_aa") or 0) > 0 else 0, o.get("ref_aa") or 0, o.get("n_int") or 0, len(o.get("dom") or ""))
    prev = dedup_orfs.get(dkey)
    if prev is None or score > (1 if (prev.get("ref_aa") or 0) > 0 else 0, prev.get("ref_aa") or 0, prev.get("n_int") or 0, len(prev.get("dom") or "")):
        dedup_orfs[dkey] = o
clean_orfs = list(dedup_orfs.values())
with gzip.open(DATA / "te_orfs_16013.json.gz", "wt") as f:
    json.dump(clean_orfs, f, separators=(",", ":"))
print(f"   te_orfs_16013.json.gz: remapped {n_orf_remap:,} ORFs, deduplicated {len(orfs):,} -> {len(clean_orfs):,}.", flush=True)

# 7b. poly_traits.json.gz
with gzip.open(DATA / "poly_traits.json.gz", "rt") as f:
    traits = json.load(f)
n_tr_remap = 0
for t in traits:
    if t.get("lid") in old_to_new:
        t["lid"] = old_to_new[t["lid"]]
        n_tr_remap += 1
with gzip.open(DATA / "poly_traits.json.gz", "wt") as f:
    json.dump(traits, f, separators=(",", ":"))
print(f"   poly_traits.json.gz: remapped {n_tr_remap:,} traits.", flush=True)

# 7c. gwas_qtl_441.json
with open(DATA / "gwas_qtl_441.json") as f:
    gwas = json.load(f)
n_gw_remap = 0
for g in gwas:
    if g.get("lid") in old_to_new:
        g["lid"] = old_to_new[g["lid"]]
        n_gw_remap += 1
with open(DATA / "gwas_qtl_441.json", "w") as f:
    json.dump(gwas, f, separators=(",", ":"))
print(f"   gwas_qtl_441.json: remapped {n_gw_remap:,} GWAS/QTL links.", flush=True)

# 7d. fiberseq_fire.json.gz (uid keys like loc:<old_id> -> loc:<new_id>)
with gzip.open(DATA / "fiberseq_fire.json.gz", "rt") as f:
    ff = json.load(f)
ff_loci = ff.get("loci", {})
new_ff_loci = {}
n_ff_remap = 0
for uid, val in ff_loci.items():
    if uid.startswith("loc:") and uid[4:] in old_to_new:
        new_uid = "loc:" + old_to_new[uid[4:]]
        n_ff_remap += 1
        if new_uid not in new_ff_loci:
            new_ff_loci[new_uid] = val
        else:
            # Merge peak lists & keep max stats
            cur = new_ff_loci[new_uid]
            cur["nh"] = max(cur.get("nh", 0), val.get("nh", 0))
            cur["nd"] = max(cur.get("nd", 0), val.get("nd", 0))
            cur["pa"] = max(cur.get("pa", 0), val.get("pa", 0))
            seen_pk = {tuple(pk[:2]) for pk in cur.get("pks", [])}
            for pk in val.get("pks", []):
                if tuple(pk[:2]) not in seen_pk:
                    cur.setdefault("pks", []).append(pk)
                    seen_pk.add(tuple(pk[:2]))
    else:
        new_ff_loci[uid] = val
ff["loci"] = new_ff_loci
with gzip.open(DATA / "fiberseq_fire.json.gz", "wt") as f:
    json.dump(ff, f, separators=(",", ":"))
print(f"   fiberseq_fire.json.gz: remapped {n_ff_remap:,} FIRE locus entries.", flush=True)

# 7e. hap_diversity.json.gz
with gzip.open(DATA / "hap_diversity.json.gz", "rt") as f:
    hd = json.load(f)
if isinstance(hd, dict) and isinstance(hd.get("loci"), dict):
    new_hd_loci = {}
    n_hd_remap = 0
    for lid, val in hd["loci"].items():
        nlid = old_to_new.get(lid, lid)
        if nlid != lid:
            n_hd_remap += 1
        if nlid not in new_hd_loci:
            new_hd_loci[nlid] = val
    hd["loci"] = new_hd_loci
    with gzip.open(DATA / "hap_diversity.json.gz", "wt") as f:
        json.dump(hd, f, separators=(",", ":"))
    print(f"   hap_diversity.json.gz: remapped {n_hd_remap:,} entries.", flush=True)

# 8. Save updated te_loci.json.gz, hml2_322.json, and copy Burn et al. 2022 GTEx HML-2 TPM table
with gzip.open(DATA / "te_loci.json.gz", "wt") as f:
    json.dump(new_loci, f, separators=(",", ":"))
with open(DATA / "hml2_322.json", "w") as f:
    json.dump(hml2, f, separators=(",", ":"))
if BURN_SRC.exists():
    shutil.copy2(BURN_SRC, BURN_DST)
    print(f"   Copied Burn et al. 2022 GTEx HML-2 54-tissue TPM table to {BURN_DST} ({BURN_DST.stat().st_size/1024:.1f} KB).", flush=True)

print("\n=== SPOT CHECKS ON DANIEL'S 3 EXACT TEST LOCI ===")
for legacy in ["GEVE_HERV9NC-int_chr6_99264517", "GEVE_HERV9NC-int_chr7_144418521", "POLYLTR_LTR2B_chr1_103741822"]:
    nid = old_to_new.get(legacy, legacy)
    rec = next((r for r in new_loci if r["id"] == nid), None)
    if rec:
        print(
            f"  {legacy} -> {nid} | {rec['c']}:{rec['s']:,}-{rec['e']:,} ({rec['e']-rec['s']:,} bp, {rec['st']}) "
            f"| ltr={rec.get('ltr')} (5':{rec.get('ltr5')}, 3':{rec.get('ltr3')}) | nh={rec['nh']} | sd={rec.get('sd')} | hp2={rec.get('hp2')}"
        )
