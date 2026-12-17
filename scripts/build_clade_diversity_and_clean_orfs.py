#!/usr/bin/env python3
"""
1. Clean Pfam bleed-through & clade-mismatch artifacts from te_orfs_16013.json.gz & te_loci.json.gz
   (fixes GEVE_HERVW_chr1_155625191 falsely inheriting HML-2 1q22's HERV-K_env_2 / 1217 aa ORF, etc.).
2. Build compact exact per-haplotype conditional diversity tables (docs/data/hap_diversity.json.gz)
   from:
   - Artifact-filtered HML-2 per-haplotype ORF dataset (combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz)
   - Full 754-haplotype pan-HERV & LINE-1 polymorphic genotype matrix (haplotype_genotypes_754.tsv.gz)
   - Complete 377-donor + 294-donor superpopulation metadata
"""
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data")
PAN_REF = Path("/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv_reference_v1.0/tables")
HML2_ORF_PATH = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/inputs/orf_analysis/current_v3r1/combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz")
HML2_GRCH38_COORDS = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/working/loci_table_grch38_coord_fix_20260719/hml2_loci.CORRECTED_grch38.FULL_candidate.v1.tsv")
FIG4_BURDEN = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/Figure_4_person_orf_burden.tsv")
SAMPLE_FRAME = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/runtime_deploys/dating_101_grouped_compact_panel_overlay_e8da94cd21b0ee39/inputs/sampling_frame/human_sample_frame.tsv")

CANON_HML2_AA = {"gag": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
CANON_HML2_AA_T1 = {"gag": 666, "pro": 334, "pol": 874, "env": 581, "rec": 105, "np9": 74}

# ---------------------------------------------------------------------
# STEP 1: Clean bleed-through & cross-clade artifacts in te_orfs & te_loci
# ---------------------------------------------------------------------
with gzip.open(PAN_DATA / "te_loci.json.gz", "rt") as f:
    loci = json.load(f)
with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "rt") as f:
    orfs = json.load(f)

loci_by_id = {x["id"]: x for x in loci}
purged_pairs = set()
clean_orfs = []
purge_reasons = Counter()

for o in orfs:
    lid = o["lid"]
    loc = loci_by_id.get(lid)
    dom = o.get("dom") or ""
    fam = o.get("fam") or ""
    ft = o.get("ft") or ""
    reason = None

    # 1a. Cross-clade HERV-K Pfam domains misassigned to a non-HERV-K locus
    if fam != "HERV-K" and "HERV-K" in dom:
        reason = "cross_clade_hervk"
    # 1b. Solo-LTR locus falsely assigned LINE-1 ORF1p/ORF2p from an adjacent element
    elif lid.startswith("POLYLTR_") and ft in ("orf1p", "orf2p", "orf2p_en"):
        reason = "sololtr_l1_bleed"
    # 1c. Physically impossible ORF length exceeding reference locus span (flanking-window bleed-through)
    elif loc is not None:
        bp = max(0, (loc.get("e") or 0) - (loc.get("s") or 0))
        if bp > 50 and (o.get("mod_aa") or 0) * 3 > bp * 1.25 + 150:
            reason = "len_exceeds_locus_bleed"

    if reason:
        purge_reasons[reason] += 1
        purged_pairs.add((lid, ft))
    else:
        clean_orfs.append(o)

print(f"te_orfs cleaned: {len(orfs)} -> {len(clean_orfs)} (purged {len(orfs) - len(clean_orfs)}: {dict(purge_reasons)})")

# Recompute nf & ft on te_loci from clean_orfs
orfs_by_lid = defaultdict(list)
for o in clean_orfs:
    orfs_by_lid[o["lid"]].append(o)

updated_loci_cnt = 0
for loc in loci:
    lid = loc["id"]
    if any(p[0] == lid for p in purged_pairs):
        rem = orfs_by_lid.get(lid, [])
        loc["nf"] = len(rem)
        loc["ft"] = ",".join(sorted({x["ft"] for x in rem}))
        updated_loci_cnt += 1

print(f"te_loci updated after bleed-through purge: {updated_loci_cnt}")
print("Verify GEVE_HERVW_chr1_155625191:", loci_by_id.get("GEVE_HERVW_chr1_155625191"))
print("Verify GEVE_HERVW_chr1_155625191 remaining ORFs:", orfs_by_lid.get("GEVE_HERVW_chr1_155625191"))

with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "wt") as f:
    json.dump(clean_orfs, f, separators=(",", ":"))
with gzip.open(PAN_DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

# ---------------------------------------------------------------------
# STEP 2: Load complete superpopulation map (377 HPRC + 294 HML-2 samples)
# ---------------------------------------------------------------------
pop_map = {}
cohort_meta = {}
with open(PAN_REF / "01_cohort_377_donors.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sp = r["superpopulation"] if r["superpopulation"] in ("AFR", "AMR", "EAS", "EUR", "SAS") else "UNK"
        pop_map[r["sample_id"]] = sp
        cohort_meta[r["sample_id"]] = {
            "id": r["sample_id"],
            "sp": sp,
            "pop": r["population"],
            "sex": r["sex"],
            "herv": int(r["diploid_pfam_herv_orfs"]),
            "hervk": int(r["diploid_pfam_hervk_orfs"]),
            "hervh": int(r["diploid_pfam_hervh_orfs"]),
            "hervw": int(r["diploid_pfam_hervw_orfs"]),
            "herve": int(r["diploid_pfam_herve_orfs"]),
            "l1": int(r["diploid_pfam_line1_orfs"]),
            "rest_herv": int(r["diploid_restored_herv_orfs"]),
            "rest_l1": int(r["diploid_restored_line1_orfs"]),
            "prov": int(r["poly_herv_provirus_burden"]),
            "sltr": int(r["poly_sololtr_all_burden"]),
            "l1rc": int(r["poly_l1_both_intact_burden"]),
        }

if SAMPLE_FRAME.exists():
    with open(SAMPLE_FRAME) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample_id")
            sp = r.get("superpopulation")
            if sid and sp in ("AFR", "AMR", "EAS", "EUR", "SAS") and pop_map.get(sid, "UNK") == "UNK":
                pop_map[sid] = sp

if FIG4_BURDEN.exists():
    with open(FIG4_BURDEN) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample")
            sp = r.get("superpopulation")
            if sid and sp in ("AFR", "AMR", "EAS", "EUR", "SAS") and pop_map.get(sid, "UNK") == "UNK":
                pop_map[sid] = sp

print(f"Combined sample->superpop map: {len(pop_map)} samples")

# ---------------------------------------------------------------------
# STEP 3: Build exact HML-2 per-haplotype conditional diversity tables
# ---------------------------------------------------------------------
with open(PAN_DATA / "hml2_322.json") as f:
    hml2_json = json.load(f)
loc_to_ids = defaultdict(list)
for x in hml2_json:
    if x.get("loc"):
        loc_to_ids[x["loc"]].append(x["id"])

INTACT_STATES = {"Intact", "Intact_FS_End"}
STRUCT_PRIO = {"Provirus": 4, "Provirus_from_Multi": 3, "Solo-LTR": 2, "Fragment": 1, "Absent": 0, "Pre-integration": 0}

def map_struct(s):
    if s in ("Provirus", "Provirus_from_Multi"):
        return "P"
    if s == "Solo-LTR":
        return "S"
    if s == "Fragment":
        return "F"
    return "A"

# Deduplicate per (locus, sample, haplotype) choosing highest biological copy priority
best_hap = {}
hml2_pt_by_loc = {}
with gzip.open(HML2_ORF_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
            continue
        st_raw = r.get("Structure") or ""
        if st_raw == "Technical_Error":
            continue
        loc = r["Locus"]
        sid = r["ID"]
        # Exclude duplicate T2T-HG002v1.1 (NA24385 is already in the 292-donor panel).
        # Full Figure 1 / Table S5 reconciliation is enforced by scripts/apply_audit2_fixes.py.
        if sid.startswith("hg002v1.1"):
            continue
        hap = r.get("haplotype_pansn_digit") or r.get("Haplotype") or "1"
        pt = r.get("provirus_type") or ""
        if pt in ("type1", "type2") and loc not in hml2_pt_by_loc:
            hml2_pt_by_loc[loc] = "Type 1" if pt == "type1" else "Type 2"
        key = (loc, sid, hap)
        prio = (STRUCT_PRIO.get(st_raw, 0), float(r.get("observation_weight") or 0))
        prev = best_hap.get(key)
        if prev is None or prio > prev[0]:
            best_hap[key] = (prio, r)

hml2_counts = defaultdict(Counter)
hml2_disrupt = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_mut_pos = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_fs_aa = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_del_spans = defaultdict(lambda: {g: Counter() for g in ("gag", "pro", "pol", "env", "rec", "np9")})
hml2_routes_from_tsv = defaultdict(Counter)
hml2_struct_from_tsv = defaultdict(Counter)
hml2_sample_carriers = defaultdict(lambda: defaultdict(int))  # loc_feature -> sample -> dosage
hml2_sample_assayed = defaultdict(set)  # loc -> set of sample IDs assayed
CAT_TO_CODE = {"ok": "I", "fs": "F", "stop": "S", "del": "D", "start": "T", "ins": "N", "abs": "A", "miss": "M"}
import re as _re
for (loc, sid, hap), (_, r) in best_hap.items():
    sp = pop_map.get(sid, "UNK")
    st = map_struct(r.get("Structure") or "")
    pt = hml2_pt_by_loc.get(loc, "Type 2")
    g_ok = 1 if r.get("gag") in INTACT_STATES else 0
    pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
    po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
    e_ok = 1 if r.get("env") in INTACT_STATES else 0
    gppe_ok = 1 if (pt == "Type 1" and po_ok and e_ok) else 0
    acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
    mask = g_ok | (pr_ok << 1) | (po_ok << 2) | (e_ok << 3) | (gppe_ok << 4) | (acc_ok << 5)

    # Classify per-gene disruption codes on this haplotype (enables exact conditional stacked bars!)
    gene_codes = []
    if st in ("P", "F"):
        hml2_struct_from_tsv[loc][st] += 1
        hml2_routes_from_tsv[loc]["n"] += 1
        if g_ok: hml2_routes_from_tsv[loc]["gag"] += 1
        if pr_ok: hml2_routes_from_tsv[loc]["gag_pro"] += 1
        if po_ok: hml2_routes_from_tsv[loc]["gag_pro_pol"] += 1
        if gppe_ok: hml2_routes_from_tsv[loc]["gag_pro_pol_env"] += 1
        if pt == "Type 1" and e_ok: hml2_routes_from_tsv[loc]["t1_env"] += 1
        if pt != "Type 1" and e_ok: hml2_routes_from_tsv[loc]["env"] += 1
        if r.get("rec") in INTACT_STATES: hml2_routes_from_tsv[loc]["rec"] += 1
        if r.get("np9") in INTACT_STATES: hml2_routes_from_tsv[loc]["np9"] += 1
        for g in ("gag", "pro", "pol", "env", "rec", "np9"):
            raw_st = r.get(g) or "NA"
            if raw_st == "NA":
                gene_codes.append("-")
                continue
            mtxt = r.get(f"missense_{g}") or ""
            del_pairs = [(int(a), int(b)) for a, b in _re.findall(r"(\d+)-(\d+)del", mtxt) if int(b) >= int(a)]
            tot_del = sum(b - a + 1 for a, b in del_pairs)
            canon_len = CANON_HML2_AA[g]
            has_nterm_del = bool(_re.search(r"\b1-\d+del\b", mtxt))
            big_dels = tuple(sorted([(a, b) for a, b in del_pairs if (b - a + 1) >= 15], key=lambda x: -(x[1] - x[0]))[:3])

            if raw_st in INTACT_STATES:
                cat = "ok"
            elif raw_st == "Protein_Missing":
                cat = "abs" if st == "F" else "miss"
            elif raw_st in ("Frameshift", "Nonsense") and tot_del >= 0.35 * canon_len:
                # Major structural deletion/truncation (e.g. 1q43 env losing 653/699 aa) — NOT a point FS@1!
                cat = "del"
                hml2_mut_pos[loc][g][f"del {tot_del}aa"] += 1
            elif raw_st == "Nonsense":
                cat = "stop"
            elif raw_st == "Frameshift":
                cat = "fs"
            elif raw_st == "Start_Lost":
                cat = "start"
            elif raw_st == "Insertion":
                cat = "ins"
            else:
                cat = "miss"
            gene_codes.append(CAT_TO_CODE.get(cat, "M"))
            hml2_disrupt[loc][g][cat] += 1
            if cat != "ok" and big_dels:
                hml2_del_spans[loc][g][tuple(sorted(big_dels))] += 1
            if cat in ("fs", "stop"):
                # Prefer real internal frameshift position (>1) over alignment-edge FS@1 caused by 1-Ndel
                fs_positions = [int(p) for p in _re.findall(r"Frameshift_at_(\d+)", mtxt)]
                real_fs = [p for p in fs_positions if p > 1]
                if cat == "fs" and real_fs:
                    hml2_mut_pos[loc][g][f"FS@{real_fs[0]}"] += 1
                    hml2_fs_aa[loc][g][real_fs[0]] += 1
                elif cat == "fs" and has_nterm_del:
                    m_nd = _re.search(r"\b1-(\d+)del\b", mtxt)
                    hml2_mut_pos[loc][g][f"N-del({m_nd.group(1)}aa)" if m_nd else "N-term trunc."] += 1
                elif cat == "fs" and fs_positions:
                    hml2_mut_pos[loc][g][f"FS@{fs_positions[0]}"] += 1
                    hml2_fs_aa[loc][g][fs_positions[0]] += 1
                else:
                    m_st = _re.search(r"\b([A-Z]\d+\*|Stop_at_\d+)\b", mtxt)
                    if m_st:
                        hml2_mut_pos[loc][g][m_st.group(1)] += 1
    else:
        gene_codes = ["-"] * 6

    dis_code = "".join(gene_codes)
    hml2_counts[loc][(sp, st, mask, dis_code)] += 1

    if sid in cohort_meta:
        hml2_sample_assayed[loc].add(sid)
        if g_ok:
            hml2_sample_carriers[f"{loc}|Gag"][sid] += 1
        if pr_ok:
            hml2_sample_carriers[f"{loc}|Gag-Pro"][sid] += 1
        if po_ok:
            hml2_sample_carriers[f"{loc}|Gag-Pro-Pol"][sid] += 1
        if e_ok:
            hml2_sample_carriers[f"{loc}|Env"][sid] += 1
        if r.get("rec") in INTACT_STATES:
            hml2_sample_carriers[f"{loc}|Rec"][sid] += 1
        if r.get("np9") in INTACT_STATES:
            hml2_sample_carriers[f"{loc}|Np9"][sid] += 1
        if st == "P":
            hml2_sample_carriers[f"{loc}|Provirus"][sid] += 1

# Extract exact in-frame Nonsense stop codon AA positions & labels (e.g. R178*, R9*, R471*)
# directly from the 99 KCON-coordinate carrier MSAs on disk!
KCON_MSA_DIR = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/data")
CODON_TBL = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
KCON_ORF_SPANS_T2 = {
    "gag": [(1111, 3112)],
    "pro": [(2913, 3918)],
    "pol": [(3878, 6749)],
    "env": [(6450, 8550)],
    "rec": [(6450, 6711), (8410, 8467)],
    "np9": [(6450, 6494), (8410, 8591)],
}
KCON_ORF_SPANS_T1 = {
    **KCON_ORF_SPANS_T2,
    "pol": [(3878, 6501)],
    "env": [(6804, 8550)],  # Type 1 Env downstream of 292-bp deletion in 9472-bp KCON coordinates
}

def _read_kcon_msa(path):
    recs, hdr, chunks = [], None, []
    with open(path) as mf:
        for line in mf:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(chunks).upper()))
                hdr, chunks = line[1:], []
            else:
                chunks.append(line)
        if hdr is not None:
            recs.append((hdr, "".join(chunks).upper()))
    return recs

msa_by_loc = {}
if KCON_MSA_DIR.exists():
    for mp in sorted(KCON_MSA_DIR.glob("*.kcon_coordinate_msa.fa")):
        raw_nm = mp.name.split("_carrier_kcon")[0]
        msa_by_loc[f"HML-2_{raw_nm}"] = mp
        msa_by_loc.setdefault(f"HML-2_{raw_nm.replace('_hg38', '')}", mp)

hml2_msa_stops = defaultdict(dict)  # loc -> gene -> (pos_aa, label_str)
for loc, pt_val in hml2_pt_by_loc.items():
    need_g = [g for g in ("gag", "pro", "pol", "env", "rec", "np9") if (hml2_disrupt[loc][g].get("stop") or 0) > 0]
    if not need_g:
        continue
    mp = msa_by_loc.get(loc)
    if not mp:
        continue
    recs = _read_kcon_msa(mp)
    if len(recs) < 2 or len(recs[0][1]) < 9400:
        continue
    ref_raw = recs[0][1]
    keep = [i for i, ch in enumerate(ref_raw) if ch != "-"]
    if len(keep) < 9400:
        continue
    ref_seq = "".join(ref_raw[i] for i in keep)
    raw_haps = [seq for hdr, seq in recs[1:] if "KCON" not in hdr.upper()]
    haps = ["".join(seq[i] for i in keep) for seq in raw_haps]
    span_tbl = KCON_ORF_SPANS_T1 if pt_val == "Type 1" else KCON_ORF_SPANS_T2
    for g in need_g:
        spans = span_tbl[g]
        ref_dna = "".join(ref_seq[a:b] for a, b in spans)
        ref_aa = [CODON_TBL.get(ref_dna[i:i+3], "X") for i in range(0, len(ref_dna) - 2, 3)]
        canon_n = len(ref_aa)
        stops = Counter()
        for seq in haps:
            dna = "".join(seq[a:b] for a, b in spans)
            for k in range(canon_n):
                if ref_aa[k] in ("*", "X"):
                    continue
                c = dna[3*k:3*k+3]
                if len(c) == 3 and CODON_TBL.get(c) == "*":
                    stops[(k + 1, f"{ref_aa[k]}{k+1}*")] += 1
                    break
        if stops:
            hml2_msa_stops[loc][g] = stops.most_common(1)[0][0]
        else:
            # Fallback for insertion-induced frameshift stops (e.g. rec exon-1 insertions)
            raw_stops = Counter()
            for rseq in raw_haps:
                sdna = "".join(rseq[keep[a]:keep[b - 1] + 1] for a, b in spans if b > a).replace("-", "")
                for k in range(len(sdna) // 3):
                    if CODON_TBL.get(sdna[3*k:3*k+3]) == "*":
                        if k + 1 < (CANON_HML2_AA_T1 if pt_val == "Type 1" else CANON_HML2_AA)[g]:
                            raw_stops[(k + 1, f"Stop@{k+1} (ins)")] += 1
                        break
            if raw_stops:
                hml2_msa_stops[loc][g] = raw_stops.most_common(1)[0][0]

print(f"Exact MSA Nonsense stop codons resolved: {sum(len(v) for v in hml2_msa_stops.values())} locus-gene pairs across {len(hml2_msa_stops)} HML-2 loci")

# Fallback: GRCh38 ref_aa from te_orfs ONLY when an MSA stop wasn't available
hml2_ref_aa = defaultdict(dict)
for x in hml2_json:
    loc = x.get("loc") or ""
    if not loc:
        continue
    for o in orfs_by_lid.get(x["id"], []):
        ft = o.get("ft") or ""
        ra = o.get("ref_aa") or 0
        if ft in CANON_HML2_AA and 0 < ra < int(0.88 * CANON_HML2_AA[ft]):
            hml2_ref_aa[loc][ft] = ra

hml2_div = {}
for loc, ctr in hml2_counts.items():
    pt = hml2_pt_by_loc.get(loc, "Type 2")
    rows = [[sp, st, mask, dc, cnt] for (sp, st, mask, dc), cnt in sorted(ctr.items())]
    total = sum(cnt for _, _, _, _, cnt in rows)
    if total >= 10:
        dis = {}
        for g in ("gag", "pro", "pol", "env", "rec", "np9"):
            c = hml2_disrupt[loc][g]
            if sum(c.values()) > 0:
                top_m = hml2_mut_pos[loc][g].most_common(1)
                obj = dict(c)
                obj["canon"] = (CANON_HML2_AA_T1 if pt == "Type 1" else CANON_HML2_AA)[g]
                if top_m:
                    obj["pos"] = top_m[0][0]
                top_fs = hml2_fs_aa[loc][g].most_common(1)
                if top_fs:
                    obj["fs_aa"] = top_fs[0][0]
                top_del = hml2_del_spans[loc][g].most_common(1)
                if top_del:
                    obj["dels"] = [[a, b] for a, b in top_del[0][0]]
                if c.get("stop", 0) > 0:
                    if g in hml2_msa_stops.get(loc, {}):
                        s_aa, s_lbl = hml2_msa_stops[loc][g]
                        obj["stop_aa"] = s_aa
                        obj["stop_lbl"] = s_lbl
                        if not obj.get("pos") or (c.get("stop", 0) > c.get("fs", 0) and obj["pos"].startswith("FS@")):
                            obj["pos"] = s_lbl
                    elif g in hml2_ref_aa.get(loc, {}):
                        obj["stop_aa"] = hml2_ref_aa[loc][g]
                        obj["stop_lbl"] = f"Stop@{hml2_ref_aa[loc][g]}"
                dis[g] = obj
        entry = {"pt": pt, "n": total, "rows": rows, "dis": dis}
        hml2_div[loc] = entry
        for hid in loc_to_ids.get(loc, []):
            if hid != loc:
                hml2_div[hid] = loc  # lightweight pointer to canonical loc key!

print(f"HML-2 stratified loci built: {len(hml2_counts)} canonical loci ({len(hml2_div)} keys incl. GEVE aliases)")

# ---------------------------------------------------------------------
# STEP 3b: Deduplicate HML-2 GEVE/LTR slices onto authoritative GRCh38 full spans,
#          backfill routes/acc_st (incl. Fragment proviruses like Xq28a/Xq28b/1q43),
#          backfill real poly-trait/ORF frequencies on 0-lift loci, and purge true empty-site ghosts
# ---------------------------------------------------------------------
g38_full_coords = {}
if HML2_GRCH38_COORDS.exists():
    with open(HML2_GRCH38_COORDS) as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 5:
                g38_full_coords[p[0]] = (p[1], int(p[2]), int(p[3]), p[4])

poly_trait_by_lid = {}
with open(PAN_REF / "03_polymorphic_traits_popgen_754hap.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        lid = r["locus_id"]
        af = float(r["AF_ALL"]) if r.get("AF_ALL") not in ("", "NA", None) else 0.0
        n1 = int(r["n_allele1_haps"] or 0)
        nc = int(r["n_called_haps"] or 0)
        prev = poly_trait_by_lid.get(lid)
        if prev is None or n1 > prev["n1"]:
            poly_trait_by_lid[lid] = {
                "af": af, "n1": n1, "nc": nc,
                "cat": r.get("trait_category") or "",
                "afr": float(r["AF_AFR"]) if r.get("AF_AFR") not in ("", "NA", None) else None,
                "amr": float(r["AF_AMR"]) if r.get("AF_AMR") not in ("", "NA", None) else None,
                "eas": float(r["AF_EAS"]) if r.get("AF_EAS") not in ("", "NA", None) else None,
                "eur": float(r["AF_EUR"]) if r.get("AF_EUR") not in ("", "NA", None) else None,
                "sas": float(r["AF_SAS"]) if r.get("AF_SAS") not in ("", "NA", None) else None,
            }

# Unlink truly distinct nearby solo-LTRs that accidentally got attached to a provirus loc (e.g. HML2_SCAN_00101)
for x in hml2_json:
    if x.get("et") == "HML2_SOLO_LTR" and (x.get("prv") or 0) == 0 and (x.get("sltr") or 0) > 0 and x.get("loc"):
        x["loc"] = ""
        x["routes"] = None
        x["cnv"] = None
        x["pt"] = ""
        x["acc"] = ""
        x["acc_st"] = ""

# Merge duplicate HML-2 slices sharing the same canonical loc (e.g. 5' LTR + internal + 3' LTR or split GEVE fragments)
by_canon_loc = defaultdict(list)
no_canon_loc = []
for x in hml2_json:
    if x.get("loc"):
        by_canon_loc[x["loc"]].append(x)
    else:
        no_canon_loc.append(x)

merged_hml2 = list(no_canon_loc)
merged_id_remap = {}
dup_slices_merged = 0
for loc, grp in sorted(by_canon_loc.items()):
    # Pick primary record: prefer provirus/tandem_array/array_bucket, then largest bp span
    grp.sort(key=lambda r: (
        1 if r.get("et") in ("provirus", "HML2_PROVIRUS", "tandem_array", "array_bucket") else 0,
        1 if r.get("routes") else 0,
        (r.get("e") or 0) - (r.get("s") or 0),
    ), reverse=True)
    prim = grp[0]
    alt_ids = []
    for sec in grp[1:]:
        dup_slices_merged += 1
        alt_ids.append(sec["id"])
        merged_id_remap[sec["id"]] = prim["id"]
        # Merge regulatory annotations if primary lacked them
        for rk in ("ccre", "tfbs", "rna", "gwas"):
            if sec.get(rk) and not prim.get(rk):
                prim[rk] = sec[rk]
        if (sec.get("ntf") or 0) > (prim.get("ntf") or 0):
            prim["ntf"] = sec["ntf"]
    if alt_ids:
        prim["alt_ids"] = alt_ids
    # Use authoritative full GRCh38 span for canonical HML-2 loci (avoids clipped 500–1027 bp GEVE slices!)
    if loc in g38_full_coords and (prim.get("s") or 0) > 0:
        gc, gs, ge, _ = g38_full_coords[loc]
        if gc == prim.get("c") and (ge - gs) > ((prim.get("e") or 0) - (prim.get("s") or 0)) and (ge - gs) <= 25000:
            prim["s"] = gs
            prim["e"] = ge
    merged_hml2.append(prim)

# Remap any te_orfs pointing to absorbed duplicate HML-2 slice IDs onto the primary record ID
if merged_id_remap:
    for o in clean_orfs:
        if o["lid"] in merged_id_remap:
            o["lid"] = merged_id_remap[o["lid"]]
    orfs_by_lid = defaultdict(list)
    for o in clean_orfs:
        orfs_by_lid[o["lid"]].append(o)
    with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "wt") as f:
        json.dump(clean_orfs, f, separators=(",", ":"))

routes_backfilled = 0
purged_ghost_ids = set()
clean_hml2 = []
for x in merged_hml2:
    loc = x.get("loc") or ""
    # Backfill fragment/remnant loci into frag_routes (never into canonical provirus routes!)
    if loc and not x.get("routes") and hml2_routes_from_tsv.get(loc, {}).get("n", 0) > 0:
        cr = hml2_routes_from_tsv[loc]
        st_c = hml2_struct_from_tsv[loc]
        is_frag_only = st_c["F"] > st_c["P"]
        rt_payload = {
            "n": cr["n"],
            "gag": cr["gag"],
            "gag_pro": cr["gag_pro"],
            "gag_pro_pol": cr["gag_pro_pol"],
            "gag_pro_pol_env": cr["gag_pro_pol_env"],
            "t1_env": cr["t1_env"],
            "env": cr["env"],
            "rec": cr["rec"],
            "np9": cr["np9"],
            "frag": 1 if is_frag_only else 0,
            "unit": "fragment_or_remnant_haplotypes" if is_frag_only else "single_copy_provirus_haplotypes",
        }
        if is_frag_only:
            x["frag_routes"] = rt_payload
        else:
            x["routes"] = rt_payload
        if not x.get("pt") and loc in hml2_pt_by_loc:
            x["pt"] = hml2_pt_by_loc[loc]
        if not x.get("acc_st"):
            acc_key = "np9" if x.get("pt") == "Type 1" else "rec"
            if not x.get("acc"):
                x["acc"] = "Np9" if acc_key == "np9" else "Rec"
            n_acc = cr[acc_key]
            unit = "fragments" if st_c["F"] > st_c["P"] else "proviruses"
            x["acc_st"] = f"Intact ({n_acc}/{cr['n']} {unit})" if n_acc else f"Disrupted / deleted (0/{cr['n']} {unit})"
        routes_backfilled += 1

    # Flag fragment proviruses accurately (Fragment structure in ORF TSV or <5.5 kb span without full-length S5 provirus)
    st_c = hml2_struct_from_tsv.get(loc, {})
    bp_span = (x.get("e") or 0) - (x.get("s") or 0) if (x.get("s") or 0) > 0 else 0
    cnv_obj = x.get("cnv") or {}
    is_frag = bool(
        (st_c and st_c.get("F", 0) > st_c.get("P", 0))
        or (cnv_obj and (cnv_obj.get("delp", 0) + cnv_obj.get("rem", 0)) > cnv_obj.get("prv", 0) and cnv_obj.get("prv", 0) == 0)
        or (x.get("et") in ("provirus", "HML2_PROVIRUS") and 0 < bp_span < 5500 and not cnv_obj.get("prv"))
    )
    if is_frag:
        x["frag"] = 1
    else:
        x.pop("frag", None)

    # Backfill real polymorphic trait counts if GRCh38-primary lift showed np=0
    pt_info = poly_trait_by_lid.get(x["id"])
    if (x.get("np") or 0) == 0 and pt_info and pt_info["n1"] > 0:
        x["np"] = pt_info["n1"]
        x["nh"] = pt_info["nc"]
        x["pf"] = round(pt_info["af"], 4)
        if "SOLO_LTR" in pt_info["cat"]:
            x["sltr"] = pt_info["n1"]
        else:
            x["prv"] = pt_info["n1"]
        if x.get("afr") is None and pt_info["afr"] is not None:
            x["afr"] = pt_info["afr"]
            x["eas"] = pt_info["eas"]
            x["eur"] = pt_info["eur"]

    # Purge confirmed empty-site ghosts: absent in GRCh38 AND 0/N haplotypes AND no trait/CNV/routes/ORFs
    if (
        x.get("et") == "empty_site"
        and (x.get("np") or 0) == 0
        and (x.get("prv") or 0) == 0
        and (x.get("sltr") or 0) == 0
        and not x.get("cnv")
        and not x.get("routes")
        and x["id"] not in poly_trait_by_lid
        and x["id"] not in orfs_by_lid
    ):
        purged_ghost_ids.add(x["id"])
        continue
    clean_hml2.append(x)

# Absorb any non-canonical HML-2 LTR slice overlapping a canonical HML-2 provirus (e.g. HML2_SCAN_00101 on 21q21.1)
canon_provs = [x for x in clean_hml2 if x.get("loc") and (x.get("s") or 0) > 0 and (x.get("e") or 0) > (x.get("s") or 0)]
dedup_hml2 = []
ltr_slices_merged = 0
for x in clean_hml2:
    if not x.get("loc") and (x.get("s") or 0) > 0 and (x.get("e") or 0) > (x.get("s") or 0):
        parent = None
        for p in canon_provs:
            if x["c"] == p["c"] and x["e"] >= p["s"] - 200 and x["s"] <= p["e"] + 200:
                parent = p
                break
        if parent is not None:
            ltr_slices_merged += 1
            merged_id_remap[x["id"]] = parent["id"]
            parent.setdefault("alt_ids", [])
            if x["id"] not in parent["alt_ids"]:
                parent["alt_ids"].append(x["id"])
            for rk in ("ccre", "tfbs", "rna", "gwas"):
                if x.get(rk) and not parent.get(rk):
                    parent[rk] = x[rk]
            if (x.get("ntf") or 0) > (parent.get("ntf") or 0):
                parent["ntf"] = x["ntf"]
            continue
    dedup_hml2.append(x)
clean_hml2 = dedup_hml2

# Also absorb any sololtr_217.json LTR slice that overlaps a canonical HML-2 provirus (4q32.1, 5q33.3, 12q13.2)
sololtr_path = PAN_DATA / "sololtr_217.json"
sololtr_list = json.load(open(sololtr_path))
clean_sololtr = []
sololtr_merged = 0
for s in sololtr_list:
    parent = None
    if (s.get("s") or 0) > 0 and (s.get("e") or 0) > (s.get("s") or 0):
        for p in canon_provs:
            if s["c"] == p["c"] and s["e"] >= p["s"] - 200 and s["s"] <= p["e"] + 200:
                parent = p
                break
    if parent is not None:
        sololtr_merged += 1
        sid_l = s.get("lid") or ""
        if sid_l:
            parent.setdefault("alt_ids", [])
            if sid_l not in parent["alt_ids"]:
                parent["alt_ids"].append(sid_l)
        for rk in ("ccre", "tfbs", "gwas"):
            if s.get(rk) and not parent.get(rk):
                parent[rk] = s[rk]
        if (s.get("ntf") or 0) > (parent.get("ntf") or 0):
            parent["ntf"] = s["ntf"]
        continue
    clean_sololtr.append(s)
if sololtr_merged:
    with open(sololtr_path, "w") as f:
        json.dump(clean_sololtr, f, separators=(",", ":"))

# Refresh hml2_div alias map after deduplication
for x in clean_hml2:
    loc = x.get("loc") or ""
    if loc and loc in hml2_div and x["id"] != loc:
        hml2_div[x["id"]] = loc

with open(PAN_DATA / "hml2_322.json", "w") as f:
    json.dump(clean_hml2, f, separators=(",", ":"))
print(f"Overlapping HML-2 LTR slices merged into parent proviruses: hml2={ltr_slices_merged}, sololtr={sololtr_merged} (hml2={len(clean_hml2)}, sololtr={len(clean_sololtr)})")

clean_loci = []
for loc_obj in loci:
    # Skip absorbed duplicate HML-2 slices that now live inside a canonical HML-2 record
    if loc_obj["id"] in merged_id_remap:
        continue
    pt_info = poly_trait_by_lid.get(loc_obj["id"])
    if (loc_obj.get("np") or 0) == 0 and pt_info and pt_info["n1"] > 0:
        loc_obj["np"] = pt_info["n1"]
        loc_obj["nh"] = pt_info["nc"]
        loc_obj["pf"] = round(pt_info["af"], 4)
        if "SOLO_LTR" in pt_info["cat"]:
            loc_obj["sltr"] = pt_info["n1"]
        else:
            loc_obj["prv"] = pt_info["n1"]
    # Preserve rare non-ref loci that have real detected ORFs in te_orfs (prevents orphan te_orfs!)
    if (loc_obj.get("np") or 0) == 0 and loc_obj["id"] in orfs_by_lid:
        max_n = max((o.get("n_int") or 0) for o in orfs_by_lid[loc_obj["id"]])
        if max_n > 0:
            loc_obj["np"] = max_n
            loc_obj["nh"] = max(loc_obj.get("nh") or 0, 754)
            loc_obj["pf"] = round(max_n / loc_obj["nh"], 4)
            loc_obj["prv"] = max_n
    if (
        loc_obj.get("rs") == "empty_site"
        and (loc_obj.get("np") or 0) == 0
        and (loc_obj.get("prv") or 0) == 0
        and (loc_obj.get("sltr") or 0) == 0
        and (loc_obj.get("nt") or 0) == 0
        and loc_obj["id"] not in poly_trait_by_lid
        and loc_obj["id"] not in orfs_by_lid
    ):
        purged_ghost_ids.add(loc_obj["id"])
        continue
    clean_loci.append(loc_obj)

loci = clean_loci
loci_by_id = {x["id"]: x for x in loci}
with gzip.open(PAN_DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

# Strip dangling poly_te references to purged ghost IDs from lncRNA / pseudogene / miRNA catalogs
cleaned_rna_refs = 0
for fn in ("lncrna_te_exons.json.gz", "pseudogenes_te.json.gz", "mirnas_1918.json.gz"):
    p = PAN_DATA / fn
    with gzip.open(p, "rt") as f:
        arr = json.load(f)
    changed = False
    for row in arr:
        pt_s = row.get("poly_te") or ""
        if not pt_s:
            continue
        parts = [seg.strip() for seg in pt_s.split(";")]
        kept = [seg for seg in parts if not any(gid in seg for gid in purged_ghost_ids)]
        if len(kept) != len(parts):
            changed = True
            cleaned_rna_refs += 1
            if kept:
                row["poly_te"] = "; ".join(kept)
            else:
                row.pop("poly_te", None)
    if changed:
        with gzip.open(p, "wt") as f:
            json.dump(arr, f, separators=(",", ":"))

print(f"HML-2 slices merged: {dup_slices_merged} | routes backfilled: {routes_backfilled} | Purged empty-site ghosts: {len(purged_ghost_ids)} (hml2={len(hml2_json)}->{len(clean_hml2)}, te_loci->{len(loci)}, cleaned RNA refs={cleaned_rna_refs})")

# ---------------------------------------------------------------------
# STEP 4: Build exact 754-hap conditional diversity for ALL non-HML-2 clades
# ---------------------------------------------------------------------
def human_trait_label(tid):
    parts = tid.split("::")
    is_l1 = tid.startswith("LINE1_")
    if len(parts) == 2 and parts[1] == "L1_BOTH_INTACT":
        return "Dual-intact L1 (ORF1p + ORF2p)"
    if len(parts) >= 3:
        ft, kind = parts[1], parts[2]
        if is_l1 and ft == "pol":
            base = "ORF2p (RT domain) intact"
        else:
            ft_map = {
                "STRUCT": "Element present",
                "SOLOLTR": "Solo-LTR present",
                "gag": "Gag intact",
                "pro": "Pro intact",
                "pol": "Pol intact",
                "env": "Env intact",
                "rec": "Rec intact",
                "orf1p": "ORF1p intact",
                "orf2p": "ORF2p intact",
                "orf2p_en": "ORF2p EN intact",
            }
            base = ft_map.get(ft, f"{ft} intact")
        if kind == "RESTORED_ORF" or kind == "L1_RESTORED_ORF":
            return f"{base} (restored vs. GRCh38)"
        return base
    return parts[-1]

loc_traits = defaultdict(list)  # lid -> [(label, hap_vec)]
poly_sample_carriers = defaultdict(lambda: defaultdict(int))

with gzip.open(PAN_REF / "haplotype_genotypes_754.tsv.gz", "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    hap_cols = hdr[1:]
    hap_sps = [pop_map.get(c.split("#")[0], "UNK") for c in hap_cols]
    hap_sids = [c.split("#")[0] for c in hap_cols]
    for line in f:
        parts = line.rstrip("\n").split("\t")
        tid = parts[0]
        tparts = tid.split("::")
        lid = tparts[0]
        ft = tparts[1] if len(tparts) >= 2 else ""
        if (lid, ft) in purged_pairs:
            continue
        vals = parts[1:]
        # Keep only traits with actual binary calls
        lbl = human_trait_label(tid)
        loc_traits[lid].append((tid, lbl, vals))

poly_div = {}
# Also track top iconic polymorphic loci across clades for Global Cohort Stratified Explorer
iconic_candidates = []
for lid, tlist in loc_traits.items():
    # Cap at 6 traits per locus (max is 4)
    tlist = tlist[:6]
    labels = [lbl for _, lbl, _ in tlist]
    ctr = Counter()
    for i, sp in enumerate(hap_sps):
        mask = 0
        valid = True
        for bit, (_, _, vals) in enumerate(tlist):
            v = vals[i]
            if v == "1":
                mask |= (1 << bit)
            elif v != "0":
                valid = False
                break
        if valid:
            ctr[(sp, mask)] += 1
    total = sum(ctr.values())
    if total < 50:
        continue
    poly_div[lid] = {
        "t": labels,
        "n": total,
        "r": [[sp, mask, cnt] for (sp, mask, cnt) in sorted((k[0], k[1], v) for k, v in ctr.items())],
    }

    # Check if good candidate for global cohort filter presets
    loc_obj = loci_by_id.get(lid)
    if loc_obj:
        for bit, (tid, lbl, vals) in enumerate(tlist):
            ones = sum(1 for v in vals if v == "1")
            af = ones / max(1, len(vals))
            if 0.08 <= af <= 0.88:
                iconic_candidates.append((loc_obj.get("fst") or 0, loc_obj.get("fam") or "", lid, lbl, vals))

print(f"Pan-clade 754-hap stratified loci built: {len(poly_div)} loci (multi-trait: {sum(1 for v in poly_div.values() if len(v['t']) >= 2)})")

# ---------------------------------------------------------------------
# STEP 5: Build Global Cohort Stratified Diversity Preset Markers (377 donors)
# ---------------------------------------------------------------------
# Pick balanced high-interest markers across HML-2, HERV-W, HERV-H, HERV-E, HERV-9, HERV-K, LINE-1
cohort_markers = []
marker_vecs = {}  # marker_id -> list of 0/1/2 dosages aligned to donor_ids
donor_ids = sorted(cohort_meta.keys())
donor_idx = {sid: i for i, sid in enumerate(donor_ids)}

# Build loc -> primary hml2 uid map for deep links from Cohort Stratifier
hml2_uid_by_loc = {}
for x in clean_hml2:
    if x.get("loc") and x["loc"] not in hml2_uid_by_loc:
        hml2_uid_by_loc[x["loc"]] = f"hml2:{x['id']}"

# Add curated HML-2 markers from artifact-filtered HML-2 dataset (unassayed donors encoded as '.')
for m_key, m_label, clade in [
    ("HML-2_1q22|Gag", "HML-2 1q22 (K102) · Gag intact", "HERV-K HML-2"),
    ("HML-2_7p22.1|Gag-Pro-Pol", "HML-2 7p22.1 (K108) · Gag-Pro-Pol intact", "HERV-K HML-2"),
    ("HML-2_7p22.1|Gag", "HML-2 7p22.1 (K108) · Gag intact", "HERV-K HML-2"),
    ("HML-2_10p12.1|Gag-Pro-Pol", "HML-2 10p12.1 · Gag-Pro-Pol intact", "HERV-K HML-2"),
    ("HML-2_12q14.1|Env", "HML-2 12q14.1 (K119) · Env intact", "HERV-K HML-2"),
    ("HML-2_12q14.1|Gag", "HML-2 12q14.1 (K119) · Gag intact", "HERV-K HML-2"),
    ("HML-2_6q14.1|Gag", "HML-2 6q14.1 (K109) · Gag intact", "HERV-K HML-2"),
    ("HML-2_11q22.1|Rec", "HML-2 11q22.1 (K118) · Rec intact", "HERV-K HML-2"),
    ("HML-2_22q11.21|Gag-Pro", "HML-2 22q11.21 · Gag-Pro intact", "HERV-K HML-2"),
    ("HML-2_1p31.1b|Np9", "HML-2 1p31.1b · Np9 intact", "HERV-K HML-2"),
    ("HML-2_5p13.3|Rec", "HML-2 5p13.3 · Rec intact", "HERV-K HML-2"),
    ("HML-2_5p13.3|Env", "HML-2 5p13.3 · Env intact", "HERV-K HML-2"),
    ("HML-2_12q13.2|Gag-Pro", "HML-2 12q13.2 · Gag-Pro intact", "HERV-K HML-2"),
    ("HML-2_1p36.21c|Rec", "HML-2 1p36.21c · Rec intact", "HERV-K HML-2"),
    ("HML-2_19q11|Env", "HML-2 19q11 (ERVK-19) · Env intact", "HERV-K HML-2"),
    ("HML-2_8p23.1a|Env", "HML-2 8p23.1a (K115) · Env intact", "HERV-K HML-2"),
]:
    loc_nm = m_key.split("|", 1)[0]
    assayed = hml2_sample_assayed.get(loc_nm, set())
    cdict = hml2_sample_carriers.get(m_key, {})
    vec = [str(min(2, cdict.get(sid, 0))) if sid in assayed else "." for sid in donor_ids]
    n_assayed = sum(1 for v in vec if v != ".")
    n_car = sum(1 for v in vec if v in ("1", "2"))
    if n_assayed >= 150 and 15 <= n_car <= n_assayed - 15:
        cohort_markers.append({
            "id": m_key,
            "uid": hml2_uid_by_loc.get(loc_nm, ""),
            "label": m_label,
            "clade": clade,
            "n_car": n_car,
            "n_assayed": n_assayed,
        })
        marker_vecs[m_key] = vec

# Add top polymorphic markers across non-HML-2 clades (HERV-W, HERV-H, HERV-E, HERV-9, LINE-1)
wanted_fams = ["LINE-1", "HERV-W", "HERV-H", "HERV-E", "HERV9-int", "HERV-L", "HERV-Fb1", "HERV-T"]
picked_fams = Counter()
for fst, fam, lid, lbl, vals in sorted(iconic_candidates, key=lambda x: -x[0]):
    if fam not in wanted_fams:
        continue
    cap = 4 if fam == "LINE-1" else 2
    if picked_fams[fam] >= cap:
        continue
    if "Solo-LTR" in lbl:
        continue
    m_key = f"{lid}|{lbl}"
    if m_key in marker_vecs:
        continue
    dos = [0] * len(donor_ids)
    called = [0] * len(donor_ids)
    for i, sid in enumerate(hap_sids):
        if sid in donor_idx:
            idx = donor_idx[sid]
            if vals[i] == "1":
                dos[idx] += 1
                called[idx] += 1
            elif vals[i] == "0":
                called[idx] += 1
    vec = [str(min(2, dos[i])) if called[i] > 0 else "." for i in range(len(donor_ids))]
    n_assayed = sum(1 for v in vec if v != ".")
    n_car = sum(1 for v in vec if v in ("1", "2"))
    if n_assayed >= 200 and 20 <= n_car <= n_assayed - 20:
        picked_fams[fam] += 1
        loc_obj = loci_by_id[lid]
        nice_lid = f"{loc_obj['sub']} ({loc_obj['c']}:{loc_obj['s']//1000000}Mb)"
        cohort_markers.append({
            "id": m_key,
            "lid": lid,
            "uid": f"loc:{lid}",
            "label": f"{nice_lid} · {lbl}",
            "clade": fam,
            "n_car": n_car,
            "n_assayed": n_assayed,
        })
        marker_vecs[m_key] = vec

# Pack donor table + marker carrier strings compactly ('0','1','2', or '.' for unassayed)
donor_rows = [cohort_meta[sid] for sid in donor_ids]
payload = {
    "hml2": hml2_div,
    "poly": poly_div,
    "cohort": {
        "donors": donor_rows,
        "markers": cohort_markers,
        "dosages": {k: "".join(v) for k, v in marker_vecs.items()},
    },
}

out_path = PAN_DATA / "hap_diversity.json.gz"
with gzip.open(out_path, "wt") as f:
    json.dump(payload, f, separators=(",", ":"))

print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes gzipped)")
print(f"Cohort stratification markers ({len(cohort_markers)}):")
for m in cohort_markers:
    print(f"  [{m['clade']:12s}] {m['label']} (carriers: {m['n_car']}/{m['n_assayed']})")
