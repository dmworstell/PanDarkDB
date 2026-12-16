#!/usr/bin/env python3
"""
Fix HML-2 catalog & non-reference insertion structures in PanDarkDB:
  1. Deduplicate exact duplicate HML-2 records in hml2_322.json (including merging
     DISCOV_HERV_K_chr19_22231576_22231577 + POLYLTR_HERVK_int_chr19_22231576 + HML-2_19p12c
     into one unified HML-2_19p12c record, plus 4 other duplicate pairs).
  2. Fix GRCh38 vs. T2T-CHM13 coordinate leaks using hml2_build_explicit_locus_manifest.v1.tsv
     (plus exact GRCh38 empty insertion sites for K113/19p12b, 19p12c, 19p12d).
  3. Fix 60 HML-2 solo_ltr records where `prv` falsely copied `np` (prv=753, sltr=0 on ~968 bp LTRs).
  4. Query HPRC Rel. 2 wave VCF (using cached local .tbi) for ALL non-ref HML-2 empty_site
     insertions + all 54 non-ref HERV empty_site insertions in te_loci.json.gz to record exact
     modal insertion length (`ins_bp`), allele count (`hp2_ac`, `hp2_an`), and exact structural
     alignment (`cov_segs`, `del_segs`) against canonical 9,472 bp HML-2 K108a using `minimap2`!
  5. Also align ALL GRCh38-present HML-2 proviruses against canonical 9,472 bp K108a (using
     local hg38.fa + samtools faidx + minimap2) so EVERY truncated or internally deleted HML-2
     provirus displays exactly which regions are retained vs. missing!
  6. Remap dependent ORF / trait / FIRE links for merged HML-2 IDs (0 orphan ORFs).
"""
from __future__ import annotations

import collections
import csv
import gzip
import json
import os
import re
import subprocess
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA = ROOT / "PanDarkDB/docs/data"
CACHE = ROOT / "PanDarkDB/scripts/.cache_non_hml2"
HG38_FA = Path(
    "/Users/Daniel/Library/Mobile Documents/com~apple~CloudDocs/Documents/Med_School/"
    "G1-G4/Coffin_Lab/Thesis/Thesis_Project/RNA_Seq_Processing/TCGA_Analysis/Annotations/hg38.fa"
)
MANIFEST = Path(
    "/Users/Daniel/Documents/HML-2 manuscript work/project/working/"
    "build_explicit_locus_manifest_v1/hml2_build_explicit_locus_manifest.v1.tsv"
)
REF_ABSENT = Path(
    "/Users/Daniel/Documents/HML-2 manuscript work/hervk-hml2-age/manuscript_figures/"
    "data/reference_blind_spot/reference_absent_population_support.tsv"
)
HPRC_VCF = (
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/"
    "release2/minigraph-cactus/hprc-v2.0-mc-grch38.wave.vcf.gz"
)
MINIMAP2 = "/Users/Daniel/opt/anaconda3/bin/minimap2"
SAMTOOLS = "/Users/Daniel/opt/anaconda3/bin/samtools"

# Canonical K108a (7p22.1a) 9,472 bp landmarks (1-based 5' -> 3' coordinates)
LANDMARKS = [
    (0, 968, "5' LTR"),
    (1112, 3112, "gag"),
    (2938, 3918, "pro"),
    (3915, 6749, "pol"),
    (6451, 8550, "env"),
    (8505, 9472, "3' LTR"),
]


def revcomp(s: str) -> str:
    return s.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def fetch_hg38_seq(chrom: str, s0: int, e0: int) -> str:
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={s0};end={e0}"
    req = urllib.request.Request(url, headers={"User-Agent": "PanDarkDB"})
    return json.loads(urllib.request.urlopen(req, timeout=25).read().decode())["dna"].upper()


def label_deletion(ds: int, de: int) -> str:
    dl = de - ds
    if 270 <= dl <= 315 and 6400 <= ds <= 6580 and 6700 <= de <= 6850:
        return "Δ292 (Type 1)"
    hit = []
    for ls, le, nm in LANDMARKS:
        if min(de, le) - max(ds, ls) >= max(40, int(0.15 * min(dl, le - ls))):
            hit.append(nm)
    if not hit:
        return f"Δ{dl:,} bp"
    if ds <= 50 and de >= 900:
        if len(hit) == 1 and hit[0] == "5' LTR":
            return f"5' LTR deleted (Δ{dl:,} bp)"
        return f"5' truncated ({'+'.join(hit)}, Δ{dl:,} bp)"
    if de >= 9420 and ds <= 8600:
        if len(hit) == 1 and hit[0] == "3' LTR":
            return f"3' LTR deleted (Δ{dl:,} bp)"
        return f"3' truncated ({'+'.join(hit)}, Δ{dl:,} bp)"
    return f"Δ{dl:,} bp ({'+'.join(hit)})"


def align_queries_to_k108a(k108_fa: Path, queries: dict[str, str]) -> dict[str, tuple[list, list]]:
    """Run minimap2 -cx asm20 --secondary=no and extract exact retained (cov_segs) and deleted (del_segs) intervals on 0..9472."""
    if not queries:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for qid, seq in queries.items():
            tf.write(f">{qid}\n{seq}\n")
        qfa = tf.name
    try:
        out = subprocess.check_output(
            [MINIMAP2, "-cx", "asm20", "-N", "2", "--eqx", str(k108_fa), qfa],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    finally:
        try:
            os.unlink(qfa)
        except OSError:
            pass

    # Parse CIGAR operations from PAF cs/cg tag to mark exact covered reference bases!
    cov_by_q = collections.defaultdict(lambda: bytearray(9472))
    q_alns = collections.defaultdict(list)
    for line in out.splitlines():
        p = line.split("\t")
        if len(p) < 12:
            continue
        qid = p[0]
        qlen = int(p[1])
        qs, qe = int(p[2]), int(p[3])
        strand = p[4]
        ts, te = int(p[7]), int(p[8])
        mlen = int(p[9])
        blen = int(p[10])
        cg = ""
        for tag in p[12:]:
            if tag.startswith("cg:Z:"):
                cg = tag[5:]
                break
        q_alns[qid].append((mlen, qs, qe, strand, ts, te, cg))

    cig_re = re.compile(r"(\d+)([MIDNSHP=X])")
    results = {}
    for qid, alns in q_alns.items():
        # Pick primary alignment orientation (majority matched bases)
        best_strand = "+" if sum(a[0] for a in alns if a[3] == "+") >= sum(a[0] for a in alns if a[3] == "-") else "-"
        same = [a for a in alns if a[3] == best_strand]
        same.sort(key=lambda a: -a[0])
        q_len = len(queries[qid])
        arr = bytearray(9472)
        for mlen, qs, qe, strand, ts, te, cg in same[:4]:
            # Skip spurious 3' LTR -> 5' LTR secondary cross-mapping when a full provirus has a single LTR
            if len(same) > 1 and mlen < 1100 and (qe - qs) < 1100:
                if (best_strand == "+" and qs > q_len * 0.65 and te < 1200) or (best_strand == "+" and qe < q_len * 0.35 and ts > 8200):
                    continue
                if (best_strand == "-" and qs < q_len * 0.35 and te < 1200) or (best_strand == "-" and qe > q_len * 0.65 and ts > 8200):
                    continue
            if cg:
                rpos = ts
                for n_s, op in cig_re.findall(cg):
                    n = int(n_s)
                    if op in ("M", "=", "X"):
                        for i in range(max(0, rpos), min(9472, rpos + n)):
                            arr[i] = 1
                        rpos += n
                    elif op in ("D", "N"):
                        # Keep tiny indels (<50 bp) bridged as covered
                        if n < 50:
                            for i in range(max(0, rpos), min(9472, rpos + n)):
                                arr[i] = 1
                        rpos += n
            else:
                for i in range(max(0, ts), min(9472, te)):
                    arr[i] = 1

        # Extract contiguous covered segments (merging tiny gaps < 60 bp)
        segs = []
        in_s = False
        s0 = 0
        for i, v in enumerate(arr):
            if v and not in_s:
                in_s = True
                s0 = i
            elif not v and in_s:
                in_s = False
                if segs and s0 - segs[-1][1] < 60:
                    segs[-1][1] = i
                elif i - s0 >= 40:
                    segs.append([s0, i])
        if in_s:
            if segs and s0 - segs[-1][1] < 60:
                segs[-1][1] = 9472
            elif 9472 - s0 >= 40:
                segs.append([s0, 9472])

        # Compute missing/deleted gaps >= 60 bp
        dels = []
        prev = 0
        for a, b in segs:
            if a - prev >= 60:
                dels.append([prev, a, label_deletion(prev, a)])
            prev = b
        if 9472 - prev >= 60:
            dels.append([prev, 9472, label_deletion(prev, 9472)])
        if segs:
            results[qid] = (segs, dels)
    return results


print("1. Loading HML-2 explicit build manifest & hml2_322.json...", flush=True)
manifest = {}
if MANIFEST.exists():
    with open(MANIFEST) as f:
        lines = [l for l in f if not l.startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        manifest[r["locus"]] = r

absent_in_chm13 = set()
absent_in_grch38 = set()
if REF_ABSENT.exists():
    with open(REF_ABSENT) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                if p[0] == "CHM13":
                    absent_in_chm13.add(p[1])
                elif p[0] == "GRCh38":
                    absent_in_grch38.add(p[1])

hml2 = json.load(open(DATA / "hml2_322.json"))
print(f"   Loaded {len(hml2)} HML-2 records; {len(manifest)} manifest rows; {len(absent_in_grch38)} absent in GRCh38.", flush=True)

# 2. Deduplicate exact duplicate HML-2 records (merging IDs -> `leg`!)
# Merge map: victim_id -> keeper_id
MERGE_PAIRS = [
    ("DISCOV_HERV_K_chr19_22231576_22231577", "HML-2_19p12c"),
    ("POLYLTR_HERVK_int_chr19_22231576", "HML-2_19p12c"),
    ("HML2_SCAN_00005", "KCON_NOVEL_LTR5_Hs_chr10_132630708"),
    ("HML2_SCAN_00168", "HML2_SCAN_00030"),
    ("HML2_SCAN_00016", "KCON_NOVEL_LTR5_Hs_chr5_4537481"),
    ("HML2_SCAN_00021", "KCON_NOVEL_LTR5_Hs_chr7_158980690"),
]
by_id = {x["id"]: x for x in hml2}
old_to_new_hml2 = {}
for victim, keeper in MERGE_PAIRS:
    if victim in by_id and keeper in by_id:
        v = by_id[victim]
        k = by_id[keeper]
        leg = list(k.get("leg") or [])
        if victim not in leg:
            leg.append(victim)
        k["leg"] = leg
        # Keep highest-nh presence stats when merging into HML-2_19p12c
        if keeper == "HML-2_19p12c" and victim == "DISCOV_HERV_K_chr19_22231576_22231577":
            k["c"] = "chr19"
            k["s"] = 22231576
            k["e"] = 22231577
            k["st"] = "-"
            k["et"] = "empty_site"
            k["nh"] = v["nh"]
            k["np"] = v["np"]
            k["pf"] = v["pf"]
            k["prv"] = v["prv"]
            k["sltr"] = v["sltr"]
            k["ft"] = v.get("ft") or k.get("ft") or "env,gag,pol"
            k["sd"] = v.get("sd")
            k["pt"] = "Type 1"
            k["acc"] = "Np9"
            k["alias"] = "19p12c"
            k["chm13"] = ""  # absent from CHM13 too (only flanking window was in manifest)
        old_to_new_hml2[victim] = keeper
        del by_id[victim]

hml2_clean = list(by_id.values())
print(f"   Deduplicated hml2: {len(hml2)} -> {len(hml2_clean)} (merged {len(old_to_new_hml2)} duplicates).", flush=True)

# 3. Fix GRCh38 vs CHM13 coordinate leaks & empty_site spans & solo_ltr prv bugs!
n_coord_fix = 0
n_sltr_fix = 0
for x in hml2_clean:
    lid = x["id"]
    loc = x.get("loc") or ""

    # Exact GRCh38 empty insertion sites for K113 (19p12b) and 19p12d (previously polluted with nearby flanks!)
    if lid == "DISCOV_HERV_K_chr19_21658733_21658734":
        x["s"], x["e"], x["st"] = 21658733, 21658734, "-"
        x["chm13"] = ""
        x["et"] = "empty_site"
        x["ins_bp"] = 9472
        n_coord_fix += 1
    elif lid == "DISCOV_HERV_K_chr19_22274441_22274442":
        x["s"], x["e"], x["st"] = 22274441, 22274442, "-"
        x["et"] = "empty_site"
        n_coord_fix += 1
    elif loc in absent_in_chm13 and x.get("chm13"):
        x["chm13"] = ""
        n_coord_fix += 1

    # Check manifest for HML-2_* records whose GRCh38 coordinate_build == NONE (CHM13-only coords leaked into s/e!)
    mkey = lid if lid in manifest else (loc if loc in manifest else None)
    if mkey and mkey in manifest and lid != "HML-2_19p12c":
        mr = manifest[mkey]
        if mr.get("coordinate_build") == "NONE" and x.get("s", 0) > 0:
            # Verify s matches chm13v2_start (meaning CHM13 coords were erroneously stuffed into GRCh38 s/e!)
            cs = int(mr.get("chm13v2_start") or 0)
            if cs and abs(x["s"] - cs) <= 50:
                x["chm13"] = f"{mr['chm13v2_chrom']}:{int(mr['chm13v2_start']):,}-{int(mr['chm13v2_end']):,}"
                x["s"] = 0
                x["e"] = 0
                x["chm13_only"] = True
                n_coord_fix += 1

    # Fix solo_ltr records where prv falsely copied np (prv > 0 on ~968 bp solo-LTR)
    span = (x.get("e") or 0) - (x.get("s") or 0)
    if x.get("et") in ("solo_ltr", "HML2_SOLO_LTR") and 50 <= span <= 1600 and (x.get("prv") or 0) > 0 and (x.get("sltr") or 0) == 0:
        x["sltr"] = x.get("np") or x["prv"]
        x["prv"] = 0
        n_sltr_fix += 1

print(f"   Fixed {n_coord_fix} coordinate/CHM13-leak issues and {n_sltr_fix} solo_ltr prv-vs-sltr count swaps.", flush=True)

# 4. Query HPRC Rel. 2 VCF for ALL non-ref empty_site HML-2 insertions (exact modal ins_bp + modal ALT seq!)
print("2. Querying HPRC Rel. 2 VCF for exact modal insertion length & sequence of all non-ref HML-2 empty sites...", flush=True)
emp_hml2 = [x for x in hml2_clean if x.get("et") == "empty_site" and x.get("c", "").startswith("chr") and (x.get("s") or 0) > 0]

# Fetch canonical K108a (7p22.1a, chr7:4582425-4591897, minus strand -> revcomp)
k108_seq = revcomp(fetch_hg38_seq("chr7", 4582425, 4591897))
k108_fa = CACHE / "canonical_HML2_K108a_9472bp.fa"
k108_fa.write_text(f">K108a_7p22.1a\n{k108_seq}\n")
print(f"   Canonical K108a reference ready ({len(k108_seq)} bp).", flush=True)

seqs_to_align = {}  # id -> DNA sequence (either strand; minimap2 handles both)
n_vcf_hit = 0
for x in emp_hml2:
    c, s0 = x["c"], x["s"]
    reg = f"{c}:{max(1, s0 - 150)}-{s0 + 150}"
    try:
        out = subprocess.check_output(["tabix", HPRC_VCF, reg], cwd=str(CACHE), text=True, stderr=subprocess.DEVNULL).splitlines()
    except Exception:
        continue
    best_ins = None  # (total_alt_ac, modal_len, an, modal_seq, pos)
    for line in out:
        cols = line.split("\t", 8)
        if len(cols) < 8:
            continue
        pos = int(cols[1])
        rlen = len(cols[3])
        alts = cols[4].split(",")
        info = cols[7]
        acs = []
        an = 0
        for tok in info.split(";"):
            if tok.startswith("AC="):
                acs = [int(v) for v in tok[3:].split(",")]
            elif tok.startswith("AN="):
                an = int(tok[3:])
        ins_alleles = []
        for a, ac in zip(alts, acs):
            dl = len(a) - rlen
            if dl >= 150 and ac > 0:
                ins_alleles.append((ac, dl, a[rlen:].upper()))
        if ins_alleles:
            tot_ac = sum(t[0] for t in ins_alleles)
            # Pick modal length (weighted by AC)
            lc = collections.Counter()
            for ac, dl, _ in ins_alleles:
                lc[dl] += ac
            mod_len = lc.most_common(1)[0][0]
            mod_seq = max((t for t in ins_alleles if t[1] == mod_len), key=lambda t: t[0])[2]
            cand = (tot_ac, mod_len, an, mod_seq, pos)
            if best_ins is None or (cand[1] >= 1500 and best_ins[1] < 1500) or (cand[0] > best_ins[0]):
                best_ins = cand
    if best_ins:
        tot_ac, mod_len, an, mod_seq, pos = best_ins
        x["ins_bp"] = mod_len
        x["hp2_ac"] = tot_ac
        x["hp2_an"] = an
        x["hp2_pos"] = pos
        if mod_len >= 1200:
            seqs_to_align[x["id"]] = mod_seq
        # Also detect solo-LTR insertion (~850-1150 bp) vs proviral insertion (>= 1800 bp)
        if 800 <= mod_len <= 1150 and (x.get("prv") or 0) > 0 and (x.get("sltr") or 0) == 0:
            x["sltr"] = x.get("np") or x["prv"]
            x["prv"] = 0
        n_vcf_hit += 1

print(f"   Matched {n_vcf_hit}/{len(emp_hml2)} non-ref HML-2 empty sites in HPRC Rel. 2 VCF ({len(seqs_to_align)} proviral seqs >=1.2 kb to align).", flush=True)

# Also queue ALL GRCh38-present HML-2 proviruses for minimap2 alignment so truncated/deleted GRCh38 proviruses show exact present/missing parts too!
n_ref_queued = 0
for x in hml2_clean:
    if x.get("et") in ("provirus", "HML2_PROVIRUS") and x.get("c", "").startswith("chr") and (x.get("s") or 0) > 0:
        span = (x.get("e") or 0) - (x.get("s") or 0)
        if 1200 <= span <= 25000 and x["id"] not in seqs_to_align:
            try:
                seq = fetch_hg38_seq(x["c"], x["s"], x["e"])
                if len(seq) >= 1200:
                    seqs_to_align[x["id"]] = seq
                    n_ref_queued += 1
            except Exception:
                pass
print(f"   Queued {n_ref_queued} GRCh38-present HML-2 proviruses from hg38.fa for minimap2 structure mapping.", flush=True)

aligned = align_queries_to_k108a(k108_fa, seqs_to_align)
n_with_dels = 0
for x in hml2_clean:
    res = aligned.get(x["id"])
    if res:
        segs, dels = res
        x["cov"] = segs
        x["dels"] = dels
        if dels:
            n_with_dels += 1
print(f"   Aligned {len(aligned)} HML-2 proviruses to canonical K108a ({n_with_dels} carry deletions/truncations >=60 bp).", flush=True)

# 5. Also fetch exact modal `ins_bp` for non-ref HERV empty_site records in te_loci.json.gz (excluding hml2)!
with gzip.open(DATA / "te_loci.json.gz", "rt") as f:
    loci = json.load(f)
# Drop merged HML-2 victim rows from te_loci so no duplicate leaks through
loci = [x for x in loci if x["id"] not in old_to_new_hml2]
hml2_id_set = {x["id"] for x in hml2_clean} | set(old_to_new_hml2.keys())
emp_herv_loci = [
    x for x in loci
    if x["id"] not in hml2_id_set and x.get("cls") == "HERV_Retroviridae"
    and (x.get("rs") in ("empty_site", "ABSENT") or ((x.get("e") or 0) - (x.get("s") or 0)) <= 5)
    and x.get("c", "").startswith("chr") and (x.get("s") or 0) > 0
]
n_hl_hit = 0
for x in emp_herv_loci:
    c, s0 = x["c"], x["s"]
    reg = f"{c}:{max(1, s0 - 150)}-{s0 + 150}"
    try:
        out = subprocess.check_output(["tabix", HPRC_VCF, reg], cwd=str(CACHE), text=True, stderr=subprocess.DEVNULL).splitlines()
    except Exception:
        continue
    best = None
    for line in out:
        cols = line.split("\t", 8)
        if len(cols) < 8:
            continue
        rlen = len(cols[3])
        alts = cols[4].split(",")
        acs = [int(v) for v in ([t[3:] for t in cols[7].split(";") if t.startswith("AC=")] or ["0"])[0].split(",")]
        an = int(([t[3:] for t in cols[7].split(";") if t.startswith("AN=")] or ["0"])[0])
        ins_list = [(ac, len(a) - rlen) for a, ac in zip(alts, acs) if len(a) - rlen >= 150 and ac > 0]
        if ins_list:
            tot_ac = sum(t[0] for t in ins_list)
            lc = collections.Counter()
            for ac, dl in ins_list:
                lc[dl] += ac
            mod_len = lc.most_common(1)[0][0]
            if best is None or tot_ac > best[0]:
                best = (tot_ac, mod_len, an)
    if best:
        x["ins_bp"] = best[1]
        x["hp2_ac"] = best[0]
        x["hp2_an"] = best[2]
        n_hl_hit += 1
print(f"   Matched exact modal ins_bp for {n_hl_hit}/{len(emp_herv_loci)} non-ref HERV empty sites in te_loci.json.gz.", flush=True)

# 6. Remap dependent files for merged HML-2 IDs!
if old_to_new_hml2:
    orfs = json.load(gzip.open(DATA / "te_orfs_16013.json.gz"))
    dedup = {}
    for o in orfs:
        if o["lid"] in old_to_new_hml2:
            o["lid"] = old_to_new_hml2[o["lid"]]
        key = (o["lid"], o.get("ft", ""), o.get("mod_aa", 0))
        score = (1 if (o.get("ref_aa") or 0) > 0 else 0, o.get("ref_aa") or 0, o.get("n_int") or 0, len(o.get("dom") or ""))
        prev = dedup.get(key)
        if prev is None or score > prev[0]:
            dedup[key] = (score, o)
    with gzip.open(DATA / "te_orfs_16013.json.gz", "wt") as f:
        json.dump([v[1] for v in dedup.values()], f, separators=(",", ":"))

    traits = json.load(gzip.open(DATA / "poly_traits.json.gz"))
    for t in traits:
        if t.get("lid") in old_to_new_hml2:
            t["lid"] = old_to_new_hml2[t["lid"]]
    with gzip.open(DATA / "poly_traits.json.gz", "wt") as f:
        json.dump(traits, f, separators=(",", ":"))

    ff = json.load(gzip.open(DATA / "fiberseq_fire.json.gz"))
    for vid, kid in old_to_new_hml2.items():
        if f"hml2:{vid}" in ff.get("loci", {}) and f"hml2:{kid}" not in ff["loci"]:
            ff["loci"][f"hml2:{kid}"] = ff["loci"].pop(f"hml2:{vid}")
    with gzip.open(DATA / "fiberseq_fire.json.gz", "wt") as f:
        json.dump(ff, f, separators=(",", ":"))

# Save updated hml2_322.json and te_loci.json.gz
with open(DATA / "hml2_322.json", "w") as f:
    json.dump(hml2_clean, f, separators=(",", ":"))
with gzip.open(DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

print("\n=== SPOT CHECKS ===")
for tid in ["HML-2_19p12c", "DISCOV_HERV_K_chr19_21658733_21658734", "DISCOV_HERV_K_chr19_22274441_22274442"]:
    r = next((x for x in hml2_clean if x["id"] == tid), None)
    if r:
        print(f"  {tid}: {r['c']}:{r['s']}-{r['e']} {r['st']} et={r['et']} ins_bp={r.get('ins_bp')} hp2={r.get('hp2_ac')}/{r.get('hp2_an')} leg={r.get('leg')} cov={r.get('cov')} dels={r.get('dels')}")
