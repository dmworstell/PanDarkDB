#!/usr/bin/env python3
"""
Compute real sequencing-depth copy-number metrics for ALL segmental-duplication-flagged
loci in PanDarkDB (te_loci.json.gz and hml2_322.json) from two orthogonal public
population cohorts:

  1. 1000 Genomes Project (n=3,202, ~34.5x Illumina WGS, Byrska-Bishop et al. 2022,
     GATK-SV / SVTools / Absinthe freeze_V3): per-sample read-depth copy number (RD_CN)
     and superpopulation allele frequencies (AFR, AMR, EAS, EUR, SAS) for all
     depth-backed CNV/DUP/DEL calls overlapping each locus.
  2. HGSVC3 Batch 1 HiFiCNV (n=39 PacBio HiFi genomes, v0.1.6): per-sample diploid
     CN calls from long-read PacBio HiFi sequencing depth.

Saves intermediate cache to PanDarkDB/scripts/.cache_cnv/segdup_1kgp_hificnv.json.gz
so direct HPRC Winnowmap HiFi read-depth can be merged on top cleanly.
"""
import collections
import concurrent.futures
import gzip
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB")
DATA = ROOT / "docs/data"
CACHE = ROOT / "scripts/.cache_cnv"
CACHE.mkdir(parents=True, exist_ok=True)
HIFICNV_DIR = CACHE / "hificnv_vcfs"
HIFICNV_DIR.mkdir(parents=True, exist_ok=True)

TABIX = "/usr/local/bin/tabix"
KGP_VCF_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "1000G_2504_high_coverage/working/20210124.SV_Illumina_Integration/"
    "1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz"
)
KGP_PED_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"
)
HIFICNV_BASE = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/"
    "HGSVC3/working/20231030_Batch1_hificnv/"
)

t0 = time.time()

# 1. Load all segdup-flagged loci (GRCh38-placed)
loci = json.load(gzip.open(DATA / "te_loci.json.gz"))
hml2 = json.load(open(DATA / "hml2_322.json"))

targets = []
seen = set()
for kind, arr in (("hml2", hml2), ("locus", loci)):
    for x in arr:
        lid = x["id"]
        if lid in seen:
            continue
        if not x.get("sd"):
            continue
        c = x.get("c") or ""
        s = int(x.get("s") or 0)
        e = int(x.get("e") or s)
        if not c.startswith("chr") or s <= 0:
            continue
        seen.add(lid)
        targets.append((lid, kind, c, s, max(s + 1, e)))

print(f"Loaded {len(targets)} GRCh38-placed segdup-flagged loci ({sum(1 for t in targets if t[1]=='locus')} non-HML-2, {sum(1 for t in targets if t[1]=='hml2')} HML-2).", flush=True)

# 2. Download all 39 HGSVC3 HiFiCNV VCFs (only ~20 KB each)
print("1. Fetching HGSVC3 HiFiCNV VCFs...", flush=True)
listing = urllib.request.urlopen(HIFICNV_BASE, timeout=30).read().decode("utf-8", "replace")
hifi_files = sorted(set(re.findall(r'href="(20231030_Batch1_hificnv\.[^"]+\.vcf\.gz)"', listing)))
print(f"   Found {len(hifi_files)} HiFiCNV sample VCFs.", flush=True)

def dl_hificnv(fn):
    dest = HIFICNV_DIR / fn
    if dest.exists() and dest.stat().st_size > 100:
        return fn
    data = urllib.request.urlopen(HIFICNV_BASE + fn, timeout=30).read()
    dest.write_bytes(data)
    return fn

with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
    list(ex.map(dl_hificnv, hifi_files))

# Parse HiFiCNV intervals by chrom
hifi_samples = []
hifi_by_chr = collections.defaultdict(list)
for fn in hifi_files:
    m = re.match(r"20231030_Batch1_hificnv\.([^.]+)\.vcf\.gz$", fn)
    if not m:
        continue
    samp = m.group(1)
    hifi_samples.append(samp)
    with gzip.open(HIFICNV_DIR / fn, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            st = int(p[1])
            flt = p[6]
            em = re.search(r"(?:^|;)END=(\d+)", p[7])
            if not em:
                continue
            en = int(em.group(1))
            fmt = p[8].split(":")
            vals = p[9].split(":")
            if "CN" not in fmt:
                continue
            cn_str = vals[fmt.index("CN")]
            if cn_str in (".", ""):
                continue
            try:
                cn = int(cn_str)
            except ValueError:
                continue
            hifi_by_chr[c].append((st, en, samp, cn, flt == "PASS", p[4]))

n_hifi = len(hifi_samples)
print(f"   Parsed {sum(len(v) for v in hifi_by_chr.values())} HiFiCNV calls across {n_hifi} samples ({time.time()-t0:.1f}s).", flush=True)

# 3. Ensure 1KGP_3202 .tbi and sample-superpopulation panel exist
ped_path = CACHE / "20130606_g1k_3202_samples_ped_population.txt"
if not ped_path.exists() or ped_path.stat().st_size < 1000:
    try:
        ped_path.write_bytes(urllib.request.urlopen(KGP_PED_URL, timeout=30).read())
    except Exception:
        pass
samp_pop = {}
samp_sex = {}
if ped_path.exists() and ped_path.stat().st_size > 1000:
    with open(ped_path) as f:
        hdr = f.readline().strip().split()
        si = hdr.index("SampleID") if "SampleID" in hdr else 1
        pi = hdr.index("Superpopulation") if "Superpopulation" in hdr else 6
        sxi = hdr.index("Sex") if "Sex" in hdr else 4
        for line in f:
            p = line.strip().split()
            if len(p) > max(si, pi, sxi):
                samp_pop[p[si]] = p[pi]
                samp_sex[p[si]] = p[sxi]  # 1=male, 2=female
print(f"   Loaded {len(samp_pop)} 1KGP superpopulation/sex annotations.", flush=True)

tbi_path = CACHE / "1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz.tbi"
if not tbi_path.exists() or tbi_path.stat().st_size < 1000:
    print("   Downloading 1KGP freeze_V3 .tbi index...", flush=True)
    tbi_path.write_bytes(urllib.request.urlopen(KGP_VCF_URL + ".tbi", timeout=60).read())

# Read VCF header sample list once
hdr_out = subprocess.check_output([TABIX, "-H", KGP_VCF_URL], cwd=str(CACHE), text=True)
vcf_samples = []
for line in hdr_out.splitlines():
    if line.startswith("#CHROM"):
        vcf_samples = line.split("\t")[9:]
        break
print(f"   1KGP freeze_V3 VCF has {len(vcf_samples)} samples.", flush=True)
vcf_sample_pops = [samp_pop.get(s, "") for s in vcf_samples]

# Load HPRC donor IDs so we can tag representative HPRC samples if desired
donors = json.load(open(DATA / "donors_377.json"))
hprc_set = {d.get("id") for d in donors if d.get("id")}
hprc_idx = [(i, s) for i, s in enumerate(vcf_samples) if s in hprc_set]
print(f"   Overlap with PanDarkDB HPRC donors: {len(hprc_idx)} samples.", flush=True)

# 4. Query 1KGP_3202 VCF in parallel by chromosome
by_chr = collections.defaultdict(list)
for t in targets:
    by_chr[t[2]].append(t)

def query_chr(item):
    chrom, ctargs = item
    bed = CACHE / f"_q_{chrom}.bed"
    # Sort and merge overlapping target intervals (+100 bp pad)
    ivs = sorted((max(0, s - 100), e + 100) for _, _, _, s, e in ctargs)
    merged = []
    for a, b in ivs:
        if merged and a <= merged[-1][1] + 500:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    with open(bed, "w") as f:
        for a, b in merged:
            f.write(f"{chrom}\t{a}\t{b}\n")
    try:
        out = subprocess.check_output([TABIX, "-R", str(bed), KGP_VCF_URL], cwd=str(CACHE), text=True, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError:
        out = ""
    finally:
        bed.unlink(missing_ok=True)

    # Parse unique depth-backed CNV/DUP/DEL records
    seen_rec = set()
    recs = []
    for line in out.splitlines():
        p = line.split("\t", 9)
        if len(p) < 10:
            continue
        rid = p[2]
        if rid in seen_rec:
            continue
        info_s = p[7]
        svm = re.search(r"(?:^|;)SVTYPE=([^;]+)", info_s)
        svt = svm.group(1) if svm else ""
        if svt not in ("CNV", "DUP", "DEL", "MCNV"):
            continue
        fmt = p[8].split(":")
        has_rd = ("RD_CN" in fmt) or ("depth" in info_s) or (";EVIDENCE=" in info_s and "RD" in info_s)
        if not has_rd and "CN" not in fmt:
            continue
        em = re.search(r"(?:^|;)END=(\d+)", info_s)
        if not em:
            continue
        rs = int(p[1])
        re_ = int(em.group(1))
        seen_rec.add(rid)
        rd_i = fmt.index("RD_CN") if "RD_CN" in fmt else (fmt.index("CN") if "CN" in fmt else -1)
        if rd_i < 0:
            continue

        # Parse RD_CN across all 3,202 samples + superpopulation means
        samples_raw = p[9].split("\t")
        cn_dist = collections.Counter()
        pop_sum = collections.defaultdict(int)
        pop_n = collections.defaultdict(int)
        for i, cell in enumerate(samples_raw):
            parts = cell.split(":")
            if rd_i >= len(parts):
                continue
            v = parts[rd_i]
            if v in (".", ""):
                continue
            try:
                iv = int(v)
            except ValueError:
                continue
            cn_dist[iv] += 1
            if i < len(vcf_sample_pops):
                sp = vcf_sample_pops[i]
                if sp:
                    pop_sum[sp] += iv
                    pop_n[sp] += 1

        if not cn_dist:
            continue
        def get_f(key):
            m = re.search(rf"(?:^|;){key}=([^;]+)", info_s)
            if not m:
                return None
            try:
                return round(float(m.group(1)), 4)
            except ValueError:
                return None

        recs.append({
            "id": rid,
            "s": rs,
            "e": re_,
            "len": re_ - rs,
            "svt": svt,
            "flt": p[6],
            "af": get_f("AF"),
            "pops": {sp: round(pop_sum[sp] / pop_n[sp], 2) for sp in ("AFR", "AMR", "EAS", "EUR", "SAS") if pop_n[sp] > 0},
            "dist": sorted([str(k), v] for k, v in cn_dist.items()),
            "n_called": sum(cn_dist.values()),
            "min_cn": min(cn_dist),
            "max_cn": max(cn_dist),
            "mean_cn": round(sum(k * v for k, v in cn_dist.items()) / sum(cn_dist.values()), 2),
        })
    return chrom, recs

print(f"2. Querying 1KGP_3202 freeze_V3 across {len(by_chr)} chromosomes in parallel...", flush=True)
kgp_by_chr = {}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    for chrom, recs in ex.map(query_chr, sorted(by_chr.items())):
        kgp_by_chr[chrom] = recs
        print(f"   {chrom}: {len(by_chr[chrom])} loci -> {len(recs)} depth-backed CNV/DUP/DEL calls", flush=True)

# 5. Intersect per target locus
results = {}
n_with_kgp = 0
n_with_hifi = 0
for lid, kind, c, s, e in targets:
    llen = max(1, e - s)
    # 1KGP overlaps (prefer calls covering >=50% of locus; for 1 bp empty sites require containment)
    k_hits = []
    for r in kgp_by_chr.get(c, []):
        ov = min(e, r["e"]) - max(s, r["s"])
        if ov <= 0:
            continue
        frac = ov / llen
        if llen > 10 and frac < 0.5:
            continue
        k_hits.append((frac, r))
    # Sort: prefer multi-allelic CNV with >2 distinct CN states, then PASS, then tighter span covering locus
    def k_score(item):
        frac, r = item
        n_states = len(r["dist"])
        is_mcnv = 1 if (r["svt"] in ("CNV", "MCNV") or n_states >= 3) else 0
        is_pass = 1 if r["flt"] == "PASS" else 0
        # Prefer tightest span that is not huge (>5 Mb)
        return (-is_mcnv, -is_pass, -round(frac, 2), -(1 if r["max_cn"] - r["min_cn"] > 0 else 0), r["len"])
    k_hits.sort(key=k_score)

    entry = {}
    if k_hits:
        n_with_kgp += 1
        top = k_hits[0][1]
        entry["kgp"] = {
            "id": top["id"],
            "s": top["s"],
            "e": top["e"],
            "svt": top["svt"],
            "n": top["n_called"],
            "min": top["min_cn"],
            "mean": top["mean_cn"],
            "max": top["max_cn"],
            "dist": top["dist"],
            "pops": top["pops"],
            "af": top["af"],
            "n_calls": len(k_hits),
        }
        # Also compute median CN from dist
        tot = top["n_called"]
        acc = 0
        med = top["mean_cn"]
        for k_str, cnt in top["dist"]:
            acc += cnt
            if acc >= tot / 2:
                med = int(k_str)
                break
        entry["kgp"]["med"] = med

    # HGSVC3 HiFiCNV overlaps
    samp_cn = {}
    for hs, he, samp, cn, is_pass, alt in hifi_by_chr.get(c, []):
        ov = min(e, he) - max(s, hs)
        if ov <= 0:
            continue
        if llen > 10 and (ov / llen) < 0.5:
            continue
        # If multiple calls in same sample overlap, prefer PASS then tighter span
        prev = samp_cn.get(samp)
        if prev is None or (is_pass and not prev[1]) or (is_pass == prev[1] and (he - hs) < prev[2]):
            samp_cn[samp] = (cn, is_pass, he - hs)
    if samp_cn:
        n_with_hifi += 1
        dist_c = collections.Counter()
        var_ex = []
        for samp in hifi_samples:
            if samp in samp_cn:
                cn, is_pass, _ = samp_cn[samp]
                dist_c[cn] += 1
                var_ex.append([samp, cn, 1 if is_pass else 0])
            else:
                # Default reference ploidy (1 for chrY; 2 for autosomes; male chrX=1 if known)
                sex = samp_sex.get(samp, "")
                def_cn = 1 if (c == "chrY" or (c == "chrX" and sex == "1")) else 2
                dist_c[def_cn] += 1
        var_ex.sort(key=lambda z: (-abs(z[1] - 2), -z[1], z[0]))
        entry["hificnv"] = {
            "n": n_hifi,
            "n_var": len(samp_cn),
            "min": min(dist_c),
            "max": max(dist_c),
            "dist": sorted([str(k), v] for k, v in dist_c.items()),
            "ex": var_ex[:12],
        }
    results[lid] = entry

out_path = CACHE / "segdup_1kgp_hificnv.json.gz"
with gzip.open(out_path, "wt") as f:
    json.dump({"_meta": {"n_targets": len(targets), "n_kgp_samples": len(vcf_samples), "n_hificnv_samples": n_hifi}, "loci": results}, f, separators=(",", ":"))

print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)
print(f"Summary: {len(targets)} segdup loci | {n_with_kgp} with 1KGP_3202 RD_CN calls | {n_with_hifi} with HGSVC3 HiFiCNV calls.", flush=True)
for sp in ("HERVEA_1p21.1c", "POLYLTR_MSTA_chr9_42937313", "GEVE_L1PA2_chr1_74854", "HML-2_19p12c"):
    if sp in results:
        print(f"  {sp}: {json.dumps(results[sp])[:280]}", flush=True)
