#!/usr/bin/env python3
"""
Merge 1KGP_3202 + HGSVC3 HiFiCNV cache (segdup_1kgp_hificnv.json.gz) with all
completed per-sample HPRC Winnowmap GRCh38 PacBio HiFi read-depth measurements
(hprc_hifi_samples/*.json) into PanDarkDB/docs/data/segdup_depth_cnv.json.gz.
"""
import collections
import gzip
import json
import statistics
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB")
CACHE = ROOT / "scripts/.cache_cnv"
SAMP_DIR = CACHE / "hprc_hifi_samples"
OUT = ROOT / "docs/data/segdup_depth_cnv.json.gz"

base = json.load(gzip.open(CACHE / "segdup_1kgp_hificnv.json.gz"))
meta = dict(base.get("_meta") or {})
loci_map = {}
for k, v in (base.get("loci") or {}).items():
    nv = dict(v)
    if "kgp" in nv and nv["kgp"].get("dist"):
        sd = sorted(nv["kgp"]["dist"], key=lambda t: int(t[0]) if str(t[0]).isdigit() else 9999)
        nv["kgp"] = dict(nv["kgp"], dist=sd)
        tot = sum(c for _, c in sd)
        acc = 0
        for ks, c in sd:
            acc += c
            if acc >= tot / 2:
                nv["kgp"]["med"] = int(ks)
                break
    if "hificnv" in nv and nv["hificnv"].get("dist"):
        sd = sorted(nv["hificnv"]["dist"], key=lambda t: int(t[0]) if str(t[0]).isdigit() else 9999)
        nv["hificnv"] = dict(nv["hificnv"], dist=sd)
    loci_map[k] = nv

samp_files = sorted(SAMP_DIR.glob("*.json"))
samples = []
for p in samp_files:
    d = json.load(open(p))
    if (d.get("ref_cov") or 0) > 0:
        samples.append(d)

print(f"Loaded {len(loci_map)} segdup loci from 1KGP/HiFiCNV + {len(samples)} HPRC HiFi samples.", flush=True)

if samples:
    # From hprc_year1_sample_metadata.txt Notes for the 3 HPRC_PLUS samples lacking Superpopulation column:
    # HG002 = PGP - Ashkenazim Jewish; HG005 = PGP - Chinese; NA21309 = HAPMAP - MAASAI IN KINYAWA, KENYA
    pop_fallback = {"HG002": "EUR", "HG005": "EAS", "NA21309": "AFR"}
    per_locus = collections.defaultdict(list)
    for d in samples:
        samp = d["sample"]
        raw_pop = (d.get("pop") or "").strip()
        pop = pop_fallback.get(samp, "") if raw_pop in ("", "OTHER", "NA") else raw_pop
        ref = float(d["ref_cov"])
        for lid, vals in d.get("loci", {}).items():
            pri, all_d, fl_d, mq = vals
            cn_pri = round(2.0 * pri / ref, 2)
            cn_all = round(2.0 * all_d / ref, 2)
            per_locus[lid].append((samp, pop, pri, all_d, round(ref, 1), cn_pri, cn_all, fl_d, mq))

    n_added = 0
    for lid, rows in per_locus.items():
        entry = loci_map.setdefault(lid, {})
        cns = [r[5] for r in rows]
        cn_alls = [r[6] for r in rows]
        pris = [r[2] for r in rows]
        fls = [r[7] for r in rows]
        mqs = [r[8] for r in rows]
        # Representative up to 12 samples: highest divergence from diploid 2.0 first, plus diverse
        rows_sorted = sorted(rows, key=lambda r: (-abs(r[5] - 2.0), -r[5], r[0]))
        entry["hifi"] = {
            "n": len(rows),
            "cn_min": round(min(cns), 2),
            "cn_med": round(statistics.median(cns), 2),
            "cn_max": round(max(cns), 2),
            "all_med": round(statistics.median(cn_alls), 2),
            "pri_med": round(statistics.median(pris), 1),
            "flank_med": round(statistics.median(fls), 1),
            "mq20_med": round(statistics.median(mqs), 2),
            # [sample, pop, pri_depth, all_depth, baseline, est_cn, mq20_frac]
            "ex": [[r[0], r[1], r[2], r[3], r[4], r[5], r[8]] for r in rows_sorted[:16]],
        }
        n_added += 1
    meta["n_hprc_hifi_samples"] = len(samples)
    meta["hprc_hifi_samples"] = [d["sample"] for d in samples]
    print(f"Attached direct HPRC PacBio HiFi depth to {n_added} loci ({len(samples)} samples).", flush=True)
else:
    meta["n_hprc_hifi_samples"] = 0

meta["n_loci"] = len(loci_map)
with gzip.open(OUT, "wt") as f:
    json.dump({"_meta": meta, "loci": loci_map}, f, separators=(",", ":"))

print(f"Wrote {OUT} ({OUT.stat().st_size/1024:.1f} KB, {len(loci_map)} loci).", flush=True)
for sp in ("HERVEA_1p21.1c", "POLYLTR_MSTA_chr9_42937313", "GEVE_L1PA2_chr1_74854", "HML-2_19p12c"):
    if sp in loci_map:
        print(f"  {sp}: keys={list(loci_map[sp].keys())}", flush=True)
