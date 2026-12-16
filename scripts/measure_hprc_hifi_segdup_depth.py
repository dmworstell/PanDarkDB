#!/usr/bin/env python3
"""
Stream real PacBio HiFi read alignments directly from HPRC GRCh38 Winnowmap BAMs
(s3://human-pangenomics/working/HPRC*/<SAMPLE>/analysis/aligned_reads/hifi/GRCh38/)
via pysam HTTP range requests (using local cached .bai indices) to measure exact
sequencing-depth copy number across ALL GRCh38-placed segmental-duplication loci
in PanDarkDB (te_loci.json.gz + hml2_322.json).

For each sample:
  - Estimates diploid autosomal baseline `ref_cov` as median primary depth across
    24 clean single-copy autosomal 5 kb windows (zero overlap with genomicSuperDups
    within 100 kb, excluding acen/gvar/stalk cytobands).
  - For each segdup locus [s, e] (using [s-100, s+100] for 1 bp empty sites):
      * pri_depth: primary, non-duplicate aligned bp / length
      * all_depth: all mapped, non-duplicate aligned bp / length (incl. sec/supp)
      * flank_depth: mean primary depth across [s-5000, s] and [e, e+5000]
      * mq20_frac: fraction of primary aligned bp with MAPQ >= 20
      * cn_pri = 2.0 * pri_depth / ref_cov (diploid-scaled; ~2.0 = 1 copy/hap)
      * cn_all = 2.0 * all_depth / ref_cov
  - Caches per-sample JSON in .cache_cnv/hprc_hifi_samples/<SAMPLE>.json (resumable).
"""
import argparse
import collections
import concurrent.futures
import gzip
import json
import os
import statistics
import sys
import threading
import time
import urllib.request
from pathlib import Path

import pysam

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB")
DATA = ROOT / "docs/data"
CACHE = ROOT / "scripts/.cache_cnv"
NONHML_CACHE = ROOT / "scripts/.cache_non_hml2"
SAMP_DIR = CACHE / "hprc_hifi_samples"
BAI_DIR = CACHE / "hprc_bais"
SAMP_DIR.mkdir(parents=True, exist_ok=True)
BAI_DIR.mkdir(parents=True, exist_ok=True)

# Suppress benign htslib warnings about older remote index timestamps
pysam.set_verbosity(0)


def load_segdups():
    sd = collections.defaultdict(list)
    p = NONHML_CACHE / "genomicSuperDups.txt.gz"
    if not p.exists():
        return sd
    with gzip.open(p, "rt", errors="replace") as f:
        for line in f:
            cols = line.split("\t")
            if len(cols) >= 4:
                sd[cols[1]].append((int(cols[2]), int(cols[3])))
    return sd


def build_control_windows():
    """Pick 24 clean 5 kb autosomal windows (chr1..chr22) far from segdups and centromeres."""
    sd = load_segdups()
    cyto = json.load(open(DATA / "cytobands_hg38.json"))
    # cyto is list of [chrom, start, end, name, stain]
    bad = collections.defaultdict(list)
    if isinstance(cyto, list):
        for row in cyto:
            if len(row) >= 5 and row[4] in ("acen", "gvar", "stalk"):
                bad[row[0]].append((int(row[1]), int(row[2])))
    elif isinstance(cyto, dict):
        for c, rows in cyto.items():
            for row in rows:
                if len(row) >= 4 and row[3] in ("acen", "gvar", "stalk"):
                    bad[c].append((int(row[0]), int(row[1])))

    # Well-characterized unique autosomal mid-arm housekeeping / gene-desert coordinates (hg38)
    candidates = [
        ("chr1", 15000000), ("chr1", 65000000), ("chr2", 45000000), ("chr2", 180000000),
        ("chr3", 35000000), ("chr3", 140000000), ("chr4", 25000000), ("chr4", 120000000),
        ("chr5", 75000000), ("chr5", 130000000), ("chr6", 85000000), ("chr7", 30000000),
        ("chr8", 60000000), ("chr9", 100000000), ("chr10", 65000000), ("chr11", 80000000),
        ("chr12", 55000000), ("chr13", 45000000), ("chr14", 55000000), ("chr15", 65000000),
        ("chr16", 60000000), ("chr17", 50000000), ("chr18", 40000000), ("chr19", 35000000),
        ("chr20", 40000000), ("chr21", 30000000), ("chr22", 35000000),
    ]
    clean = []
    for c, pos in candidates:
        s, e = pos, pos + 4000
        if any(a - 150000 <= e and b + 150000 >= s for a, b in sd.get(c, [])):
            continue
        if any(a - 2000000 <= e and b + 2000000 >= s for a, b in bad.get(c, [])):
            continue
        clean.append((f"__ctrl_{len(clean)}", c, s, e, True))
        if len(clean) >= 24:
            break
    return clean


def load_targets():
    loci = json.load(gzip.open(DATA / "te_loci.json.gz"))
    hml2 = json.load(open(DATA / "hml2_322.json"))
    targs = []
    seen = set()
    for arr in (hml2, loci):
        for x in arr:
            lid = x["id"]
            if lid in seen or not x.get("sd"):
                continue
            c = x.get("c") or ""
            s = int(x.get("s") or 0)
            e = int(x.get("e") or s)
            if not c.startswith("chr") or s <= 0:
                continue
            seen.add(lid)
            if e - s <= 10:
                targs.append((lid, c, max(0, s - 100), s + 100, False))
            else:
                targs.append((lid, c, s, e, False))
    return targs


def cluster_targets(items, flank=5000, gap=2500):
    """Merge [s-flank, e+flank] windows into compact HTTP range-read clusters."""
    by_chr = collections.defaultdict(list)
    for it in items:
        by_chr[it[1]].append(it)
    clusters = []
    for c in sorted(by_chr):
        arr = sorted(by_chr[c], key=lambda z: z[2])
        cur_s, cur_e, cur_items = None, None, []
        for it in arr:
            lid, _, s, e, is_ctrl = it
            pad = 0 if is_ctrl else flank
            ws, we = max(0, s - pad), e + pad
            if cur_items and ws <= cur_e + gap:
                cur_e = max(cur_e, we)
                cur_items.append(it)
            else:
                if cur_items:
                    clusters.append((c, cur_s, cur_e, cur_items))
                cur_s, cur_e, cur_items = ws, we, [it]
        if cur_items:
            clusters.append((c, cur_s, cur_e, cur_items))
    return clusters


def load_sample_meta():
    meta = {}
    y1 = CACHE / "hprc_year1_sample_metadata.txt"
    if y1.exists():
        import csv
        with open(y1, newline="", errors="replace") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sid = (r.get("Sample") or "").strip()
                sp = (r.get("Superpopulation") or "").strip()
                sx = (r.get("Sex") or "").strip().lower()
                if sid:
                    meta[sid] = {"pop": sp if sp not in ("", "NA") else "", "sex": "M" if sx.startswith("m") else ("F" if sx.startswith("f") else "")}
    ped = CACHE / "20130606_g1k_3202_samples_ped_population.txt"
    if ped.exists():
        with open(ped) as f:
            f.readline()
            for line in f:
                p = line.strip().split()
                if len(p) >= 7:
                    cur = meta.setdefault(p[1], {"pop": "", "sex": ""})
                    if not cur["pop"] and p[6] not in ("", "NA"):
                        cur["pop"] = p[6]
                    if not cur["sex"]:
                        cur["sex"] = "M" if p[4] == "1" else ("F" if p[4] == "2" else "")
    donors = json.load(open(DATA / "donors_377.json"))
    for d in donors:
        sid = d.get("id")
        sp = (d.get("sp") or d.get("pop") or "").strip()
        if sp == "NA":
            sp = ""
        if sid and sid not in meta:
            meta[sid] = {"pop": sp, "sex": d.get("sex") or ""}
        elif sid and not meta[sid]["pop"] and sp:
            meta[sid]["pop"] = sp
    return meta


def pick_balanced_samples(bams, meta, n_want):
    """Select balanced diverse samples preferring those with existing .bai / smaller size."""
    hificnv_samples = {
        p.name.split(".")[1]
        for p in (CACHE / "hificnv_vcfs").glob("20231030_Batch1_hificnv.*.vcf.gz")
    }
    by_pop = collections.defaultdict(list)
    for samp, url, sz in bams:
        sp = meta.get(samp, {}).get("pop") or "OTHER"
        has_bai = (BAI_DIR / f"{samp}.bai").exists() or (CACHE / f"{samp}.bai").exists()
        in_hc = samp in hificnv_samples
        done = (SAMP_DIR / f"{samp}.json").exists()
        # Sort: already done first, then HiFiCNV overlap, then has_bai, then smaller BAM
        by_pop[sp].append((0 if done else 1, 0 if in_hc else 1, 0 if has_bai else 1, sz, samp, url, sp))
    for sp in by_pop:
        by_pop[sp].sort()
    chosen = []
    # Always include HG002 if present (already has .bai and standard GIAB benchmark)
    pop_order = ["EAS", "SAS", "EUR", "AMR", "AFR", "OTHER"]
    while len(chosen) < n_want:
        added = False
        for sp in pop_order:
            if by_pop[sp] and len(chosen) < n_want:
                rec = by_pop[sp].pop(0)
                chosen.append((rec[4], rec[5], rec[6]))
                added = True
        if not added:
            break
    return chosen


def ensure_bai(samp, url):
    legacy = CACHE / f"{samp}.bai"
    if legacy.exists() and legacy.stat().st_size > 100000:
        return legacy
    dest = BAI_DIR / f"{samp}.bai"
    if dest.exists() and dest.stat().st_size > 100000:
        return dest
    tmp = BAI_DIR / f"{samp}.bai.tmp"
    data = urllib.request.urlopen(url + ".bai", timeout=120).read()
    tmp.write_bytes(data)
    tmp.rename(dest)
    return dest


def measure_sample(samp, url, sp, clusters, workers, flank=1500):
    out_p = SAMP_DIR / f"{samp}.json"
    if out_p.exists() and out_p.stat().st_size > 1000:
        return json.load(open(out_p))

    t0 = time.time()
    bai = ensure_bai(samp, url)
    t_bai = time.time() - t0

    tls = threading.local()
    handles = []
    hlock = threading.Lock()

    def get_bam():
        b = getattr(tls, "bam", None)
        if b is None:
            b = pysam.AlignmentFile(url, "rb", index_filename=str(bai))
            tls.bam = b
            with hlock:
                handles.append(b)
        return b

    def proc_cluster(cl):
        c, cs, ce, items = cl
        # Retry up to 3 times on transient S3 read error
        for attempt in range(3):
            try:
                bam = get_bam()
                reads = []
                for r in bam.fetch(c, cs, ce):
                    if r.is_unmapped or r.is_duplicate:
                        continue
                    rs = r.reference_start
                    re_ = r.reference_end
                    if re_ is None or re_ <= rs:
                        continue
                    is_pri = not (r.is_secondary or r.is_supplementary)
                    is_mq20 = r.mapping_quality >= 20
                    reads.append((rs, re_, is_pri, is_mq20))
                break
            except Exception as exc:
                # Reset handle and retry
                try:
                    tls.bam.close()
                except Exception:
                    pass
                tls.bam = None
                if attempt == 2:
                    return [(it[0], None, str(exc)) for it in items]
                time.sleep(1.0 * (attempt + 1))

        out = []
        for lid, _, s, e, is_ctrl in items:
            L = max(1, e - s)
            bp_pri = 0
            bp_all = 0
            bp_mq20 = 0
            bp_fl = 0
            fl_s, fl_e = max(0, s - flank), s
            fr_s, fr_e = e, e + flank
            for rs, re_, is_pri, is_mq20 in reads:
                if re_ <= (s if is_ctrl else fl_s) or rs >= (e if is_ctrl else fr_e):
                    continue
                ov = min(re_, e) - max(rs, s)
                if ov > 0:
                    bp_all += ov
                    if is_pri:
                        bp_pri += ov
                        if is_mq20:
                            bp_mq20 += ov
                if not is_ctrl and is_pri:
                    if fl_e > fl_s:
                        ovl = min(re_, fl_e) - max(rs, fl_s)
                        if ovl > 0:
                            bp_fl += ovl
                    ovr = min(re_, fr_e) - max(rs, fr_s)
                    if ovr > 0:
                        bp_fl += ovr
            pri_d = bp_pri / L
            all_d = bp_all / L
            fl_d = bp_fl / max(1, (fl_e - fl_s) + (fr_e - fr_s)) if not is_ctrl else 0.0
            mq_f = (bp_mq20 / bp_pri) if bp_pri > 0 else 0.0
            out.append((lid, (round(pri_d, 1), round(all_d, 1), round(fl_d, 1), round(mq_f, 2)), None))
        return out

    ctrl_vals = []
    locus_vals = {}
    n_err = 0
    done_cl = 0
    t_q = time.time()
    try:
        # Start widest clusters first so high-depth segdup blocks don't leave a long straggler tail
        ordered_clusters = sorted(clusters, key=lambda cl: -(cl[2] - cl[1]))
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(proc_cluster, cl) for cl in ordered_clusters]
            for fut in concurrent.futures.as_completed(futs):
                res_list = fut.result()
                done_cl += 1
                for lid, vals, err in res_list:
                    if err is not None:
                        n_err += 1
                        continue
                    if lid.startswith("__ctrl_"):
                        if vals[0] > 0:
                            ctrl_vals.append(vals[0])
                    else:
                        locus_vals[lid] = list(vals)
                if done_cl % 100 == 0 or done_cl == len(clusters):
                    print(f"   [{samp}] {done_cl}/{len(clusters)} clusters ({time.time()-t_q:.1f}s)...", flush=True)
    finally:
        for b in handles:
            try:
                b.close()
            except Exception:
                pass

    ref_cov = round(statistics.median(ctrl_vals), 2) if ctrl_vals else 0.0
    payload = {
        "sample": samp,
        "pop": sp,
        "ref_cov": ref_cov,
        "n_ctrl": len(ctrl_vals),
        "n_loci": len(locus_vals),
        "n_err": n_err,
        "elapsed_s": round(time.time() - t0, 1),
        "loci": locus_vals,  # lid -> [pri_depth, all_depth, flank_depth, mq20_frac]
    }
    out_p.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"DONE [{samp} {sp}] ref_cov={ref_cov}x (n_ctrl={len(ctrl_vals)}) loci={len(locus_vals)} err={n_err} bai={t_bai:.1f}s total={payload['elapsed_s']}s", flush=True)
    return payload


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=1)
    ap.add_argument("--workers", type=int, default=28)
    ap.add_argument("--flank", type=int, default=1500)
    ap.add_argument("--only", type=str, default="")
    args = ap.parse_args()

    ctrls = build_control_windows()
    targs = load_targets()
    clusters = cluster_targets(ctrls + targs, flank=args.flank, gap=2500)
    print(f"Prepared {len(ctrls)} control windows + {len(targs)} segdup loci -> {len(clusters)} BAM clusters (flank={args.flank} bp).", flush=True)

    bams = json.load(open(CACHE / "hprc_winnowmap_grch38_bams.json"))
    meta = load_sample_meta()
    if args.only:
        want = set(args.only.split(","))
        chosen = [(s, u, meta.get(s, {}).get("pop") or "") for s, u, _ in bams if s in want]
    else:
        chosen = pick_balanced_samples(bams, meta, args.n_samples)
    print(f"Running {len(chosen)} HPRC samples with {args.workers} workers: {[c[0] for c in chosen]}", flush=True)

    # Pre-download all missing .bai indices in parallel first (16 MB each, very fast)
    need_bai = [(s, u) for s, u, _ in chosen if not (SAMP_DIR / f"{s}.json").exists()]
    if need_bai:
        tb = time.time()
        print(f"Pre-fetching {len(need_bai)} .bai indices...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as bex:
            list(bex.map(lambda su: ensure_bai(su[0], su[1]), need_bai))
        print(f"Indices ready in {time.time()-tb:.1f}s.", flush=True)

    for samp, url, sp in chosen:
        measure_sample(samp, url, sp, clusters, args.workers, flank=args.flank)


if __name__ == "__main__":
    main()
