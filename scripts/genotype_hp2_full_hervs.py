#!/usr/bin/env python3
"""
Fast, idempotent HPRC Release 2 minigraph-cactus wave VCF genotyping (463 phased haplotypes)
across all unified full-span HERV proviruses and low-callability HERV/LTR loci in PanDarkDB.
Pre-downloads the .tbi index once to avoid parallel htslib index write races.
"""
from __future__ import annotations

import bisect
import collections
import gzip
import json
import os
import subprocess
import tempfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA = ROOT / "PanDarkDB/docs/data"
CACHE = ROOT / "PanDarkDB/scripts/.cache_non_hml2"
HP2_CACHE = CACHE / "hprc_v2_full_herv_genotypes.json.gz"
HPRC_VCF = (
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/"
    "release2/minigraph-cactus/hprc-v2.0-mc-grch38.wave.vcf.gz"
)
TBI_LOCAL = CACHE / "hprc-v2.0-mc-grch38.wave.vcf.gz.tbi"
STD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

# 1. Pre-fetch .tbi index ONCE so worker processes never race on downloading it
if not TBI_LOCAL.exists() or TBI_LOCAL.stat().st_size < 10000:
    print("Downloading HPRC v2 VCF .tbi index once...", flush=True)
    urllib.request.urlretrieve(HPRC_VCF + ".tbi", TBI_LOCAL)
print(f"Using local .tbi index: {TBI_LOCAL} ({TBI_LOCAL.stat().st_size/1e6:.2f} MB)", flush=True)

with gzip.open(DATA / "te_loci.json.gz", "rt") as f:
    loci = json.load(f)

hp2_map = {}
if HP2_CACHE.exists():
    with gzip.open(HP2_CACHE, "rt") as f:
        hp2_map = json.load(f)
print(f"Loaded {len(hp2_map):,} cached HPRC v2 genotypes.", flush=True)

to_query = []
for x in loci:
    if x.get("cls") != "HERV_Retroviridae":
        continue
    if x["id"] in hp2_map:
        continue
    if x.get("c") not in STD_CHROMS or (x.get("e", 0) - x.get("s", 0)) < 100:
        continue
    if x.get("parts") or (x.get("nh") or 0) < 500:
        to_query.append((x["id"], x["c"], int(x["s"]), int(x["e"])))

print(f"Queued {len(to_query):,} HERV loci for HPRC v2 VCF genotyping (6 workers, 50 loci/chunk)...", flush=True)


def run_chunk(chrom: str, chunk: list[tuple[str, str, int, int]]) -> dict:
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
                p = subprocess.run(
                    ["tabix", "-R", bed_path, HPRC_VCF],
                    cwd=str(CACHE),
                    text=True,
                    capture_output=True,
                    timeout=90,
                )
                if p.returncode == 0:
                    raw_lines = p.stdout.splitlines()
                    ok = True
                    break
                if attempt == 2:
                    print(f"  [WARN] {chrom} ({len(chunk)} loci) rc={p.returncode}: {p.stderr.strip()[:140]}", flush=True)
                else:
                    time.sleep(1.5 * (attempt + 1))
            except Exception as exc:
                if attempt == 2:
                    print(f"  [WARN] {chrom} ({len(chunk)} loci) exc={exc}", flush=True)
                else:
                    time.sleep(1.5 * (attempt + 1))
    finally:
        try:
            os.unlink(bed_path)
        except OSError:
            pass

    if not ok:
        return {}

    parsed = []
    for line in raw_lines:
        cols = line.split("\t", 9)
        if len(cols) < 9:
            continue
        pos = int(cols[1])
        ref_len = len(cols[3])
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
            gts = cols[9].split("\t")
            hap_del = {}
            hap_ins = {}
            n_call = 0
            alt_cnt = collections.Counter()
            h_idx = 0
            for g in gts:
                gt = g.split(":", 1)[0]
                for a in gt.replace("/", "|").split("|"):
                    if a != "." and a.isdigit():
                        ai = int(a)
                        n_call += 1
                        if 0 < ai <= len(deltas):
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
    default_max = 463 if chrom not in ("chrX", "chrY") else (350 if chrom == "chrX" else 112)
    res = {}
    for lid, _, s0, e0 in chunk_sorted:
        span = max(1, e0 - s0)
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
        sltr_thr = max(1200, int(0.60 * span))
        n_sltr_del = sum(1 for dl in hap_max_del.values() if abs(dl) >= sltr_thr)
        n_part_del = sum(1 for dl in hap_max_del.values() if 50 <= abs(dl) < sltr_thr)
        n_ins = len(hap_max_ins)
        n_full = max(0, med_nh - len(hap_max_del))
        sv_summary.sort(key=lambda t: (-t[2], -abs(t[1])))
        res[lid] = [med_nh, max_nh, n_full, n_sltr_del, n_part_del, n_ins, n_snv, sv_summary[:3]]
    return res


if to_query:
    by_chr = collections.defaultdict(list)
    for r in to_query:
        by_chr[r[1]].append(r)
    tasks = []
    for chrom, rows in sorted(by_chr.items()):
        rows.sort(key=lambda r: r[2])
        for i in range(0, len(rows), 50):
            tasks.append((chrom, rows[i : i + 50]))
    t0 = time.time()
    done = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(run_chunk, c, ch) for c, ch in tasks]
        for fut in as_completed(futs):
            part = fut.result()
            hp2_map.update(part)
            done += 1
            if done % 10 == 0 or done == len(tasks):
                print(f"  chunks {done}/{len(tasks)} ({len(hp2_map):,} loci, {time.time()-t0:.1f}s)", flush=True)
                with gzip.open(HP2_CACHE, "wt") as f:
                    json.dump(hp2_map, f, separators=(",", ":"))

n_att = n_sv = n_sltr = 0
for x in loci:
    h2 = hp2_map.get(x["id"])
    if h2:
        x["hp2"] = h2
        n_att += 1
        if (h2[3] + h2[4] + h2[5]) > 0:
            n_sv += 1
        if h2[3] > 0:
            n_sltr += 1

with gzip.open(DATA / "te_loci.json.gz", "wt") as f:
    json.dump(loci, f, separators=(",", ":"))

print(f"DONE! Attached HPRC v2 full-span genotypes to {n_att:,} HERV loci ({n_sv:,} with SV >=50 bp; {n_sltr:,} with solo-LTR/large deletion).")
for tid in ["HERV9NC_6q16.2", "HERV9NC_7q35", "HERVEA_1p21.1c"]:
    r = next((x for x in loci if x["id"] == tid), None)
    if r:
        print(f"  {tid}: nh={r['nh']} sd={r.get('sd')} hp2={r.get('hp2')}")
