#!/usr/bin/env python3
"""
Intersect the public HPRC Release 2 Fiber-seq FIRE chromatin accessibility peak atlas
(Stergachis / Vollger labs, https://s3.kopah.uw.edu/stergachis/public/HPRCv2/FIRE-peaks/peaks-hg38.bed.gz)
with all GRCh38 PanDarkDB dark-genome loci (HML-2, other HERVs, LINE-1, Alu, SVA, Solo-LTR,
miRNAs, lncRNA exons/promoters, pseudogene exons/promoters, ncORFs, and other ncRNAs).

Also integrates:
  - 39-donor HPRC HML-2 primary Fiber-seq all-fiber locus summary (`fiberseq_locus_summary.tsv`)
  - HPRC polymorphic trait FIRE-QTL q-values and PacBio 5mC flanking CpG methylation shifts
    (`03_polymorphic_traits_popgen_754hap.tsv`)

Outputs compact gzipped lookup JSON:
  PanDarkDB/docs/data/fiberseq_fire.json.gz
"""
from __future__ import annotations

import csv
import gzip
import json
import statistics
import subprocess
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA_DIR = ROOT / "PanDarkDB/docs/data"
PEAKS_GZ = ROOT / "PanDarkDB/scripts/.cache_fiberseq/peaks-hg38.bed.gz"
HML2_FIBER_TSV = Path(
    "/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/supplement/"
    "Panel_data/fiberseq_resolved/fiberseq_locus_summary.tsv"
)
POLY_TRAITS_TSV = ROOT / "pan_herv_reference_v1.0/tables/03_polymorphic_traits_popgen_754hap.tsv"
OUT_GZ = DATA_DIR / "fiberseq_fire.json.gz"

BIN_SIZE = 10_000


def load_json_maybe_gz(path: Path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def decode_exons(s0: int, rel_ex) -> list[tuple[int, int]]:
    if not isinstance(rel_ex, list) or not rel_ex:
        return []
    out = []
    for pair in rel_ex:
        if isinstance(pair, list) and len(pair) >= 2:
            a = int(s0) + int(pair[0])
            b = a + int(pair[1])
            out.append((a, b))
    return out


def build_target_intervals():
    """Load all PanDarkDB GRCh38 records and return interval index + uid metadata."""
    hml2 = load_json_maybe_gz(DATA_DIR / "hml2_322.json")
    loci = load_json_maybe_gz(DATA_DIR / "te_loci.json.gz")
    meis = load_json_maybe_gz(DATA_DIR / "mei_alu_sva.json.gz")
    sololtr = load_json_maybe_gz(DATA_DIR / "sololtr_217.json")
    mirnas = load_json_maybe_gz(DATA_DIR / "mirnas_1918.json.gz")
    lncrnas = load_json_maybe_gz(DATA_DIR / "lncrna_te_exons.json.gz")
    pseudos = load_json_maybe_gz(DATA_DIR / "pseudogenes_te.json.gz")
    ncorfs = load_json_maybe_gz(DATA_DIR / "ncorfs.json.gz")
    noncoding = load_json_maybe_gz(DATA_DIR / "noncoding_1992.json.gz")

    # uid -> list of (chrom, start, end) intervals to intersect
    # For multi-exon lncRNAs / pseudogenes, use TSS ± 1000 bp + exons so intronic noise is excluded.
    intervals: list[tuple[str, int, int, str]] = []
    uid_by_locus_id: dict[str, str] = {}
    uid_by_hml2_short: dict[str, str] = {}
    hml2_ids = set()

    for x in hml2:
        hml2_ids.add(x["id"])
        uid = f"hml2:{x['id']}"
        uid_by_locus_id[x["id"]] = uid
        loc = str(x.get("loc") or "")
        if loc:
            short = loc.replace("HML-2_", "")
            uid_by_hml2_short[short] = uid
            uid_by_hml2_short[loc] = uid
        c, s, e = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0)
        if c.startswith("chr") and s > 0 and e > s:
            intervals.append((c, s, e, uid))

    for x in loci:
        if x["id"] in hml2_ids:
            continue
        uid = f"loc:{x['id']}"
        uid_by_locus_id[x["id"]] = uid
        c, s, e = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0)
        if c.startswith("chr") and s > 0 and e > s:
            intervals.append((c, s, e, uid))

    for m in meis:
        uid = f"mei:{m['id']}"
        c, s, e = m.get("c", ""), int(m.get("s") or 0), int(m.get("e") or 0)
        if c.startswith("chr") and s > 0:
            # Non-ref insertions have s==e or tiny span; pad ±150 bp to capture integration-site chromatin
            if e <= s + 10:
                intervals.append((c, max(0, s - 150), max(s, e) + 150, uid))
            else:
                intervals.append((c, s, e, uid))

    for x in sololtr:
        uid = f"sltr:{x['lid']}"
        uid_by_locus_id.setdefault(x["lid"], uid)
        c, s, e = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0)
        if c.startswith("chr") and s > 0 and e > s:
            intervals.append((c, s, e, uid))

    for m in mirnas:
        uid = f"mir:{m['id']}"
        c, s, e = m.get("c", ""), int(m.get("s") or 0), int(m.get("e") or 0)
        if c.startswith("chr") and s > 0 and e > s:
            intervals.append((c, max(0, s - 250), e + 250, uid))

    lnc_ensg = set()
    for g in lncrnas:
        lnc_ensg.add(g["ensg"])
        uid = f"lnc:{g['ensg']}"
        c, s, e, st = g.get("c", ""), int(g.get("s") or 0), int(g.get("e") or 0), g.get("st", "+")
        if not (c.startswith("chr") and s > 0 and e > s):
            continue
        tss = e if st == "-" else s
        ivs = [(max(0, tss - 1000), tss + 1000)]
        ivs.extend(decode_exons(s, g.get("ex")))
        for a, b in ivs:
            intervals.append((c, a, b, uid))

    pg_ensg = set()
    for g in pseudos:
        pg_ensg.add(g["ensg"])
        uid = f"pg:{g['ensg']}"
        c, s, e, st = g.get("c", ""), int(g.get("s") or 0), int(g.get("e") or 0), g.get("st", "+")
        if not (c.startswith("chr") and s > 0 and e > s):
            continue
        tss = e if st == "-" else s
        ivs = [(max(0, tss - 1000), tss + 1000)]
        ivs.extend(decode_exons(s, g.get("ex")))
        for a, b in ivs:
            intervals.append((c, a, b, uid))

    for x in ncorfs:
        uid = f"orf:{x['id']}"
        c, s, e = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0)
        if c.startswith("chr") and s > 0 and e > s:
            intervals.append((c, s, e, uid))

    for x in noncoding:
        eid = str(x.get("ensg") or "").split(".")[0]
        if eid in lnc_ensg or eid in pg_ensg:
            continue
        uid = f"ncg:{x['ensg']}"
        c, s, e, st = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0), x.get("st", "+")
        if not (c.startswith("chr") and s > 0 and e > s):
            continue
        tss = e if st == "-" else s
        intervals.append((c, max(0, tss - 1000), tss + 1000, uid))
        for a, b in decode_exons(s, x.get("ex")):
            intervals.append((c, a, b, uid))

    # Build 10 kb bin lookup: bins[chrom][bin_idx] -> list of (s, e, uid)
    bins: dict[str, dict[int, list[tuple[int, int, str]]]] = defaultdict(lambda: defaultdict(list))
    for c, s, e, uid in intervals:
        b0 = s // BIN_SIZE
        b1 = e // BIN_SIZE
        # Cap giant spans (>500 kb) just in case
        if b1 - b0 > 60:
            b1 = b0 + 60
        cb = bins[c]
        for b in range(b0, b1 + 1):
            cb[b].append((s, e, uid))

    print(
        f"Indexed {len(intervals):,} target intervals across {len(bins)} chroms "
        f"({len(uid_by_locus_id):,} TE/HML-2 locus IDs)",
        flush=True,
    )
    return bins, uid_by_locus_id, uid_by_hml2_short


def main():
    t0 = time.time()
    if not PEAKS_GZ.exists() or PEAKS_GZ.stat().st_size < 600_000_000:
        raise SystemExit(f"peaks-hg38.bed.gz missing or incomplete: {PEAKS_GZ}")

    bins, uid_by_locus_id, uid_by_hml2_short = build_target_intervals()

    # Stream peaks-hg38.bed.gz via system gzip -dc for maximum throughput
    proc = subprocess.Popen(
        ["gzip", "-dc", str(PEAKS_GZ)],
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1 << 20,
    )
    assert proc.stdout is not None
    header_line = proc.stdout.readline().rstrip("\n").lstrip("#")
    hdr = header_line.split("\t")
    col = {name: i for i, name in enumerate(hdr)}

    i_chr = col["chrom"]
    i_s = col["start"]
    i_e = col["end"]
    i_pk = col["consensus_peak_id"]
    i_smp = col["sample_id"]
    i_cov = col["coverage"]
    i_fcov = col["fire_coverage"]
    i_frac = col["fire_cov_OV_cov"]
    i_ind = col["Individual_ID"]
    i_prim = col["is_primary_sample"]
    i_hsca = col["haplotype_distinct"]
    i_diff = col["diff"]
    i_hetv = col["has_het_variants"]

    all_primary_donors = set()
    all_primary_haps = set()

    # Per-UID accumulators:
    # uid -> dict(donors=set, haps=set, fire_sum=int, cov_sum=int, fracs=list[float],
    #             hsca_donors=set, max_diff=float, het_var=bool,
    #             peaks=dict[pk_id -> [min_s, max_e, haps_set, fsum, csum, hsca_set]])
    acc = {}
    n_rows = 0
    n_prim = 0
    n_hits = 0

    for line in proc.stdout:
        n_rows += 1
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= i_hetv:
            continue
        if parts[i_prim] != "TRUE":
            continue
        n_prim += 1
        ind = parts[i_ind]
        smp = parts[i_smp]
        all_primary_donors.add(ind)
        all_primary_haps.add(smp)

        chrom = parts[i_chr]
        cb = bins.get(chrom)
        if not cb:
            continue
        ps = int(parts[i_s])
        pe = int(parts[i_e])
        b0 = ps // BIN_SIZE
        b1 = pe // BIN_SIZE

        matched_uids = set()
        for b in range(b0, b1 + 1):
            bucket = cb.get(b)
            if not bucket:
                continue
            for ls, le, uid in bucket:
                if ps < le and pe > ls:
                    matched_uids.add(uid)

        if not matched_uids:
            continue
        n_hits += 1

        try:
            cov = int(float(parts[i_cov]))
            fcov = int(float(parts[i_fcov]))
            frac = float(parts[i_frac])
        except ValueError:
            continue

        pk_id = parts[i_pk]
        hd_cls = parts[i_hsca]
        is_hsca = hd_cls in (
            "Genetically haplotype-specific",
            "Epigenetically haplotype-selective",
            "Haplotype-selective",
        )
        h_diff = 0.0
        if is_hsca:
            try:
                h_diff = abs(float(parts[i_diff]))
            except ValueError:
                h_diff = 0.0
        has_hv = is_hsca and (parts[i_hetv] == "TRUE" or hd_cls == "Genetically haplotype-specific")

        for uid in matched_uids:
            st = acc.get(uid)
            if st is None:
                st = {
                    "donors": set(),
                    "haps": set(),
                    "fsum": 0,
                    "csum": 0,
                    "fracs": [],
                    "hsca": set(),
                    "hsca_g": set(),
                    "hsca_e": set(),
                    "mdiff": 0.0,
                    "hv": False,
                    "pks": {},
                }
                acc[uid] = st
            st["donors"].add(ind)
            st["haps"].add(smp)
            st["fsum"] += fcov
            st["csum"] += cov
            st["fracs"].append(frac)
            if is_hsca:
                st["hsca"].add(ind)
                if hd_cls == "Genetically haplotype-specific":
                    st["hsca_g"].add(ind)
                elif hd_cls == "Epigenetically haplotype-selective":
                    st["hsca_e"].add(ind)
                if h_diff > st["mdiff"]:
                    st["mdiff"] = h_diff
                if has_hv:
                    st["hv"] = True
            pke = st["pks"].get(pk_id)
            if pke is None:
                pke = [ps, pe, {smp}, fcov, cov, {ind} if is_hsca else set()]
                st["pks"][pk_id] = pke
            else:
                if ps < pke[0]:
                    pke[0] = ps
                if pe > pke[1]:
                    pke[1] = pe
                pke[2].add(smp)
                pke[3] += fcov
                pke[4] += cov
                if is_hsca:
                    pke[5].add(ind)

        if n_rows % 2_000_000 == 0:
            print(
                f"  Streamed {n_rows/1e6:.1f}M rows ({n_prim/1e6:.1f}M primary, "
                f"{len(acc):,} matched dark loci, {time.time()-t0:.1f}s)",
                flush=True,
            )

    proc.wait()
    print(
        f"Finished peaks-hg38.bed.gz: {n_rows:,} total rows, {n_prim:,} primary rows, "
        f"{len(all_primary_donors)} primary HPRC donors, {len(all_primary_haps)} haplotypes, "
        f"{len(acc):,} PanDarkDB loci with FIRE peaks ({time.time()-t0:.1f}s)",
        flush=True,
    )

    # Compact output dict
    out: dict[str, dict] = {}
    n_with_hsca = 0
    for uid, st in acc.items():
        csum = max(1, st["csum"])
        pooled = round(100.0 * st["fsum"] / csum, 1)
        med = round(100.0 * statistics.median(st["fracs"]), 1)
        mx = round(100.0 * max(st["fracs"]), 1)
        # Keep top 3 consensus peaks ranked by number of accessible haplotypes
        top_pks = sorted(st["pks"].values(), key=lambda x: (-len(x[2]), -x[3]))[:3]
        pks_compact = [
            [p[0], p[1], len(p[2]), round(100.0 * p[3] / max(1, p[4]), 1), len(p[5])]
            for p in top_pks
        ]
        rec = {
            "nd": len(st["donors"]),
            "nh": len(st["haps"]),
            "npk": len(st["pks"]),
            "pa": pooled,
            "ma": med,
            "xa": mx,
            "pks": pks_compact,
        }
        if st["hsca"]:
            n_with_hsca += 1
            rec["hsca"] = len(st["hsca"])
            rec["hd"] = round(st["mdiff"] * 100.0, 1)
            if st["hv"]:
                rec["hv"] = 1
            if st["hsca_g"]:
                rec["hg"] = len(st["hsca_g"])
            if st["hsca_e"]:
                rec["he"] = len(st["hsca_e"])
        out[uid] = rec

    # Merge Daniel's 39-donor HPRC HML-2 primary all-fiber summary (captures <20% actuation too!)
    n_hml2_merged = 0
    if HML2_FIBER_TSV.exists():
        with open(HML2_FIBER_TSV, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                loc = row["locus"].strip()
                uid = uid_by_hml2_short.get(loc) or uid_by_hml2_short.get(f"HML-2_{loc}")
                if not uid:
                    continue
                n_hml2_merged += 1
                entry = out.setdefault(uid, {})
                entry["h2"] = [
                    int(row["n_individuals"]),
                    int(row["n_haplotypes"]),
                    round(float(row["pooled_locus_actuation"]) * 100.0, 1),
                    round(float(row["median_haplotype_actuation"]) * 100.0, 1),
                    round(float(row["q1_haplotype_actuation"]) * 100.0, 1),
                    round(float(row["q3_haplotype_actuation"]) * 100.0, 1),
                    round(float(row["maximum_haplotype_actuation"]) * 100.0, 1),
                    round(float(row["active_haplotype_fraction"]) * 100.0, 1),
                    int(row["total_fire_coverage"]),
                    int(row["total_coverage"]),
                ]

    # Merge HPRC polymorphic trait FIRE-QTL q-values and PacBio 5mC flanking CpG shifts
    n_fq = 0
    n_mc5 = 0
    if POLY_TRAITS_TSV.exists():
        with open(POLY_TRAITS_TSV, "r", encoding="utf-8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                lid = row.get("locus_id", "")
                uid = uid_by_locus_id.get(lid)
                if not uid:
                    continue
                fq_raw = row.get("fire_min_q", "")
                mc_d_raw = row.get("mc5_het_delta_flank", "")
                mc_p_raw = row.get("mc5_het_p_flank", "")
                if fq_raw not in ("", "NA", "None"):
                    try:
                        fq = float(fq_raw)
                        entry = out.setdefault(uid, {})
                        if "fq" not in entry or fq < entry["fq"]:
                            entry["fq"] = float(f"{fq:.3g}")
                            n_fq += 1
                    except ValueError:
                        pass
                if mc_d_raw not in ("", "NA", "None"):
                    try:
                        md = round(float(mc_d_raw) * 100.0, 2)  # delta in % methylation points
                        mp = mc_p_raw if mc_p_raw not in ("", "NA", "None") else ""
                        entry = out.setdefault(uid, {})
                        if "mc5" not in entry or abs(md) > abs(entry["mc5"][0]):
                            entry["mc5"] = [md, mp]
                            n_mc5 += 1
                    except ValueError:
                        pass

    # Breakdown by record prefix
    by_pref = defaultdict(int)
    for uid, rec in out.items():
        if rec.get("nh"):
            by_pref[uid.split(":")[0]] += 1

    payload = {
        "_meta": {
            "cohort": "HPRC Release 2 Fiber-seq (LCLs)",
            "total_donors": len(all_primary_donors),
            "total_haps": len(all_primary_haps),
            "loci_with_fire_peaks": sum(1 for r in out.values() if r.get("nh")),
            "loci_with_hsca": n_with_hsca,
            "hml2_all_fiber_loci": n_hml2_merged,
            "loci_with_fire_qtl": n_fq,
            "loci_with_pacbio_5mc": n_mc5,
            "peak_rule": "fire_coverage >= 4 and accessible_fraction >= 20% (primary HPRC Rel. 2 runs)",
            "source_url": "https://s3.kopah.uw.edu/stergachis/public/HPRCv2/FIRE-peaks/peaks-hg38.bed.gz",
            "hub_url": "https://fiberseq.github.io/UCSC-Fiber-seq-hub/hub.txt",
        },
        "loci": out,
    }

    with gzip.open(OUT_GZ, "wt", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    sz_kb = OUT_GZ.stat().st_size / 1024
    print(f"Wrote {OUT_GZ} ({sz_kb:.1f} KB)", flush=True)
    print("Meta:", json.dumps(payload["_meta"], indent=2), flush=True)
    print("Loci with FIRE peaks by prefix:", dict(sorted(by_pref.items(), key=lambda x: -x[1])), flush=True)
    for sample_uid in ("hml2:GEVE_HML-2_chr1_155627590", "hml2:GEVE_HML-2_chr3_101691696", "loc:GEVE_HERVE_chrX_77295403"):
        if sample_uid in out:
            print(f"  SAMPLE {sample_uid}: {out[sample_uid]}", flush=True)


if __name__ == "__main__":
    main()
