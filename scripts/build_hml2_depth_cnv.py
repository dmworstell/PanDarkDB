#!/usr/bin/env python3
"""
Build compact sequencing-depth copy-number & segdup validation JSON
(PanDarkDB/docs/data/hml2_depth_cnv.json) from verified HML-2 manuscript
depth-based CNV tables:
  - cnv_depth_summary.tsv (38 HML-2 loci, 416 per-sample depth rows)
  - copy_number_distributions.tsv (13 HML-2 loci, haplotype & person distributions)
  - cnv44_analysis_report.tsv (14 segdup/CNV loci, Bayesian error/CNV/segdup/array posteriors)
  - cnv_site_joint_depth_per_copy.v1.tsv (14 segdup/CNV loci, joint depth per-copy completeness)
"""
import collections
import csv
import json
import statistics
from pathlib import Path

MS = Path("/Users/Daniel/Documents/HML-2 manuscript work/project")
OUT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data/hml2_depth_cnv.json")

DEPTH_TSV = MS / "working/cnv_copy_state_reinterpretation_v1/source_snapshot/cnv_depth_summary.tsv"
DIST_TSV = MS / "working/catalog_cnv_array_inventory_agent/copy_number_distributions.tsv"
CNV44_TSV = MS / "working/current_cnv44_analysis_report_v1/cnv44_analysis_report.tsv"


def norm_loc(s: str) -> str:
    s = (s or "").strip()
    if s.startswith("HML-2_"):
        s = s[6:]
    return s


out = {}

# 1. Per-sample read-depth copy-number summary (38 loci)
by_loc = collections.defaultdict(list)
with open(DEPTH_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        loc = norm_loc(r["locus"])
        by_loc[loc].append(r)

for loc, rows in sorted(by_loc.items()):
    hcs = [float(r["hapcopies_all"]) for r in rows if r.get("hapcopies_all") not in ("", "NA", None)]
    bodies = [float(r["body_median_all"]) for r in rows if r.get("body_median_all") not in ("", "NA", None)]
    flanks = [float(r["flank_median_all"]) for r in rows if r.get("flank_median_all") not in ("", "NA", None)]
    het_fracs = [float(r["nucfreq_het_frac"]) for r in rows if r.get("nucfreq_het_frac") not in ("", "NA", None)]
    classes = collections.Counter(r.get("hap_class", "") for r in rows if r.get("hap_class"))
    samples = sorted({r["sample"] for r in rows if r.get("sample")})
    if not hcs:
        continue
    out[loc] = {
        "n_rows": len(rows),
        "n_samp": len(samples),
        "hc_min": round(min(hcs), 2),
        "hc_med": round(statistics.median(hcs), 2),
        "hc_max": round(max(hcs), 2),
        "body_med": round(statistics.median(bodies), 1) if bodies else None,
        "flank_med": round(statistics.median(flanks), 1) if flanks else None,
        "het_med": round(statistics.median(het_fracs) * 100, 3) if het_fracs else None,
        "classes": dict(classes.most_common()),
        # Keep up to 12 representative per-sample rows (sorted by hapcopies desc) for inspectable table
        "ex": [
            [
                r["sample"],
                r.get("region", ""),
                round(float(r["body_median_all"]), 1),
                round(float(r["flank_median_all"]), 1),
                round(float(r["hapcopies_all"]), 2),
                r.get("hap_class", ""),
            ]
            for r in sorted(
                [z for z in rows if z.get("hapcopies_all") not in ("", "NA", None) and z.get("body_median_all") not in ("", "NA", None) and z.get("flank_median_all") not in ("", "NA", None)],
                key=lambda z: -float(z["hapcopies_all"]),
            )[:10]
        ],
    }

# 2. Haplotype & person copy-number distributions (13 loci)
dist_hap = collections.defaultdict(list)
dist_per = collections.defaultdict(list)
with open(DIST_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        loc = norm_loc(r["locus"])
        cn = r["copy_number"]
        n = int(r["n"])
        if r["level"] == "haplotype_internal_units":
            dist_hap[loc].append([cn, n])
        elif r["level"] == "person_total_internal_units":
            dist_per[loc].append([cn, n])

for loc in set(dist_hap) | set(dist_per):
    entry = out.setdefault(loc, {})
    if dist_hap[loc]:
        entry["hap_dist"] = sorted(dist_hap[loc], key=lambda t: int(t[0]) if str(t[0]).isdigit() else 999)
    if dist_per[loc]:
        entry["per_dist"] = sorted(dist_per[loc], key=lambda t: int(t[0]) if str(t[0]).isdigit() else 999)

# 3. Bayesian assembly-error vs true-CNV vs segdup posteriors (14 loci)
c44_by_loc = collections.defaultdict(list)
with open(CNV44_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        loc = norm_loc(r["locus"])
        c44_by_loc[loc].append(r)

for loc, rows in c44_by_loc.items():
    entry = out.setdefault(loc, {})
    pe = [float(r["assembly_error_probability"]) for r in rows if r.get("assembly_error_probability") not in ("", "NA")]
    pc = [float(r["true_cnv_probability"]) for r in rows if r.get("true_cnv_probability") not in ("", "NA")]
    ps = [float(r["segdup_probability"]) for r in rows if r.get("segdup_probability") not in ("", "NA")]
    pa = [float(r["array_probability"]) for r in rows if r.get("array_probability") not in ("", "NA")]
    entry["c44"] = {
        "n": len(rows),
        "p_err": round(statistics.mean(pe), 2) if pe else None,
        "p_cnv": round(statistics.mean(pc), 2) if pc else None,
        "p_sd": round(statistics.mean(ps), 2) if ps else None,
        "p_arr": round(statistics.mean(pa), 2) if pa else None,
    }

OUT.write_text(json.dumps(out, separators=(",", ":")))
print(f"Wrote {OUT} ({OUT.stat().st_size/1024:.1f} KB, {len(out)} HML-2 loci with depth CNV / distribution / Bayesian QC data).")
