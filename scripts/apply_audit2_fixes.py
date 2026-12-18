#!/usr/bin/env python3
"""
Apply PanDarkDB second-audit (2026-12-17) data fixes from documented existing sources:

1. Issue 1 (HML-2 interactive vs. curated 292-donor reconciliation):
   Rebuild `hap_diversity.json.gz["hml2"]` directly from the manuscript's exact
   single-source eligibility and structural-observation matrix
   (`Figure_1_structural_observation_cells.tsv`, 292 donors / 584 haplotypes;
   excludes duplicate T2T-HG002v1.1 `hg002v1.1.*` because donor NA24385 is already
   in the 292-donor panel) paired with `catalog_reclassified.tsv` primary ORF calls
   (and `combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz` fallback
   for the single `HML-2_7p22.1` `HG00658 pat` cell whose catalog row is flagged
   `assembly_artifact`).
   - All 99 physical loci now have interactive HML-2 tables (including `HML-2_Xq21.33`).
   - Interactive total equals `Table_S5.known_haplotypes` (and <= `eligible_haplotypes`)
     for all 99/99 physical loci; 0 exceed eligible, 0 differ from called.
   - Structural state codes map 1:1 to Table S5:
     P = Provirus (single-copy), M = Multi-copy, S = Solo-LTR,
     D = Deletion-bearing provirus, R = LTR-bearing remnant,
     I = Internal fragment, A = Pre-integration site (pipeline non-carrier sentinel).
   - Preserves MSA-derived stop/FS/insertion coordinates (`stop_aa`, `stop_lbl`, `fs_aa`,
     `ins_aa`, `ins_lbl`, `ins_detail`, `stops`, `fss`, `canon`, `pos`, `dels`) and
     `unk_r` uncalled reasons for all 45 physical loci with `unk > 0`.
   - Unlocalized record buckets (4 loci) are flagged `scope: "unlocalized_record_bucket"`
     so no locus frequency is computed from a zero denominator.
   - Adds `ifrag` (`Internal fragment`), `na` (`not_applicable_haplotypes`),
     `up` (`unknown_ploidy_haplotypes`) to `hml2_322.json["cnv"]` so all 7 called
     structural states sum exactly to `kn` and `kn + unk == el` for all 99 physical loci.

2. Issue 2a (TE ORF denominator validation in `te_orfs_16013.json.gz`):
   `04_orf_intactness_by_locus_GRCh38.tsv` (v2 `clean_release.py`) splits collapsed
   `hg002v1#1` into `mat` + `pat` (754 haplotypes total), whereas
   `02_master_locus_catalog_GRCh38.tsv` (v1 `combine.py`) retains the collapsed 753-hap
   count, producing `n_int == nh_02 + 1` on 388 chrX/chrY rows and 3,064 autosomal rows.
   - Removes any silent `min(1.0, ...)` capping.
   - Uses exact 754-hap `n_called_haps` from `03_polymorphic_traits_popgen_754hap.tsv`
     when an exact `(locus_id, feature_name)` trait exists and `n_called_haps >= n_int`.
   - Sets `nh = 754, freq = 1.0` (`nh_src = "panel_max_754"`) for autosomal rows where
     `n_int == 754` (exact panel maximum; 377 diploid donors = 754 haplotypes).
   - For all remaining rows where `n_int > nh` (388 chrX/chrY + autosomal rows < 754
     without a 754-hap callable denominator locally), explicitly sets `nh = None` and
     `freq = None`, retains `nh_753` for auditability, and sets
     `nh_flag = "denom_mismatch_hg002_split"` plus `nh_note`.

3. Issue 2b (Separate provirus haplotype, Table S8 copy-level, and fragment route calls):
   - `routes`: strictly single-copy provirus haplotype-level counts (`n == cnv.prv`)
     for physical loci with `cnv.prv > 0` (so `n <= eligible` and `prv > 0` always).
   - `routes_mc`: provirus-bearing multi-copy haplotype counts (`n`, `gag`, etc.) when
     `cnv.mc > 0` (and combined `routes_all_prv` = `prv + mc` haplotypes).
   - `routes_s8`: exact Table S8 copy-level counts (`proviral_copy_rows`, `unit: "proviral_copy_rows"`)
     for all 55 loci in Table S8 (including multi-copy-only `1p31.1b`, `12q24.33`,
     `14q11.2`, and `7p22.1` `852` copy rows vs `335` single-copy + `247` multi-copy haps).
   - `frag_routes`: exact 292-donor fragment/remnant haplotype-level counts (`D + R + I`,
     excluding `hg002v1.1.*`) for loci with fragment/remnant haplotypes (e.g. `11q12.1`
     `0/584`, not `0/586`).
   - Non-Table-S5 `HML-2_17p13.1_hg38` is kept with `routes = None` and its reclassified
     counts preserved under `routes_non_s5` with `not_in_table_s5` note.

4. Issue 2c (Unlocalized groups):
   Keep positive group counts (`np`, `cnv.mc`, `cnv.prv`, etc.) and set `pf = None`,
   `nh = None`, `afr = None`, `eur = None`, `eas = None`, plus `unlocalized = 1` on
   the 4 `unlocalized_record_bucket` records.

5. Issue 5a (Durable unique `teorf` UIDs):
   Assign `uid = f"teorf:{lid}:{ft}:{c}:{s}-{e}:{st}"` on every row of
   `te_orfs_16013.json.gz` (verified unique across all 15,052 rows; fixes all 17
   duplicate `teorf:lid:ft` pairs while preserving legacy `teorf:lid:ft` disambiguation).
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "docs" / "data"
PAN_REF = ROOT.parent / "pan_herv_reference_v1.0" / "tables"
SINGLEFRAME_754 = ROOT / "data_sources" / "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz"
TABLE_04 = PAN_REF / "04_orf_intactness_by_locus_GRCh38.tsv"
MS_ROOT = Path("/Users/Daniel/Documents/HML-2 manuscript work")

# Alignment-verified stop codons omitted from missense_* in catalog_reclassified.tsv
# because the caller truncated at '*' or emitted a deletion token:
# - HML-2_19q13.42 rec: CCA -> TGA (P105*) in 587/587 cluster_rec_alignment_slices.jsonl.gz records
#   (emitted as P105del after the 2026-09-15 Rec exon-boundary correction).
# - HML-2_19p12d pro: TCA -> TAA (S264*) in HG02451 pat type1_KCON MSA (emitted as S264del).
# - HML-2_1q24.1 rec: R20* in HG03209 h1 cluster_rec_alignment_slices.jsonl.gz (15-27del patch).
VERIFIED_STOP_PATCHES = {
    ("HML-2_19q13.42", "rec"): (105, "P105*", True),
    ("HML-2_19p12d", "pro"): (264, "S264*", True),
    ("HML-2_1q24.1", "rec"): (20, "R20*", False),
}

F1_CELLS = MS_ROOT / "project/manuscript/supplement/Figure_1_structural_observation_cells.tsv"
TABLE_S5 = MS_ROOT / "project/manuscript/supplement/Table_S5_artifact_filtered_structural_spectrum.tsv"
TABLE_S8 = MS_ROOT / "project/manuscript/supplement/Table_S8_artifact_filtered_orf_coding_potential.tsv"
CAT_RECL = MS_ROOT / "outputs/Analyses/Structural reclassification/catalog_reclassified.tsv"
HML2_ORF_TSV = MS_ROOT / "project/inputs/orf_analysis/current_v3r1/combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz"
SAMPLE_FRAME = MS_ROOT / "project/runtime_deploys/dating_101_grouped_compact_panel_overlay_e8da94cd21b0ee39/inputs/sampling_frame/human_sample_frame.tsv"

INTACT_STATES = {"Intact", "Intact_FS_End"}
GENES = ("gag", "pro", "pol", "env", "rec", "np9")
CANON_T2 = {"gag": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
CANON_T1 = {"gag": 666, "pro": 334, "pol": 874, "env": 581, "rec": 105, "np9": 74}
CAT_TO_CODE = {"ok": "I", "fs": "F", "stop": "S", "del": "D", "start": "T", "ins": "N", "abs": "A", "miss": "M"}

STATE_TO_CODE = {
    "Provirus": "P",
    "Multi-copy": "M",
    "Solo-LTR": "S",
    "Deletion-bearing provirus": "D",
    "LTR-bearing remnant": "R",
    "Internal fragment": "I",
    "Pre-integration site": "A",
}

STRUCT_PRIO = {
    "Provirus": 5,
    "Provirus_from_Multi": 4,
    "Deletion-bearing provirus": 3,
    "LTR-bearing remnant": 2,
    "Internal fragment": 2,
    "Fragment": 2,
    "Solo-LTR": 1,
}


def load_json(path: Path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(path.read_text(encoding="utf-8"))


def save_json(path: Path, obj, indent=None):
    if path.suffix == ".gz":
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8") as fh:
                    json.dump(obj, fh, separators=(",", ":"))
    else:
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=indent, separators=(",", ":") if indent is None else None)


def classify_row_orfs(r: dict | None, st_code: str, pt: str):
    """Return (mask, dis_code, per_gene_cats) for a single haplotype row."""
    if r is None or st_code in ("S", "A"):
        return 0, "------", {}
    g_ok = 1 if r.get("gag") in INTACT_STATES else 0
    pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
    po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
    e_ok = 1 if r.get("env") in INTACT_STATES else 0
    gppe_ok = 1 if (pt == "Type 1" and po_ok and e_ok) else 0
    acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
    mask = g_ok | (pr_ok << 1) | (po_ok << 2) | (e_ok << 3) | (gppe_ok << 4) | (acc_ok << 5)

    canon_map = CANON_T1 if pt == "Type 1" else CANON_T2
    gene_codes = []
    cats = {}
    for g in GENES:
        raw_st = r.get(g) or "NA"
        if raw_st == "NA":
            gene_codes.append("-")
            continue
        mtxt = r.get(f"missense_{g}") or ""
        del_pairs = [(int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)del", mtxt) if int(b) >= int(a)]
        tot_del = sum(b - a + 1 for a, b in del_pairs)
        if raw_st in INTACT_STATES:
            cat = "ok"
        elif raw_st == "Protein_Missing":
            # Protein_Missing occurs on D/R/I fragments and on M multi-copy proviruses with
            # deleted gene bodies (e.g., HML-2_1p31.1b pol, 7.55% cov, BODYLESS_UNIT_POL_ABSENT).
            cat = "abs"
        elif raw_st == "Deletion" or (raw_st in ("Frameshift", "Nonsense", "Fragment_Intact") and tot_del >= 0.35 * canon_map[g]):
            cat = "del"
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
        cats[g] = cat
    return mask, "".join(gene_codes), cats


def count_route_hit(counter: Counter, r: dict | None, pt: str):
    if r is None:
        return
    counter["n"] += 1
    g_ok = r.get("gag") in INTACT_STATES
    pr_ok = g_ok and r.get("pro") in INTACT_STATES
    po_ok = pr_ok and r.get("pol") in INTACT_STATES
    e_ok = r.get("env") in INTACT_STATES
    if g_ok:
        counter["gag"] += 1
    if pr_ok:
        counter["gag_pro"] += 1
    if po_ok:
        counter["gag_pro_pol"] += 1
    if pt == "Type 1" and po_ok and e_ok:
        counter["gag_pro_pol_env"] += 1
    if pt == "Type 1" and e_ok:
        counter["t1_env"] += 1
    if pt != "Type 1" and e_ok:
        counter["env"] += 1
    if r.get("rec") in INTACT_STATES:
        counter["rec"] += 1
    if r.get("np9") in INTACT_STATES:
        counter["np9"] += 1


def format_route_dict(c: Counter, unit: str, src: str) -> dict:
    return {
        "n": int(c["n"]),
        "gag": int(c["gag"]),
        "gag_pro": int(c["gag_pro"]),
        "gag_pro_pol": int(c["gag_pro_pol"]),
        "gag_pro_pol_env": int(c["gag_pro_pol_env"]),
        "t1_env": int(c["t1_env"]),
        "env": int(c["env"]),
        "rec": int(c["rec"]),
        "np9": int(c["np9"]),
        "unit": unit,
        "src": src,
    }


def pick_best_row(cands: list[dict], pt: str) -> dict | None:
    """Pick highest-priority PRESENT row for haplotype-level representation."""
    pres = [r for r in cands if r.get("observation_state") == "PRESENT"]
    if not pres:
        return cands[0] if cands else None

    def score(r):
        sp = STRUCT_PRIO.get(r.get("Structure") or "", 0)
        g_ok = 1 if r.get("gag") in INTACT_STATES else 0
        pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
        po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
        e_ok = 1 if r.get("env") in INTACT_STATES else 0
        acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
        try:
            wt = float(r.get("observation_weight") or 0)
        except ValueError:
            wt = 0.0
        return (sp, g_ok + pr_ok + po_ok + e_ok + acc_ok, g_ok, e_ok, wt, r.get("Source_Identifier") or "")

    return max(pres, key=score)


def main():
    # 1. Load metadata maps
    pop_map = {}
    with open(SAMPLE_FRAME, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sid = r.get("sample_id") or ""
            sp = r.get("superpopulation") or ""
            pop_map[sid] = sp if sp in ("AFR", "AMR", "EAS", "EUR", "SAS") else "UNK"

    s5_map = {}
    with open(TABLE_S5, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s5_map[r["locus"]] = r

    s8_map = {}
    with open(TABLE_S8, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s8_map[r["locus"]] = r

    # Index catalog_reclassified by (locus, sample, haplotype)
    cat_prim = defaultdict(list)
    cat_any = defaultdict(list)
    pt_by_loc = {}
    with open(CAT_RECL, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
                continue
            loc = r["Locus"]
            pt_raw = r.get("provirus_type") or ""
            if pt_raw in ("type1", "type2") and loc not in pt_by_loc:
                pt_by_loc[loc] = "Type 1" if pt_raw == "type1" else "Type 2"
            key = (loc, r["ID"], r["Haplotype"])
            cat_any[key].append(r)
            if r.get("record_relationship") == "primary_record":
                cat_prim[key].append(r)

    # Also collect Table S5-level `unk_r` observation_state_reason codes from Figure 1 + TSV
    tsv_fallback = defaultdict(list)
    tsv_unk_reasons = defaultdict(Counter)
    with gzip.open(HML2_ORF_TSV, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
                continue
            if r["ID"].startswith("hg002v1.1"):
                continue
            key = (r["Locus"], r["ID"], r.get("Haplotype") or "")
            tsv_fallback[key].append(r)
            if r.get("observation_state") == "UNKNOWN_TECHNICAL":
                rsn = r.get("observation_state_reason") or "UNRESOLVED_IN_TABLE_S5"
                tsv_unk_reasons[r["Locus"]][rsn] += 1

    # Load existing PanDarkDB data
    hml2 = load_json(DATA / "hml2_322.json")
    hd = load_json(DATA / "hap_diversity.json.gz")
    te_orfs = load_json(DATA / "te_orfs_16013.json.gz")
    old_hml2_div = hd.get("hml2", {})

    # 2. Rebuild HML-2 hap_diversity from Figure_1_structural_observation_cells.tsv
    loc_rows_counter = defaultdict(Counter)
    loc_dis_counts = defaultdict(lambda: {g: Counter() for g in GENES})
    loc_routes_prv = defaultdict(Counter)
    loc_routes_mc = defaultdict(Counter)
    loc_routes_frag = defaultdict(Counter)
    loc_bucket_rows = defaultdict(Counter)
    loc_pt = {}
    fallback_used = 0
    f1_unk_reason_counts = defaultdict(Counter)

    for loc, sr in s5_map.items():
        s8r = s8_map.get(loc)
        if s8r and s8r.get("provirus_type") in ("type1", "type2"):
            loc_pt[loc] = "Type 1" if s8r["provirus_type"] == "type1" else "Type 2"
        elif loc in pt_by_loc:
            loc_pt[loc] = pt_by_loc[loc]
        elif "type1" in loc.lower():
            loc_pt[loc] = "Type 1"
        else:
            loc_pt[loc] = "Type 2"

    with open(F1_CELLS, encoding="utf-8") as fh:
        for cell in csv.DictReader(fh, delimiter="\t"):
            loc = cell["locus"]
            sid = cell["sample"]
            hap = cell["haplotype"]
            elig = cell["eligibility"]
            state = cell["state"]
            reason = cell["reason"]
            sp = pop_map.get(sid, "UNK")
            pt = loc_pt.get(loc, "Type 2")

            if elig == "unlocalized_record_bucket":
                if state in STATE_TO_CODE:
                    st_c = STATE_TO_CODE[state]
                    loc_bucket_rows[loc][st_c] += 1
                continue
            if elig != "eligible":
                continue
            if state == "Unknown":
                f1_unk_reason_counts[loc][reason] += 1
                continue

            st_code = STATE_TO_CODE[state]
            cands = cat_prim.get((loc, sid, hap))
            if not cands and st_code in ("P", "M", "D", "R", "I"):
                cands = tsv_fallback.get((loc, sid, hap)) or cat_any.get((loc, sid, hap))
                if cands:
                    fallback_used += 1
            best = pick_best_row(cands or [], pt) if st_code in ("P", "M", "D", "R", "I") else None

            mask, dis_code, cats = classify_row_orfs(best, st_code, pt)
            loc_rows_counter[loc][(sp, st_code, mask, dis_code)] += 1

            if st_code in ("P", "M", "D", "R", "I"):
                for g, cat in cats.items():
                    loc_dis_counts[loc][g][cat] += 1
            if st_code == "P":
                count_route_hit(loc_routes_prv[loc], best, pt)
            elif st_code == "M":
                # Count multi-copy haplotype once if ANY retained proviral copy is intact
                pres_prv = [r for r in (cands or []) if r.get("observation_state") == "PRESENT" and r.get("Structure") in ("Provirus", "Provirus_from_Multi")]
                if pres_prv:
                    loc_routes_mc[loc]["n"] += 1
                    g_ok = any(r.get("gag") in INTACT_STATES for r in pres_prv)
                    pr_ok = any(r.get("gag") in INTACT_STATES and r.get("pro") in INTACT_STATES for r in pres_prv)
                    po_ok = any(r.get("gag") in INTACT_STATES and r.get("pro") in INTACT_STATES and r.get("pol") in INTACT_STATES for r in pres_prv)
                    e_ok = any(r.get("env") in INTACT_STATES for r in pres_prv)
                    gppe_ok = pt == "Type 1" and any(r.get("gag") in INTACT_STATES and r.get("pro") in INTACT_STATES and r.get("pol") in INTACT_STATES and r.get("env") in INTACT_STATES for r in pres_prv)
                    if g_ok:
                        loc_routes_mc[loc]["gag"] += 1
                    if pr_ok:
                        loc_routes_mc[loc]["gag_pro"] += 1
                    if po_ok:
                        loc_routes_mc[loc]["gag_pro_pol"] += 1
                    if gppe_ok:
                        loc_routes_mc[loc]["gag_pro_pol_env"] += 1
                    if pt == "Type 1" and e_ok:
                        loc_routes_mc[loc]["t1_env"] += 1
                    if pt != "Type 1" and e_ok:
                        loc_routes_mc[loc]["env"] += 1
                    if any(r.get("rec") in INTACT_STATES for r in pres_prv):
                        loc_routes_mc[loc]["rec"] += 1
                    if any(r.get("np9") in INTACT_STATES for r in pres_prv):
                        loc_routes_mc[loc]["np9"] += 1
            elif st_code in ("D", "R", "I"):
                count_route_hit(loc_routes_frag[loc], best, pt)

    # Also build exact single-copy vs provirus+mc routes_any check and compare against Table S5!
    new_hml2_div = {}
    loc_to_ids = defaultdict(list)
    for x in hml2:
        if x.get("loc"):
            loc_to_ids[x["loc"]].append(x["id"])

    preserve_keys = ("stop_aa", "stop_lbl", "fs_aa", "ins_aa", "ins_lbl", "ins_detail", "stops", "fss", "canon", "pos", "dels")
    phys_verified = 0
    for loc, sr in sorted(s5_map.items()):
        scope = sr.get("label_scope", "physical_locus")
        pt = loc_pt.get(loc, "Type 2")
        old_entry = old_hml2_div.get(loc)
        if isinstance(old_entry, str):
            old_entry = old_hml2_div.get(old_entry)
        old_dis = (old_entry or {}).get("dis") or {}

        if scope != "physical_locus":
            new_hml2_div[loc] = {
                "pt": pt,
                "scope": "unlocalized_record_bucket",
                "n": 0,
                "group_obs": int(sr.get("group_observed_haplotypes") or 0),
                "group_rec": int(sr.get("group_record_count") or 0),
                "rows": [],
                "dis": old_dis,
            }
            for xid in loc_to_ids.get(loc, []):
                if xid != loc:
                    new_hml2_div[xid] = loc
            continue

        el = int(sr["eligible_haplotypes"])
        kn = int(sr["known_haplotypes"])
        unk = int(sr["Unknown"])
        na = int(sr.get("not_applicable_haplotypes") or 0)
        up = int(sr.get("unknown_ploidy_haplotypes") or 0)

        rows_list = [
            [sp, st, mask, dc, cnt]
            for (sp, st, mask, dc), cnt in sorted(loc_rows_counter[loc].items())
        ]
        assert sum(r[-1] for r in rows_list) == kn, f"{loc}: sum {sum(r[-1] for r in rows_list)} != kn {kn}"
        for s5_col, code in STATE_TO_CODE.items():
            got = sum(r[-1] for r in rows_list if r[1] == code)
            exp = int(sr.get(s5_col) or 0)
            assert got == exp, f"{loc} {s5_col} ({code}): got {got} != exp {exp}"
        phys_verified += 1

        # Rebuild dis counts while preserving MSA-derived coordinates and updating canon lengths
        canon_map = CANON_T1 if pt == "Type 1" else CANON_T2
        new_dis = {}
        for g in GENES:
            gc = loc_dis_counts[loc][g]
            od = old_dis.get(g) or {}
            if not gc and not od:
                continue
            d_obj = {}
            for k in ("ok", "fs", "stop", "del", "start", "ins", "abs", "miss"):
                if gc.get(k, 0):
                    d_obj[k] = int(gc[k])
            od_eff = dict(od)
            patch = VERIFIED_STOP_PATCHES.get((loc, g))
            if patch and d_obj.get("stop", 0) > 0:
                s_aa, s_lbl, set_pos = patch
                od_eff.setdefault("stop_aa", s_aa)
                od_eff.setdefault("stop_lbl", s_lbl)
                if set_pos:
                    od_eff.setdefault("pos", s_lbl)
            for pk in preserve_keys:
                if pk in od_eff:
                    d_obj[pk] = od_eff[pk]
            d_obj["canon"] = canon_map[g]
            new_dis[g] = d_obj

        entry = {
            "pt": pt,
            "scope": "physical_locus",
            "cohort": "292_donors_table_s5",
            "n": kn,
            "el": el,
            "kn": kn,
            "unk": unk,
            "na": na,
            "up": up,
            "rows": rows_list,
            "dis": new_dis,
        }
        new_hml2_div[loc] = entry
        for xid in loc_to_ids.get(loc, []):
            if xid != loc:
                new_hml2_div[xid] = loc

    # Preserve unk_r strictly for all 45 physical loci with unk > 0 (merging TSV technical codes + F1 reasons)
    old_unk_r = hd.get("unk_r") or {}
    new_unk_r = {}
    for loc, sr in sorted(s5_map.items()):
        if sr.get("label_scope") != "physical_locus":
            continue
        if int(sr.get("Unknown") or 0) <= 0:
            continue
        codes = []
        if loc in tsv_unk_reasons:
            codes.extend(k for k, _ in tsv_unk_reasons[loc].most_common())
        for rsn, _ in f1_unk_reason_counts[loc].most_common():
            if rsn not in codes and rsn != "explicit_technical_unknown":
                codes.append(rsn)
        if not codes:
            codes = list(old_unk_r.get(loc) or ["UNRESOLVED_IN_TABLE_S5"])
        new_unk_r[loc] = codes

    hd["hml2"] = new_hml2_div
    hd["unk_r"] = new_unk_r
    hd["hml2_meta"] = {
        "cohort": "292 HPRC donors (584 autosomal haplotypes; excludes duplicate T2T-HG002v1.1 because NA24385 is already represented)",
        "source_cells": "Figure_1_structural_observation_cells.tsv (matches Table S5 on all 99 physical loci)",
        "source_orfs": "catalog_reclassified.tsv (primary_record; 1 cell fallback HML-2_7p22.1 HG00658 pat)",
        "state_codes": {v: k for k, v in STATE_TO_CODE.items()},
        "sex_eligibility": "Female = 2 X / 0 Y (144 donors); Male = 1 X / 1 Y (144 donors); Unknown sex = 0 X / 0 Y (4 donors, 8 excluded partitions).",
        "physical_loci": phys_verified,
        "fallback_cells": fallback_used,
    }
    save_json(DATA / "hap_diversity.json.gz", hd)
    if "--hap-div-only" in sys.argv[1:]:
        print(f"Rebuilt hap_diversity.json.gz ({phys_verified} physical loci, fallback={fallback_used}).")
        return

    # 3. Update hml2_322.json (cnv ifrag/na/up, routes separation, unlocalized bucket cleanup)
    n_routes_prv = 0
    n_routes_s8 = 0
    n_routes_frag = 0
    n_unloc_fixed = 0
    for x in hml2:
        loc = x.get("loc") or ""
        sr = s5_map.get(loc)
        s8r = s8_map.get(loc)

        if sr and x.get("cnv"):
            cnv = x["cnv"]
            scope = sr.get("label_scope", "physical_locus")
            cnv["scope"] = scope
            cnv["ifrag"] = int(sr.get("Internal fragment") or 0)
            cnv["na"] = int(sr.get("not_applicable_haplotypes") or 0)
            cnv["up"] = int(sr.get("unknown_ploidy_haplotypes") or 0)
            cnv["miss_re"] = int(sr.get("missing_reassigned") or 0)
            cnv["miss_no"] = int(sr.get("missing_no_retained_record") or 0)
            cnv["exp_tu"] = int(sr.get("explicit_technical_unknown") or 0)
            cnv["grp_rec"] = int(sr.get("group_record_count") or 0)
            cnv["grp_obs"] = int(sr.get("group_observed_haplotypes") or 0)

            if scope != "physical_locus":
                # Unlocalized record bucket: keep group counts, remove locus frequency / zero denom
                x["pf"] = None
                x["nh"] = None
                x["afr"] = None
                x["eur"] = None
                x["eas"] = None
                x["unlocalized"] = 1
                x["routes"] = None
                x.pop("routes_mc", None)
                x.pop("routes_all_prv", None)
                x.pop("frag_routes", None)
                if s8r and int(s8r.get("proviral_copy_rows") or 0) > 0:
                    pt_s8 = "Type 1" if s8r["provirus_type"] == "type1" else "Type 2"
                    gpp = int(s8r["gag_pro_pol_route_compatible"])
                    env_c = int(s8r["env_compatible"])
                    x["routes_s8"] = {
                        "n": int(s8r["proviral_copy_rows"]),
                        "gag": int(s8r["gag_compatible"]),
                        "gag_pro": int(s8r["gag_pro_route_compatible"]),
                        "gag_pro_pol": gpp,
                        "gag_pro_pol_env": min(gpp, env_c) if pt_s8 == "Type 1" else 0,
                        "t1_env": env_c if pt_s8 == "Type 1" else 0,
                        "env": env_c if pt_s8 == "Type 2" else 0,
                        "rec": int(s8r["accessory_compatible"]) if pt_s8 == "Type 2" else 0,
                        "np9": int(s8r["accessory_compatible"]) if pt_s8 == "Type 1" else 0,
                        "unit": "proviral_copy_rows",
                        "src": "Table_S8_unlocalized_bucket",
                    }
                    n_routes_s8 += 1
                else:
                    x.pop("routes_s8", None)
                if x.get("acc") and x.get("routes_s8"):
                    acc_g = "np9" if x.get("acc") == "Np9" else "rec"
                    an = x["routes_s8"]["n"]
                    ao = x["routes_s8"].get(acc_g, 0)
                    x["acc_st"] = f"Intact ({ao}/{an} proviral copy rows)" if ao > 0 else f"Disrupted / deleted (0/{an} proviral copy rows)"
                n_unloc_fixed += 1
                continue

            # Physical locus
            x.pop("unlocalized", None)
            pt = loc_pt.get(loc, x.get("pt") or "Type 2")
            prv_c = loc_routes_prv.get(loc)
            mc_c = loc_routes_mc.get(loc)
            frag_c = loc_routes_frag.get(loc)

            if prv_c and prv_c["n"] > 0:
                x["routes"] = format_route_dict(prv_c, "single_copy_provirus_haplotypes", "Figure1_catalog_reclassified_292")
                assert x["routes"]["n"] == cnv["prv"], f"{loc}: routes.n {x['routes']['n']} != prv {cnv['prv']}"
                n_routes_prv += 1
            else:
                x["routes"] = None

            if mc_c and mc_c["n"] > 0:
                x["routes_mc"] = format_route_dict(mc_c, "multicopy_provirus_haplotypes", "Figure1_catalog_reclassified_292")
            else:
                x.pop("routes_mc", None)

            if (prv_c and prv_c["n"] > 0) or (mc_c and mc_c["n"] > 0):
                comb = Counter()
                for src_c in (prv_c, mc_c):
                    if src_c:
                        comb.update(src_c)
                if comb["n"] > 0:
                    x["routes_all_prv"] = format_route_dict(comb, "provirus_bearing_haplotypes", "Figure1_catalog_reclassified_292")
            else:
                x.pop("routes_all_prv", None)

            if s8r and int(s8r.get("proviral_copy_rows") or 0) > 0:
                pt_s8 = "Type 1" if s8r["provirus_type"] == "type1" else "Type 2"
                gpp = int(s8r["gag_pro_pol_route_compatible"])
                env_c = int(s8r["env_compatible"])
                old_rt = x.get("routes") or {}
                gppe = min(gpp, env_c) if pt_s8 == "Type 1" else 0
                if pt_s8 == "Type 1" and old_rt.get("n") == int(s8r["proviral_copy_rows"]):
                    gppe = old_rt.get("gag_pro_pol_env", gppe)
                x["routes_s8"] = {
                    "n": int(s8r["proviral_copy_rows"]),
                    "gag": int(s8r["gag_compatible"]),
                    "gag_pro": int(s8r["gag_pro_route_compatible"]),
                    "gag_pro_pol": gpp,
                    "gag_pro_pol_env": gppe,
                    "t1_env": env_c if pt_s8 == "Type 1" else 0,
                    "env": env_c if pt_s8 == "Type 2" else 0,
                    "rec": int(s8r["accessory_compatible"]) if pt_s8 == "Type 2" else 0,
                    "np9": int(s8r["accessory_compatible"]) if pt_s8 == "Type 1" else 0,
                    "unit": "proviral_copy_rows",
                    "src": "Table_S8",
                }
                # Sanity check: for 1q22 and all mc=0 physical loci, routes matches Table S8
                if cnv["mc"] == 0 and x["routes"]:
                    assert x["routes"]["n"] == x["routes_s8"]["n"], f"{loc} mc=0 routes.n != s8.n"
                n_routes_s8 += 1
            else:
                x.pop("routes_s8", None)

            if frag_c and frag_c["n"] > 0:
                x["frag_routes"] = format_route_dict(frag_c, "fragment_or_remnant_haplotypes", "Figure1_catalog_reclassified_292")
                exp_frag = cnv["delp"] + cnv["rem"] + cnv["ifrag"]
                assert x["frag_routes"]["n"] == exp_frag, f"{loc}: frag_routes.n {x['frag_routes']['n']} != {exp_frag}"
                n_routes_frag += 1
            else:
                x.pop("frag_routes", None)

            # Update frag flag cleanly: fragment-only when no provirus and no multi-copy provirus
            has_prv = cnv["prv"] > 0 or bool(mc_c and mc_c["n"] > 0)
            has_frag = bool(frag_c and frag_c["n"] > 0)
            if has_frag and not has_prv:
                x["frag"] = 1
            else:
                x.pop("frag", None)

            # Recompute acc_st cleanly from reconciled 292-donor panel counts and Rec boundary fix
            if x.get("acc"):
                acc_g = "np9" if x.get("pt") == "Type 1" or x.get("acc") == "Np9" else "rec"
                if x.get("routes_all_prv"):
                    a_tot = x["routes_all_prv"]["n"]
                    a_ok = x["routes_all_prv"].get(acc_g, 0)
                    a_unit = "proviruses"
                elif x.get("frag_routes"):
                    a_tot = x["frag_routes"]["n"]
                    a_ok = x["frag_routes"].get(acc_g, 0)
                    a_unit = "fragments"
                else:
                    a_tot = 0
                    a_ok = 0
                    a_unit = ""
                if a_tot > 0:
                    if a_ok > 0:
                        x["acc_st"] = f"Intact ({a_ok}/{a_tot} {a_unit})"
                    else:
                        ad = (new_hml2_div.get(loc) or {}).get("dis", {}).get(acc_g) or {}
                        dom_k = max(
                            ("stop", "fs", "start", "ins", "del", "abs", "miss"),
                            key=lambda k: int(ad.get(k) or 0),
                        )
                        dom_v = int(ad.get(dom_k) or 0)
                        if dom_k == "stop" and dom_v > 0 and ad.get("stop_lbl"):
                            x["acc_st"] = f"Nonsense · {ad['stop_lbl']} (0/{a_tot} {a_unit})"
                        elif dom_k in ("stop", "fs", "start", "ins") and dom_v > 0:
                            lbl_map = {"stop": "Nonsense", "fs": "Frameshift", "start": "Start lost", "ins": "Insertion"}
                            x["acc_st"] = f"{lbl_map[dom_k]} (0/{a_tot} {a_unit})"
                        else:
                            x["acc_st"] = f"Disrupted / deleted (0/{a_tot} {a_unit})"
                else:
                    x["acc_st"] = ""

        elif x.get("routes") and not x.get("cnv"):
            # E.g. HML-2_17p13.1_hg38 (not in Table S5)
            old_rt = dict(x["routes"])
            old_rt["src"] = "catalog_reclassified_not_in_table_s5"
            old_rt["unit"] = "primary_provirus_rows"
            x["routes_non_s5"] = old_rt
            x["routes"] = None

        # Ensure HGNC:39026 ERVK-19 alias is searchable on CURATED_ERVK-28 (HML-2_19q12 / K(C19),
        # verified identical locus chr19:27,637,497-27,646,574 - matching UniProt O71037 5/5 peptides).
        if x.get("id") == "CURATED_ERVK-28":
            aliases = [a.strip() for a in (x.get("alias") or "").split(",") if a.strip()]
            if "ERVK-19" not in aliases:
                if "ERVK-28" in aliases:
                    aliases.insert(aliases.index("ERVK-28") + 1, "ERVK-19")
                else:
                    aliases.append("ERVK-19")
                x["alias"] = ", ".join(aliases)

    save_json(DATA / "hml2_322.json", hml2)

    # 4. Fix te_orfs_16013.json.gz denominators (single-frame 754-haplotype combine) and durable unique UIDs.
    # Uses data_sources/04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz aggregated directly from
    # pan_herv_orf_records_GRCh38.tsv (752 haps, excluding collapsed hg002v1#1, fail-closed presence_call)
    # plus split hg002v1#mat and hg002v1#pat extraction manifests and pan_herv_clean_pfam_orfs_GRCh38.tsv.gz.
    r02 = {}
    if (PAN_REF / "02_master_locus_catalog_GRCh38.tsv").is_file():
        with open(PAN_REF / "02_master_locus_catalog_GRCh38.tsv", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r02[r["locus_id"]] = int(r["n_interrogated_haps"])

    r04_by_coord = defaultdict(list)
    if TABLE_04.is_file():
        with open(TABLE_04, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r04_by_coord[(r["chrom"], int(r["start"]), int(r["end"]), r["feature_name"])].append(r)

    te754 = {}
    with gzip.open(SINGLEFRAME_754, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            te754[(r["locus_id"], r["feature_name"])] = r

    # Exact upstream aliases for renamed/merged HML-2 ORF rows (also resolved via TABLE_04 coordinates)
    alias_02 = {
        "HML-2_19p12c": "DISCOV_HERV_K_chr19_22231576_22231577",
    }

    n_sf754 = 0
    n_withheld = 0
    seen_uids = set()
    missing_note = "Withheld: no verified single-frame 754-haplotype callable count is available."

    for o in te_orfs:
        lid = o["lid"]
        ft = o["ft"]
        chrom = o.get("c") or ""
        s = int(o.get("s") or 0)
        e = int(o.get("e") or 0)
        st = o.get("st") or "."
        uid = f"teorf:{lid}:{ft}:{chrom}:{s}-{e}:{st}"
        assert uid not in seen_uids, f"Duplicate durable UID: {uid}"
        seen_uids.add(uid)
        o["uid"] = uid

        n_int = int(o.get("n_int") or 0)
        rec = None
        cands = r04_by_coord.get((chrom, s, e, ft), [])
        if len(cands) == 1:
            rec = te754.get((cands[0]["locus_id"], ft))
        elif len(cands) > 1:
            for cr in cands:
                if int(cr["n_haplotypes_intact"]) == n_int and (cr["locus_id"], ft) in te754:
                    rec = te754[(cr["locus_id"], ft)]
                    break
        if rec is None:
            geve_src = o.get("geve_src") or lid
            rec = te754.get((geve_src, ft)) or te754.get((lid, ft)) or te754.get((alias_02.get(lid, ""), ft))

        # Reset derived denominator fields deterministically before assigning fresh values
        for fk in ("nh_753", "nh_flag", "nh_note", "nh_src"):
            o.pop(fk, None)

        if rec is not None:
            src_lid = rec["locus_id"]
            n_int_sf = int(rec["n_intact_754"])
            nh_sf = int(rec["n_interrogated"])
            assert n_int_sf == n_int, f"{uid}: n_int {n_int} != single-frame {n_int_sf} ({src_lid})"
            assert 0 < nh_sf <= 754, f"{uid}: invalid nh_sf={nh_sf}"
            assert 0 <= n_int <= nh_sf, f"{uid}: n_int {n_int} > nh_sf {nh_sf}"
            o["nh"] = nh_sf
            o["freq"] = round(n_int / nh_sf, 4)
            o["nh_src"] = "singleframe_754_combine"
            nh_02 = r02.get(src_lid)
            if nh_02 is not None and nh_02 != nh_sf:
                o["nh_753"] = int(nh_02)
            n_sf754 += 1
        else:
            o["nh"] = None
            o["freq"] = None
            o["nh_src"] = "withheld_missing_denom"
            o["nh_flag"] = "denom_missing_local"
            o["nh_note"] = missing_note
            n_withheld += 1

    # Double-check zero rows exceed denominator and zero capped/orphaned/withheld ratios remain
    bad = [o for o in te_orfs if o.get("nh") is not None and (o["n_int"] > o["nh"] or o["nh"] <= 0)]
    assert not bad, f"Found {len(bad)} rows still exceeding denominator!"
    assert n_withheld == 0, f"Expected 0 withheld te_orfs rows, got {n_withheld}!"
    assert all(o.get("nh_src") == "singleframe_754_combine" for o in te_orfs), "Unexpected nh_src!"
    assert all((o.get("nh") is None) == (o.get("freq") is None) for o in te_orfs), "nh/freq null mismatch!"
    save_json(DATA / "te_orfs_16013.json.gz", te_orfs)

    print("PanDarkDB audit2 fixes applied successfully:")
    print(f"  HML-2 physical loci verified against Table S5: {phys_verified}/99 (fallback cells: {fallback_used})")
    print(f"  HML-2 unk_r loci: {len(new_unk_r)}")
    print(f"  HML-2 routes: prv_hap={n_routes_prv}, table_s8_copy={n_routes_s8}, frag_hap={n_routes_frag}, unloc_cleaned={n_unloc_fixed}")
    print(
        f"  TE ORFs ({len(te_orfs)}): unique_uids={len(seen_uids)}, singleframe_754_combine={n_sf754}, "
        f"withheld={n_withheld}"
    )


if __name__ == "__main__":
    main()
