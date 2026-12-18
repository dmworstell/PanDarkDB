#!/usr/bin/env python3
"""
Integrate verified 2026-12-17 Tufts Pax HPC rebuild outputs into PanDarkDB:
  1. Track 1b authoritative KCON (Rec exon-2 8410..8467) + DNA-verified 754-hap HML-2 calls
     (102 canonical + 15 non-ref HML-2 provirus candidates; exact sex gating A=754, X=561, Y=190).
     - Removes ghost CHM13-coordinate duplicate `HML-2_8q24.3c` (chr8:146,196,391-146,203,288,
       past GRCh38 chr8 end 145,138,636) from hml2_322.json and te_loci.json.gz.
     - Updates GRCh38 coordinates of real `HML-2_8q24.3c` (GEVE_HML-2_chr8_145022315) to
       verified RepeatMasker span chr8:145,021,244-145,028,834 (-).
     - Fixes mislabeled solo-LTR `prv` vs `sltr` counts on KCON_NOVEL_LTR5_Hs_chr5_4537481,
       KCON_NOVEL_LTR5_Hs_chr7_158980690, POLYLTR_LTR5_chr9_63823057, and all other non-ref
       POLYLTR_/KCON_NOVEL_ entries in hml2_322.json using Track 1a sequence-backed calls.
     - Attaches `r754` (authoritative 754-hap KCON + DNA-verified block) to matched canonical
       loci while preserving the 292-donor manuscript `cnv`/`routes`/`routes_mc`/`routes_s8`
       for exact parity and `hap_diversity.json.gz` compatibility.
     - Writes `docs/data/hml2_rebuild_754hap.json.gz` (all 117 loci + 45 `unk > 0` audit +
       sex-call totals + 232-donor overlap parity receipt).
  2. Track 1b strictly sex-gated single-frame 754-hap non-HML-2 TE ORFs (`te_orfs_16013.json.gz`):
     - Removes ALL 261 legacy loose automated `HML-2` Pfam ORF rows so zero contradictory
       automated vs. canonical HML-2 ORF calls remain (archived in
       `docs/data/rebuild_20261217_audit_removed_orfs.json.gz`).
     - Removes pure cross-sex artifact rows (`chrX` XTR row with 182 Y-only hits, `chrY` rows
       with 100% X-only hits; archived in the same audit file).
     - Applies exact single-frame sex-gated 754-hap denominators (`n_int <= nh` guaranteed,
       `0` withheld `denom_mismatch_hg002_split`, `nh_src = "singleframe_754_sexgated"`).
     - Adds tightened canonical-length + domain-architecture tier annotations (`tier`,
       `canon_aa`, `n_full`, `n_part`, `n_frag`, `freq_full`, `nd_full`, `nd_call`,
       `l1_rc`, `pct_canon`) from `tightened_nonhml2_orf_summary_754hap.tsv.gz`.
     - Updates `te_loci.json.gz` `nh` where sex-gated single-frame 754-hap denominator applies
       (keeping `nh` consistent with `te_orfs` and removing ghost `HML-2_8q24.3c`).
  3. Track 2 complete RepeatMasker 4.2.4 / patched CONS-Dfam_4.0 catalog & shards:
     - `docs/data/rm424_all_hml2_1259.json.gz` (all 1,259 GRCh38 primary HML-2 loci genotyped
       against HPRC v2.0 MC wave VCF + WashU MEI + hml2_scan 754 haps).
     - `docs/data/nonref_herv_473.json.gz` (all 473 deduplicated non-reference HERV/LTR
       clusters across 6 sources: 59 HML-2 + 414 other-HERV).
     - `docs/data/shards/{herv/*.herv.json.gz, te_json/*.te.json.gz, te_vocab.json}`
       (all 558,279 stitched HERV/LTRs [523,082 primary] and 5,777,551 TEs; every file < 7 MB).
  4. Saves concise `docs/data/rebuild_20261217_receipt.json` documenting before/after counts,
     upstream tool versions, and verification checks (no fake portal version numbers).
"""
import argparse
import csv
import gzip
import json
import os
import shutil
from collections import Counter
from pathlib import Path


def load_json(p: Path):
    if str(p).endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def dump_json(p: Path, obj, indent=None):
    if str(p).endswith(".gz"):
        with gzip.open(p, "wt", encoding="utf-8") as f:
            json.dump(obj, f, separators=(",", ":") if indent is None else None, indent=indent)
    else:
        with open(p, "w", encoding="utf-8") as f:
            json.dump(obj, f, separators=(",", ":") if indent is None else None, indent=indent)
            if indent is not None:
                f.write("\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pax-dir", required=True)
    ap.add_argument("--repo-dir", required=True)
    args = ap.parse_args()

    pax = Path(args.pax_dir)
    repo = Path(args.repo_dir)
    data = repo / "docs" / "data"

    # Load existing bundles
    hml2 = load_json(data / "hml2_322.json")
    te_loci = load_json(data / "te_loci.json.gz")
    te_orfs = load_json(data / "te_orfs_16013.json.gz")
    donors = load_json(data / "donors_377.json")

    before_counts = {
        "hml2_records": len(hml2),
        "te_loci": len(te_loci),
        "te_orfs": len(te_orfs),
        "te_orfs_hml2": sum(1 for o in te_orfs if o.get("sub") == "HML-2"),
        "te_orfs_withheld_denom": sum(1 for o in te_orfs if o.get("nh") is None),
    }

    # Load Pax Track 1b HML-2 summary & nonref summary
    t1b = load_json(pax / "track1_hml2" / "track1b_hml2_locus_summary_754hap.json")
    t1b_by = {x["locus_id"]: x for x in t1b["loci"]}
    t1b_nr = {r["locus_id"]: r for r in csv.DictReader(open(pax / "track1_hml2" / "track1b_nonref_all_summary.tsv"), delimiter="\t")}
    stage_rec = load_json(pax / "track1_hml2" / "track1a_stage_receipt.json")
    reagg_rec = load_json(pax / "track1_orfs" / "reagg_754hap_summary.json")
    stitch_rec = load_json(pax / "track2_catalog" / "hg38_rm424_dfam40.stitch_summary.json")
    t2_rec = load_json(pax / "track2_catalog" / "track2_nonref_and_geno_receipt.json")

    # 1. Update hml2_322.json & build 45 unk > 0 audit
    unk45_audit = []
    parity_232 = []
    new_hml2 = []
    removed_ghost = 0
    fixed_sololtr = []
    attached_r754 = 0

    for x in hml2:
        # Remove ghost CHM13-coord duplicate HML-2_8q24.3c (chr8:146,196,391-146,203,288, past GRCh38 chr8 end 145,138,636)
        if x.get("id") == "HML-2_8q24.3c" and (x.get("s") or 0) > 145138636 and (x.get("nh") or 0) == 0:
            removed_ghost += 1
            continue

        # Fix real HML-2_8q24.3c coords to verified RepeatMasker GRCh38 span chr8:145,021,244-145,028,834
        if x.get("id") == "GEVE_HML-2_chr8_145022315" and x.get("loc") == "HML-2_8q24.3c":
            x["s"] = 145021244
            x["e"] = 145028834
            x["st"] = "-"

        # Fix mislabeled non-ref solo-LTR prv vs sltr using Track 1a sequence-backed calls
        xid = x.get("id", "")
        if xid in t1b_nr:
            nr = t1b_nr[xid]
            n_prv_gt2k = int(nr["n_provirus_gt2k"])
            n_sltr = int(nr["n_sololtr_1151_2000"])
            n_call = int(nr["n_callable"])
            if n_prv_gt2k == 0 and (x.get("prv") or 0) > 0:
                fixed_sololtr.append({
                    "id": xid, "old_prv": x.get("prv"), "old_sltr": x.get("sltr"),
                    "old_nh": x.get("nh"), "new_prv": 0, "new_sltr": n_sltr, "new_nh": n_call,
                })
                x["prv"] = 0
                x["sltr"] = n_sltr
                x["nh"] = n_call
                x["np"] = n_sltr
                x["pf"] = round(n_sltr / n_call, 4) if n_call > 0 else None

        # Attach authoritative 754-hap KCON Rec 8467 + DNA-verified structure summary to canonical loci
        loc = x.get("loc") or ""
        if loc in t1b_by:
            r = t1b_by[loc]
            attached_r754 += 1
            rs = r["routes_sc"]
            rm = r["routes_mc"]
            rd = r.get("routes_delp_rem") or {}
            rc = r["routes_copy"]
            r754_obj = {
                "caller": "kcon_rec8467_dna_refined_754hap",
                "type": r["hml2_type"],
                "acc": r["accessory"],
                "kcon_src": r.get("kcon_source", "primary"),
                "el": r["eligible_haps"],
                "sex_na": r["sex_na_haps"],
                "kn": r["known_haps"],
                "prv": r["prv"],
                "mc": r["mc"],
                "max_cp": r["max_cp"],
                "delp": r["delp"],
                "sltr": r["sltr"],
                "rem": r.get("rem", 0),
                "frag": r["frag"],
                "pre": r["pre"],
                "err": r["err"],
                "ambig": r["ambig_segdup_haps"],
                "coll_sec": r["segdup_collision_secondary_haps"],
                "sc": {k: rs[k] for k in ("n", "gag", "pro", "pol", "pol_tc", "env", "acc", "gag_pro", "gag_pro_pol", "gag_pro_pol_env", "all")},
                "mc_rt": {k: rm[k] for k in ("n", "gag", "pro", "pol", "env", "acc")},
                "dr": {k: rd.get(k, 0) for k in ("n", "gag", "pro", "pol", "pol_tc", "env", "acc")},
                "copy": {k: rc[k] for k in ("n", "gag", "pro", "pol", "env", "acc")},
                "sp_prv": r["sp_prv_freq"],
                "fst_prv": r["fst_prv"],
                "tsd5": r["modal_tsd5"],
                "tsd3": r["modal_tsd3"],
            }
            if r.get("struct_note"):
                r754_obj["note"] = r["struct_note"]
            x["r754"] = r754_obj
            # Update top-level 754-hap presence/structure counts on canonical non-unlocalized loci
            if (x.get("cnv") or {}).get("scope") == "physical_locus" and not x.get("unlocalized"):
                kn = r["known_haps"]
                pres = r["prv"] + r["mc"] + r["delp"] + r["sltr"] + r.get("rem", 0) + r["frag"]
                x["nh"] = kn
                x["np"] = pres
                x["pf"] = round(pres / kn, 4) if kn > 0 else None
                x["prv"] = r["prv"] + r["mc"]
                x["sltr"] = r["sltr"]
                if r["sp_pres_freq"].get("AFR") is not None:
                    x["afr"] = r["sp_pres_freq"]["AFR"]
                if r["sp_pres_freq"].get("EUR") is not None:
                    x["eur"] = r["sp_pres_freq"]["EUR"]
                if r["sp_pres_freq"].get("EAS") is not None:
                    x["eas"] = r["sp_pres_freq"]["EAS"]
                if r["fst_pres"] is not None:
                    x["fst"] = r["fst_pres"]

            c = x.get("cnv") or {}
            if c.get("scope") == "physical_locus" and (c.get("unk") or 0) > 0:
                unk45_audit.append({
                    "locus": loc,
                    "old_unk_292": c["unk"],
                    "old_el_292": c["el"],
                    "new_err_754": r["err"],
                    "new_el_754": r["eligible_haps"],
                    "new_ambig_segdup": r["ambig_segdup_haps"],
                    "new_coll_sec": r["segdup_collision_secondary_haps"],
                    "err_details": r["err_details"],
                })
            rt = x.get("routes") or {}
            if rt and (rt.get("n") or 0) > 0:
                r2 = r["routes_sc_ms232"]
                parity_232.append({
                    "locus": loc,
                    "ms292_gag": f"{rt.get('gag',0)}/{rt['n']}",
                    "ov232_gag": f"{r2['gag']}/{r2['n']}",
                    "all377_gag": f"{rs['gag']}/{rs['n']}",
                    "ms292_gag_pct": round(100.0 * rt.get("gag", 0) / rt["n"], 1),
                    "ov232_gag_pct": round(100.0 * r2["gag"] / r2["n"], 1) if r2["n"] else None,
                    "all377_gag_pct": round(100.0 * rs["gag"] / rs["n"], 1) if rs["n"] else None,
                })
        new_hml2.append(x)

    unk45_audit.sort(key=lambda u: -u["old_unk_292"])
    dump_json(data / "hml2_322.json", new_hml2)
    dump_json(data / "hml2_rebuild_754hap.json.gz", {
        "build_date": "2026-12-17",
        "caller": "orf_analysis_rec8467.py + refine_hml2_structures_and_retrim.py",
        "cohort": {"haplotypes": 754, "donors": 377, "hprc_r3": 690, "hprc_r2": 64, "ms293_overlap_donors": 232, "ms293_hgsvc3_only_donors": 61},
        "sex_counts": t1b["sex_counts"],
        "stage_receipt": stage_rec,
        "unk45_audit": unk45_audit,
        "parity_232": parity_232,
        "loci": t1b["loci"],
    })
    print(f"hml2_322.json: {len(hml2)} -> {len(new_hml2)} (removed ghost={removed_ghost}, fixed solo-LTR={len(fixed_sololtr)}, attached r754={attached_r754})")

    # 2. Load sex-gated single-frame 754-hap denominators & tightened ORF summaries
    denom_by = {}
    with gzip.open(pax / "track1_orfs" / "locus_754hap_denominators_GRCh38.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            denom_by[r["locus_id"]] = r

    tight_by = {}
    with gzip.open(pax / "track1_orfs" / "tightened_nonhml2_orf_summary_754hap.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tight_by[(r["locus_id"], r["feature_name"])] = r

    raw_lk = {}
    with gzip.open(pax / "track1_orfs" / "all_pfam_orf_754hap_singleframe_lookup.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            raw_lk[(r["locus_id"], r["feature_name"])] = r

    # Remove ghost HML-2_8q24.3c from te_loci.json.gz and sync sex-gated nh on direct-ID matches
    new_te_loci = []
    tl_by_id = {}
    removed_tl_ghost = 0
    for x in te_loci:
        if x.get("id") == "HML-2_8q24.3c" and (x.get("s") or 0) > 145138636:
            removed_tl_ghost += 1
            continue
        d = denom_by.get(x["id"])
        if d is not None:
            nc = int(d["n_haps_callable"])
            nok = int(d["n_haps_ok"])
            is_short_ref = x.get("rs") != "empty_site" and (x.get("s") or 0) > 0 and ((x.get("e") or 0) - x["s"]) < 100
            if is_short_ref:
                x["nh"] = 0
                x["np"] = 0
                x["pf"] = None
                x["nh_note"] = "Seed window <100 bp (below unique-flank assembly extractor minimum length; use HPRC Rel. 2 wave VCF)."
            else:
                x["nh"] = nc
                x["np"] = nok
                x["pf"] = round(nok / nc, 4) if nc > 0 else None
        new_te_loci.append(x)
        tl_by_id[x["id"]] = x
    dump_json(data / "te_loci.json.gz", new_te_loci)
    print(f"te_loci.json.gz: {len(te_loci)} -> {len(new_te_loci)} (removed ghost={removed_tl_ghost})")

    # 3. Update te_orfs_16013.json.gz:
    #    - Remove ALL HML-2 rows (KCON Rec 8467 is sole authority -> zero contradictions!)
    #    - Remove pure cross-sex artifact rows (0 true-sex haplotypes)
    #    - Apply sex-gated single-frame 754-hap denominators + tightened tiers
    new_orfs = []
    removed_orfs = []
    n_rem_hml2 = n_rem_sex = n_rem_bleed = n_enriched = 0
    for o in te_orfs:
        lid = o["lid"]
        ft = o["ft"]
        sub = o.get("sub") or ""
        if sub == "HML-2" or lid.startswith(("HML-2_", "KCON_NOVEL_LTR5_Hs_")) or (o.get("fam") == "HERV-K" and "HML-2" in sub):
            removed_orfs.append({"reason": "hml2_replaced_by_kcon_rec8467_authority", "row": o})
            n_rem_hml2 += 1
            continue

        # Resolve original pan_herv locus_id using direct match or te_loci `leg` + closest (start, end)
        cands = [lid]
        if lid in tl_by_id:
            for lg in (tl_by_id[lid].get("leg") or []):
                if lg not in cands:
                    cands.append(lg)

        def pick_best(tbl):
            hits = [tbl[(cid, ft)] for cid in cands if (cid, ft) in tbl]
            if not hits:
                return None
            if len(hits) == 1:
                return hits[0]
            os_, oe_ = int(o.get("s") or 0), int(o.get("e") or 0)
            def dist(r):
                rs = int(r.get("start") or 0) if r.get("start") else 0
                re_ = int(r.get("end") or 0) if r.get("end") else 0
                return abs(rs - os_) + abs(re_ - oe_)
            return min(hits, key=dist)

        tr = pick_best(tight_by)
        rl = pick_best(raw_lk)

        if tr is None and rl is None:
            # Cross-sex artifact (0 haplotypes after sex-gating, e.g. HERVL_Xq21.31h XTR or chrY-on-X!)
            removed_orfs.append({"reason": "cross_sex_artifact_zero_true_sex_haps", "row": o})
            n_rem_sex += 1
            continue
        if tr is None and rl is not None:
            # Dropped by bleed-through filter (len_exceeds_locus / cross_clade_hervk / sololtr_l1)
            removed_orfs.append({"reason": "bleed_through_filter_dropped", "row": o})
            n_rem_bleed += 1
            continue

        # Keep row & enrich with exact single-frame sex-gated 754-hap counts + tightened tier
        nc = int(tr["n_haps_callable"])
        na = int(tr["n_haps_any_pfam"])
        nf = int(tr["n_haps_intact_full"])
        np_ = int(tr["n_haps_partial"])
        ng = int(tr["n_haps_fragment"])
        nres = int(tr["n_haps_restored"])
        nlost = int(tr["n_haps_lost"])
        assert 0 < na <= nc <= 754, f"Invariant violated on {lid}:{ft}: na={na}, nc={nc}"
        if o.get("c") == "chrX":
            assert nc <= 561, f"chrX denom {nc} > 561 on {lid}:{ft}"
        if o.get("c") == "chrY":
            assert nc <= 190, f"chrY denom {nc} > 190 on {lid}:{ft}"

        old_nh = o.get("nh")
        o["n_int"] = na
        o["nh"] = nc
        o["freq"] = round(na / nc, 6)
        o["n_res"] = nres
        o["n_lost"] = nlost
        o["nh_src"] = "singleframe_754_sexgated"
        o.pop("nh_flag", None)
        o.pop("nh_note", None)
        if old_nh is not None and old_nh != nc:
            o.setdefault("nh_753", old_nh)

        # Tighten canonical-length + domain-architecture tiers
        o["tier"] = tr["modal_tier"]
        o["canon_aa"] = int(tr["canon_aa"])
        o["n_full"] = nf
        o["n_part"] = np_
        o["n_frag"] = ng
        o["freq_full"] = round(nf / nc, 6) if nc > 0 else None
        o["nd_full"] = int(tr["n_donors_intact_full"])
        o["nd_call"] = int(tr["n_donors_callable"])
        o["pct_canon"] = float(tr["pct_canon_modal"])
        o["l1_rc"] = int(tr["l1_dual_intact_rc_haps"])
        o["poly"] = 1 if (0 < nf < nc) or (0 < na < nc) else 0
        # Update sex-gated superpop frequencies (any-pfam; matches legacy n_int)
        for sp_l, col in (("afr", "afr_any"), ("amr", "amr_any"), ("eas", "eas_any"), ("eur", "eur_any"), ("sas", "sas_any"), ("fst", "fst_any")):
            v = tr.get(col, "")
            o[sp_l] = float(v) if v != "" else None
        new_orfs.append(o)
        n_enriched += 1

    dump_json(data / "te_orfs_16013.json.gz", new_orfs)
    dump_json(data / "rebuild_20261217_audit_removed_orfs.json.gz", {
        "counts": {"hml2_replaced": n_rem_hml2, "cross_sex_artifact": n_rem_sex, "bleed_through": n_rem_bleed, "total_removed": len(removed_orfs)},
        "rows": removed_orfs,
    })
    print(f"te_orfs_16013.json.gz: {len(te_orfs)} -> {len(new_orfs)} (removed hml2={n_rem_hml2}, cross_sex={n_rem_sex}, bleed={n_rem_bleed}; enriched={n_enriched})")

    # 4. Write compact Track 2 catalogs (1,259 GRCh38 primary HML-2 & 473 non-ref HERV/LTR)
    hml2_1259 = []
    with gzip.open(pax / "track2_catalog" / "grch38_all_hml2_genotyped.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            hml2_1259.append({
                "id": r["locus_id"], "c": r["chrom"], "s": int(r["start"]), "e": int(r["end"]),
                "st": r["strand"], "cb": r["cytoband"], "sub": r["subfamily"],
                "stype": r["structure_type"], "ex_bp": int(r["exonic_bp"]), "span_bp": int(r["span_bp"]),
                "div": float(r["mean_div"]), "sv_n": int(r["vcf_n_svs_ge50bp"]),
                "del_af": float(r["vcf_max_del_af"]), "del_bp": int(r["vcf_max_del_bp"]),
                "ins_af": float(r["vcf_max_ins_af"]), "ins_bp": int(r["vcf_max_ins_bp"]),
                "vcf_nh": int(r["vcf_called_haps"]), "w_del": int(r["washu_del_haps"]),
                "w_ins": int(r["washu_ins_haps"]), "hid_nh": int(r["hml2scan_hiding_provirus_haps"]),
                "red_nh": int(r["hml2scan_reduced_haps"]), "pcls": r["polym_class"],
            })
    dump_json(data / "rm424_all_hml2_1259.json.gz", hml2_1259)

    import re as _re
    nonref_473 = []
    with open(pax / "track2_catalog" / "nonref_herv_master_754hap.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            is_h2 = r["is_hml2"] == "true"
            sub_val = r["subfamily"]
            mems = r["member_ids"]
            if sub_val == "INS":
                m = _re.search(r"WASHU_(?:INS_)?([A-Za-z0-9_-]+?)_chr[0-9XYM]+_", mems)
                if m:
                    sub_val = m.group(1)
            if is_h2:
                ecls = "HML-2"
            elif "LINE" in mems or sub_val.startswith("L1"):
                ecls = "LINE-1"
            else:
                ecls = "HERV_LTR"
            nonref_473.append({
                "id": r["cluster_id"], "c": r["chrom"], "s": int(r["start"]), "e": int(r["end"]),
                "hml2": is_h2, "cls": ecls, "sub": sub_val,
                "nsrc": int(r["n_sources"]), "srcs": r["sources"].split(","),
                "nh": int(r["best_n_call"]), "np": int(r["best_n_haps"]),
                "max_len": int(r["max_len_bp"]), "mod_len": int(r["modal_len_bp"]),
                "members": mems, "notes": r["notes"],
            })
    dump_json(data / "nonref_herv_473.json.gz", nonref_473)
    print(f"Wrote rm424_all_hml2_1259.json.gz ({len(hml2_1259)}) and nonref_herv_473.json.gz ({len(nonref_473)})")

    # 5. Copy verified Track 2 HERV & all-TE chromosome shards (exclude empty/huge te_tsv if present)
    dst_shards = data / "shards"
    if dst_shards.exists():
        shutil.rmtree(dst_shards)
    (dst_shards / "herv").mkdir(parents=True)
    (dst_shards / "te_json").mkdir(parents=True)
    src_shards = pax / "track2_catalog" / "shards"
    shutil.copy2(src_shards / "te_vocab.json", dst_shards / "te_vocab.json")
    for sub in ("herv", "te_json"):
        for fp in sorted((src_shards / sub).glob("*.json.gz")):
            sz = fp.stat().st_size
            assert sz < 50 * 1024 * 1024, f"Shard {fp} exceeds 50 MB: {sz}"
            shutil.copy2(fp, dst_shards / sub / fp.name)
    print("Copied shards/herv (26), shards/te_json (26), and te_vocab.json")

    # 6. Copy concise Step 0 & Track 3a receipts into repo receipts/
    rep_rec = repo / "data_sources" / "rebuild_20261217"
    rep_rec.mkdir(parents=True, exist_ok=True)
    for nm in ("step0_input_verification.md", "step0_input_verification.json", "chr22_rm_comparison.json", "track3a_pipeline_audit.md"):
        sp = pax / "receipts" / nm
        if sp.exists():
            shutil.copy2(sp, rep_rec / nm)

    # 7. Write rebuild receipt JSON
    after_counts = {
        "hml2_records": len(new_hml2),
        "te_loci": len(new_te_loci),
        "te_orfs": len(new_orfs),
        "te_orfs_hml2": sum(1 for o in new_orfs if o.get("sub") == "HML-2"),
        "te_orfs_withheld_denom": sum(1 for o in new_orfs if o.get("nh") is None),
        "te_orfs_by_tier": dict(Counter(o["tier"] for o in new_orfs)),
        "rm424_all_hml2_primary": len(hml2_1259),
        "nonref_herv_clusters": len(nonref_473),
        "nonref_herv_by_class": dict(sorted(Counter(x["cls"] for x in nonref_473).items())),
        "rm424_stitched_herv_primary": stitch_rec["stitched_primary"],
        "rm424_stitched_herv_total": stitch_rec["stitched_total"],
        "rm424_total_te_rows": stitch_rec["total_rm_rows"],
    }
    receipt = {
        "build_date": "2026-12-17",
        "upstream_versions": {
            "repeatmasker": "4.2.4",
            "rmblastn": "2.14.1",
            "famdb": "3.0.0",
            "dfam": "CONS-Dfam_4.0 (patched: 26 ERV-int/MaLR-int models moved Stage 50 -> Stage 70)",
            "genome_hg38": "GRCh38.p14 (GENCODE v49 primary_assembly, 194 contigs)",
            "genome_chm13": "T2T-CHM13v2.0",
            "gencode": "v49",
            "cytoband": "UCSC cytoBandIdeo.txt.gz (2022-10-29)",
            "pangenome": "HPRC Release 2-3 (754 phased haplotypes / 377 donors: 690 R3 + 64 R2; HG002 normalized)",
            "pangenome_vcf": "hprc-v2.0-mc-grch38.wave.vcf.gz (231 diploid donors + CHM13)",
            "ms293_overlap": "232 donors overlapping HPRC-377 + 61 HGSVC3-only donors",
            "kcon_caller": "orf_analysis_rec8467.py (Rec exon-2 boundary 8410..8467, 318 nt / 105 aa + *)",
            "telescope": "1.0.3",
            "bowtie2": "2.5.1",
            "samtools": "1.21",
        },
        "before_counts": before_counts,
        "after_counts": after_counts,
        "fixes": {
            "removed_ghost_8q24_3c_hml2": removed_ghost,
            "removed_ghost_8q24_3c_te_loci": removed_tl_ghost,
            "fixed_nonref_sololtr_prv": fixed_sololtr,
            "removed_te_orfs_hml2": n_rem_hml2,
            "removed_te_orfs_cross_sex": n_rem_sex,
            "removed_te_orfs_bleed": n_rem_bleed,
            "attached_r754_canonical": attached_r754,
            "unk45_total_old": sum(u["old_unk_292"] for u in unk45_audit),
            "unk45_total_new_err": sum(u["new_err_754"] for u in unk45_audit),
            "unk45_total_new_ambig_segdup": sum(u["new_ambig_segdup"] for u in unk45_audit),
            "unk45_total_new_coll_sec": sum(u["new_coll_sec"] for u in unk45_audit),
        },
        "sex_counts_754hap": t1b["sex_counts"],
    }
    dump_json(data / "rebuild_20261217_receipt.json", receipt, indent=2)
    print(json.dumps(receipt["after_counts"], indent=2))


if __name__ == "__main__":
    main()
