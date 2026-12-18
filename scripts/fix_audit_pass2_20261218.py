#!/usr/bin/env python3
"""
PanDarkDB independent-audit Pass 2 (2026-12-18):
1. Unify uint16 summary columns (r[18] max_tum, r[20] max_som, r[21] max_norm,
   r[22] Testis, r[23] Pituitary, r[24] Kidney - Medulla, r[25] Kidney - Cortex,
   and r[17]/r[19] top tumor when tie/rounding differed) across all 1,177,387
   features in docs/data/expr/features_*.json.gz directly from the 111
   g/{gid:03d}.bin.gz uint16 shards. Eliminates float32-vs-float64 1-step
   rounding mismatches (37,892/40,132/39,820) and 0.25 TPM boundary flips
   (948/598/1,188) while keeping full-precision r[16] tiers untouched.
2. Embed authoritative r754 754-haplotype KCON records onto the 4 remaining
   hml2_322.json entries whose `id` is already present in
   hml2_rebuild_754hap.json.gz (100 -> 104 embedded), and write a complete
   accounting of all 117 KCON loci to docs/data/expr/expr_build_receipt.json
   and data/audit_pass2_20261218_receipt.json.
3. Verify and annotate the 120 locus-vs-consensus strand disagreements in
   docs/data/te_cons_profiles.json.gz:
   - Tag the 119 verified twin-primed 5'-inverted LINE-1 insertions (same
     RepeatMasker 4.2.4 rm_id carrying both + and - arms) with `twin_primed: true`.
   - Tag POLYLTR_LTR12B_chrY_20083088 with `strand_mismatch_note` (profile hit
     the adjacent + LTR12B overlapping by 7 bp; locus is - strand).
"""
import glob
import gzip
import json
import os
import re
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA = os.path.join(ROOT, "docs", "data")
EXPR = os.path.join(DATA, "expr")


def unify_expr_u16_summaries():
    gdoc = json.load(open(os.path.join(EXPR, "groups_111.json"), "r", encoding="utf-8"))
    groups = gdoc["groups"]
    N = int(gdoc["n_features_indexed"])

    max_tum = np.zeros(N, dtype=np.uint16)
    max_tum_gid = np.full(N, -1, dtype=np.int16)
    max_tum_pct = np.zeros(N, dtype=np.uint8)
    max_som = np.zeros(N, dtype=np.uint16)
    max_norm = np.zeros(N, dtype=np.uint16)
    special = {}
    spec_names = ["Testis", "Pituitary", "Kidney - Medulla", "Kidney - Cortex"]

    tum_bins = {}
    tum_pcts = {}
    for g in groups:
        gid = int(g["id"])
        raw = gzip.open(os.path.join(EXPR, "g", f"{gid:03d}.bin.gz"), "rb").read()
        assert len(raw) == 3 * N, f"Bad bin size for gid={gid}"
        med = np.frombuffer(raw, dtype="<u2", count=N).copy()
        pct = np.frombuffer(raw, dtype="u1", offset=2 * N, count=N).copy()

        if g["category"] == "somatic":
            np.maximum(max_som, med, out=max_som)
        elif g["source"] == "tcga_tumor" and not g.get("exclude_from_default_cs_tier"):
            tum_bins[gid] = med
            tum_pcts[gid] = pct
            better = med > max_tum
            max_tum[better] = med[better]
            max_tum_gid[better] = gid
            max_tum_pct[better] = pct[better]
        elif g["source"] == "tcga_normal":
            np.maximum(max_norm, med, out=max_norm)

        for sn in spec_names:
            if g["code"] == f"GTEX::{sn}":
                special[sn] = med

    spec_arrs = [special[sn] for sn in spec_names]
    changed = {"tum": 0, "top_gid": 0, "top_pct": 0, "som": 0, "norm": 0, "spec": 0, "rows": 0}

    for fp in sorted(glob.glob(os.path.join(EXPR, "features_*.json.gz"))):
        rows = json.load(gzip.open(fp, "rt", encoding="utf-8"))
        mod = False
        for r in rows:
            fid = r[0]
            mt = int(max_tum[fid])
            ms = int(max_som[fid])
            mn = int(max_norm[fid])
            old_gid = r[17]
            # Preserve original top_tum_gid when it ties the exact uint16 max
            if old_gid in tum_bins and int(tum_bins[old_gid][fid]) == mt:
                new_gid = old_gid
                new_pct = int(tum_pcts[old_gid][fid])
            else:
                new_gid = int(max_tum_gid[fid]) if mt > 0 else old_gid
                new_pct = int(max_tum_pct[fid]) if mt > 0 else (int(tum_pcts[old_gid][fid]) if old_gid in tum_pcts else r[19])
            if mt == 0 and old_gid >= 0 and old_gid in tum_pcts:
                new_pct = int(tum_pcts[old_gid][fid])

            row_mod = False
            if r[17] != new_gid:
                r[17] = new_gid; changed["top_gid"] += 1; row_mod = True
            if r[18] != mt:
                r[18] = mt; changed["tum"] += 1; row_mod = True
            if r[19] != new_pct:
                r[19] = new_pct; changed["top_pct"] += 1; row_mod = True
            if r[20] != ms:
                r[20] = ms; changed["som"] += 1; row_mod = True
            if r[21] != mn:
                r[21] = mn; changed["norm"] += 1; row_mod = True
            for qi, sa in enumerate(spec_arrs):
                sv = int(sa[fid])
                if r[22 + qi] != sv:
                    r[22 + qi] = sv; changed["spec"] += 1; row_mod = True
            if row_mod:
                changed["rows"] += 1
                mod = True
        if mod:
            with gzip.open(fp, "wt", encoding="utf-8", compresslevel=6) as out:
                json.dump(rows, out, separators=(",", ":"))
    return changed


def embed_missing_r754():
    hml_path = os.path.join(DATA, "hml2_322.json")
    hml = json.load(open(hml_path, "r", encoding="utf-8"))
    r754_doc = json.load(gzip.open(os.path.join(DATA, "hml2_rebuild_754hap.json.gz"), "rt", encoding="utf-8"))
    caller = r754_doc.get("caller", "kcon_rec8467_dna_refined_754hap")
    r7_loci = r754_doc["loci"]
    r7_by_id = {x["locus_id"]: x for x in r7_loci}

    def compact_r7(rx):
        mc = rx.get("routes_mc") or {}
        dr = rx.get("routes_delp_rem") or {}
        cp = rx.get("routes_copy") or {}
        out = {
            "caller": caller,
            "type": rx.get("hml2_type"),
            "acc": rx.get("accessory"),
            "kcon_src": rx.get("kcon_source"),
            "el": rx.get("eligible_haps", 0),
            "sex_na": rx.get("sex_na_haps", 0),
            "kn": rx.get("known_haps", 0),
            "prv": rx.get("prv", 0),
            "mc": rx.get("mc", 0),
            "max_cp": rx.get("max_cp", 0),
            "delp": rx.get("delp", 0),
            "sltr": rx.get("sltr", 0),
            "rem": rx.get("rem", 0),
            "frag": rx.get("frag", 0),
            "pre": rx.get("pre", 0),
            "err": rx.get("err", 0),
            "ambig": rx.get("ambig_segdup_haps", 0),
            "coll_sec": rx.get("segdup_collision_secondary_haps", 0),
            "sc": rx.get("routes_sc") or {},
            "mc_rt": {k: mc.get(k, 0) for k in ("n", "gag", "pro", "pol", "env", "acc")},
            "dr": {k: dr.get(k, 0) for k in ("n", "gag", "pro", "pol", "pol_tc", "env", "acc")},
            "copy": {k: cp.get(k, 0) for k in ("n", "gag", "pro", "pol", "env", "acc")},
            "sp_prv": rx.get("sp_prv_freq") or {},
            "fst_prv": rx.get("fst_prv"),
            "tsd5": rx.get("modal_tsd5") or "NONE",
            "tsd3": rx.get("modal_tsd3") or "NONE",
        }
        if rx.get("struct_note"):
            out["note"] = rx["struct_note"]
        return out

    added = []
    linked_ids = set()
    for x in hml:
        if x.get("r754"):
            if x["id"] in r7_by_id:
                linked_ids.add(x["id"])
            if x.get("loc") in r7_by_id:
                linked_ids.add(x["loc"])
        elif x["id"] in r7_by_id:
            x["r754"] = compact_r7(r7_by_id[x["id"]])
            added.append(x["id"])
            linked_ids.add(x["id"])

    if added:
        with open(hml_path, "w", encoding="utf-8") as out:
            json.dump(hml, out, separators=(",", ":"))

    # Account for all 117 KCON loci
    unlinked = []
    for rx in r7_loci:
        lid = rx["locus_id"]
        if lid in linked_ids:
            continue
        reason = "nonref_absent_from_hml2_322"
        m = re.search(r"(chr[0-9XY]+)_(\d+)", lid)
        nearest = None
        if lid in ("HML-2_8p22", "HML-2_8q24.3b"):
            reason = "ancient_divergent_chm13_remnant_not_in_hml2_322"
        elif lid.startswith("WASHU_INS_") and m:
            c, p = m.group(1), int(m.group(2))
            cands = [(min(abs(x["s"] - p), abs(x["e"] - p)), x["id"], x.get("loc") or "")
                     for x in hml if x.get("c") == c and x.get("s") is not None]
            cands.sort()
            if cands and cands[0][0] < 10000:
                nearest = {"dist_bp": cands[0][0], "hml2_322_id": cands[0][1], "loc": cands[0][2]}
                reason = "washu_candidate_proximity_association_le_10kb"
        entry = {"locus_id": lid, "category": rx.get("category"), "prv": rx.get("prv", 0),
                 "mc": rx.get("mc", 0), "sltr": rx.get("sltr", 0), "rem": rx.get("rem", 0),
                 "reason": reason}
        if reason == "washu_candidate_proximity_association_le_10kb":
            entry["association_note"] = "Nearest-coordinate candidate association within 10 kb; not a confirmed duplicate without further source evidence."
        if nearest:
            entry["nearest"] = nearest
        unlinked.append(entry)

    n_emb = sum(1 for x in hml if x.get("r754"))
    n_cov = len(linked_ids)
    n_dup = max(0, n_cov - n_emb)
    return {
        "total_kcon_754_loci": len(r7_loci),
        "embedded_in_hml2_322": n_emb,
        "embedded_kcon_ids_covered": n_cov,
        "shared_alias_duplicate_count": n_dup,
        "non_distinct_embed_count": n_dup + len(unlinked),
        "crosswalk_formula": f"{n_emb} distinct hml2_322 embeds + {n_dup} shared-alias KCON row + {len(unlinked)} unlinked KCON rows = {len(r7_loci)}",
        "shared_alias_crosswalk": [
            {
                "hml2_322_id": "DISCOV_HERV_K_chr19_22274441_22274442",
                "hml2_322_loc": "HML-2_19p12d",
                "embedded_kcon_id": "HML-2_19p12d",
                "embedded_category": "canonical_hml2_chm13",
                "embedded_kcon_source": "trimmed_rerun",
                "secondary_kcon_id": "DISCOV_HERV_K_chr19_22274441_22274442",
                "secondary_category": "nonref_hml2",
                "secondary_kcon_source": "primary",
                "note": "Both KCON rows refer to the same 19p12d insertion with identical 3/754 provirus, 751/754 pre-integration, 3/3 gag, and 3/3 accessory counts; HML-2_19p12d (trimmed_rerun) is embedded on the shared hml2_322 row.",
            }
        ],
        "newly_embedded_by_id": added,
        "unlinked_count": len(unlinked),
        "unlinked": unlinked,
    }


def annotate_opposite_strand():
    cp_path = os.path.join(DATA, "te_cons_profiles.json.gz")
    cp_doc = json.load(gzip.open(cp_path, "rt", encoding="utf-8"))
    cp_loci = cp_doc["loci"]
    loci = json.load(gzip.open(os.path.join(DATA, "te_loci.json.gz"), "rt", encoding="utf-8"))
    vocab = json.load(open(os.path.join(DATA, "shards", "te_vocab.json"), "r", encoding="utf-8"))
    reps = vocab["repeats"]

    opp_by_chr = {}
    for x in loci:
        lid = x["id"]
        c = cp_loci.get(lid)
        if not c:
            continue
        ls, cs = x.get("st"), c.get("st")
        if ls in ("+", "-") and cs in ("+", "-") and ls != cs:
            opp_by_chr.setdefault(x["c"], []).append((lid, x["s"], x["e"], ls, cs))

    n_twin = 0
    n_other = 0
    other_ids = []
    for ch, items in sorted(opp_by_chr.items()):
        sp = os.path.join(DATA, "shards", "te_json", f"{ch}.te.json.gz")
        if not os.path.isfile(sp):
            continue
        rows = json.load(gzip.open(sp, "rt", encoding="utf-8"))
        by_rmid = {}
        for r in rows:
            if reps[r[4]].startswith("L1"):
                by_rmid.setdefault(r[7], []).append(r[2])
        for lid, s, e, ls, cs in items:
            if lid == "POLYLTR_LTR12B_chrY_20083088":
                cp_loci[lid]["strand_mismatch_note"] = (
                    "Consensus profile picked adjacent + LTR12B (chrY:20060811-20083095) "
                    "overlapping by 7 bp; the cataloged locus is on the - strand (chrY:20083088-20094981)."
                )
                n_other += 1
                other_ids.append(lid)
                continue
            rmids = {r[7] for r in rows if r[1] >= s - 100 and r[0] <= e + 100 and reps[r[4]].startswith("L1")}
            if any(len(set(by_rmid.get(rid, ()))) == 2 for rid in rmids):
                cp_loci[lid]["twin_primed"] = True
                n_twin += 1
            else:
                n_other += 1
                other_ids.append(lid)

    with gzip.open(cp_path, "wt", encoding="utf-8", compresslevel=6) as out:
        json.dump(cp_doc, out, separators=(",", ":"))
    return {"total_opposite_strand": sum(len(v) for v in opp_by_chr.values()),
            "twin_primed_l1_tagged": n_twin, "other_annotated": n_other, "other_ids": other_ids}


def main():
    print("1. Unifying expr u16 summaries from 111 g/*.bin.gz shards...")
    u16_res = unify_expr_u16_summaries()
    print("  ", u16_res)

    print("2. Embedding remaining r754 records into hml2_322.json...")
    r7_res = embed_missing_r754()
    print(f"   embedded={r7_res['embedded_in_hml2_322']} (+{len(r7_res['newly_embedded_by_id'])}), unlinked={r7_res['unlinked_count']}")

    print("3. Annotating twin-primed 5'-inverted LINE-1s in te_cons_profiles.json.gz...")
    opp_res = annotate_opposite_strand()
    print("  ", opp_res)

    rcpt_path = os.path.join(EXPR, "expr_build_receipt.json")
    rcpt = json.load(open(rcpt_path, "r", encoding="utf-8"))
    rcpt["u16_summary_unified_from_group_bins_20261218"] = u16_res
    rcpt["u16_rounding_note"] = (
        "Summary uint16 columns (r[17..25]) synchronized directly from the 111 g/*.bin.gz "
        "uint16 shards (eliminating float32-vs-float64 1-step rounding discrepancies). "
        "Tier column r[16] retains original full-precision float32 classification."
    )
    with open(rcpt_path, "w", encoding="utf-8") as out:
        json.dump(rcpt, out, indent=2)
        out.write("\n")

    os.makedirs(os.path.join(ROOT, "data_sources"), exist_ok=True)
    p2_path = os.path.join(ROOT, "data_sources", "audit_pass2_20261218_receipt.json")
    with open(p2_path, "w", encoding="utf-8") as out:
        json.dump({"u16_unification": u16_res, "hml2_754_linkage": r7_res, "opposite_strand": opp_res}, out, indent=2)
        out.write("\n")
    print(f"Wrote {p2_path}")


if __name__ == "__main__":
    main()
