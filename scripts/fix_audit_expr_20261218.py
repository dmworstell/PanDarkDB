#!/usr/bin/env python3
"""
Apply PanDarkDB expression audit fixes (2026-12-18) without rerunning Pax HPC:
1. Embed authoritative full-precision tier / tier_i from features_ltr_*.json.gz
   into hml2_1259_full_111grp.json.gz so HML-2 and LTR views (and exports)
   share one identical tier per locus (eliminates 199/1,259 mismatches).
2. Scope exonized_tx_links_*.json.gz is_tss (col 11) and tss_tx_ids (col 14)
   strictly to each row's own tx_ids (col 13), moving any extra gene-level TSS
   transcripts (e.g., the 14,760 disjoint-TSS rows) into col 15
   (`other_gene_tss_tx_ids`) so zero information is lost while TSS badges and
   filters match the row's transcripts.
3. Build docs/data/expr/exonized_te_meta.json.gz resolving all 232,327 distinct
   te_f_id values in exonized_tx_links_*.json.gz to locus_id, class, clade,
   subfamily, chrom, start, end, strand, and tier_i for instant UI display,
   TE search, clickable expression drawers, and TSV exports.
4. Update groups_111.json and expr_build_receipt.json.
"""
import glob
import gzip
import json
import os
import re

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXPR = os.path.join(ROOT, "docs", "data", "expr")


def write_gz_json(path, obj):
    raw = json.dumps(obj, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    with open(path, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=9, mtime=0) as gz:
            gz.write(raw)
    return os.path.getsize(path)


def main():
    vocab = json.load(open(os.path.join(EXPR, "vocab.json"), "r", encoding="utf-8"))
    tiers = vocab["tier"]

    # 1. Load HML-2 full matrix and match against features_ltr_*.json.gz
    hml2_path = os.path.join(EXPR, "hml2_1259_full_111grp.json.gz")
    hml2_doc = json.load(gzip.open(hml2_path, "rt", encoding="utf-8"))
    hml2_fids = {loc["f_id"]: loc for loc in hml2_doc["loci"]}
    assert len(hml2_fids) == len(hml2_doc["loci"]), "Duplicate f_id in hml2_1259_full_111grp"

    # Also collect all distinct te_f_id in exonized_tx_links_*.json.gz
    exon_files = sorted(glob.glob(os.path.join(EXPR, "exonized_tx_links_*.json.gz")))
    exon_shards = []
    need_fids = set()
    for fp in exon_files:
        arr = json.load(gzip.open(fp, "rt", encoding="utf-8"))
        exon_shards.append((fp, arr))
        for r in arr:
            need_fids.add(r[0])

    # Scan feature shards once for both HML-2 authoritative tiers and exonized TE meta
    ltr_tiers = {}
    te_meta = {}
    for fp in sorted(glob.glob(os.path.join(EXPR, "features_*.json.gz"))):
        is_ltr = os.path.basename(fp).startswith("features_ltr_")
        arr = json.load(gzip.open(fp, "rt", encoding="utf-8"))
        for r in arr:
            fid = r[0]
            if is_ltr and fid in hml2_fids:
                assert r[2] == hml2_fids[fid]["id"], f"ID mismatch for f_id={fid}: {r[2]} vs {hml2_fids[fid]['id']}"
                ltr_tiers[fid] = (r[16], tiers[r[16]], r[17], r[18], r[19], r[20], r[21], r[22], r[23], r[24], r[25])
            if fid in need_fids:
                # [f_id, id, cls_i, clade_i, sub_i, chrom_i, start, end, strand_b, tier_i]
                te_meta[fid] = [fid, r[2], r[8], r[10], r[11], r[3], r[4], r[5], r[6], r[16]]

    assert len(ltr_tiers) == len(hml2_fids), f"Matched {len(ltr_tiers)}/{len(hml2_fids)} HML-2 in LTR shards"
    assert len(te_meta) == len(need_fids), f"Matched {len(te_meta)}/{len(need_fids)} exonized TE f_ids in feature shards"

    for loc in hml2_doc["loci"]:
        ti, tname, top_g, *_ = ltr_tiers[loc["f_id"]]
        loc["tier_i"] = ti
        loc["tier"] = tname
        loc["top_tum_grp"] = top_g
    hml2_doc["tier_source"] = "authoritative_full_precision_pax_shard_builder"
    hml2_sz = write_gz_json(hml2_path, hml2_doc)
    print(f"Updated hml2_1259_full_111grp.json.gz ({hml2_sz:,} B): embedded authoritative tier on {len(hml2_doc['loci'])} loci")

    # 2. Scope exonized TSS annotations strictly to each row's own tx_ids
    n_tot = 0
    n_row_tss = 0
    n_demoted_disjoint = 0
    n_trimmed_partial = 0
    n_with_other = 0
    exon_receipt_shards = []
    for fp, arr in exon_shards:
        for r in arr:
            n_tot += 1
            txs = [x for x in (r[13] or "").split(",") if x]
            tx_set = set(txs)
            # Idempotent: combine current r[14] and any existing r[15]
            all_tss = []
            seen_t = set()
            for part in (r[14] or "", r[15] if len(r) > 15 and r[15] else ""):
                for x in part.split(","):
                    if x and x not in seen_t:
                        seen_t.add(x)
                        all_tss.append(x)
            row_tss = [x for x in all_tss if x in tx_set]
            other_tss = [x for x in all_tss if x not in tx_set]
            was_tss = bool(r[11])
            if was_tss and not row_tss and all_tss:
                n_demoted_disjoint += 1
            elif was_tss and row_tss and other_tss:
                n_trimmed_partial += 1
            r[11] = 1 if row_tss else 0
            r[14] = ",".join(row_tss)
            other_s = ",".join(other_tss)
            if other_s:
                n_with_other += 1
            if len(r) > 15:
                r[15] = other_s
            else:
                r.append(other_s)
            if r[11]:
                n_row_tss += 1
            # Verify invariant
            assert (r[11] == 1) == bool(row_tss)
            assert set(row_tss).issubset(tx_set)
            assert not (set(row_tss) & set(other_tss))
        sz = write_gz_json(fp, arr)
        exon_receipt_shards.append({"file": os.path.basename(fp), "rows": len(arr), "bytes": sz})
    print(
        f"Scoped exonized_tx_links ({n_tot:,} rows): row-level is_tss=1 -> {n_row_tss:,}, "
        f"demoted disjoint -> {n_demoted_disjoint:,}, trimmed partial -> {n_trimmed_partial:,}, "
        f"rows with other_gene_tss_tx_ids -> {n_with_other:,}"
    )

    # 3. Write compact exonized_te_meta.json.gz (sorted by f_id)
    meta_rows = [te_meta[fid] for fid in sorted(te_meta)]
    meta_obj = {
        "cols": ["f_id", "id", "cls_i", "clade_i", "sub_i", "chrom_i", "start", "end", "strand_b", "tier_i"],
        "n_rows": len(meta_rows),
        "rows": meta_rows,
    }
    meta_path = os.path.join(EXPR, "exonized_te_meta.json.gz")
    meta_sz = write_gz_json(meta_path, meta_obj)
    print(f"Wrote exonized_te_meta.json.gz ({meta_sz:,} B, {meta_sz/1e6:.2f} MB) for {len(meta_rows):,} distinct TE f_ids")

    # 4. Update groups_111.json & expr_build_receipt.json
    g_path = os.path.join(EXPR, "groups_111.json")
    g_doc = json.load(open(g_path, "r", encoding="utf-8"))
    if "other_gene_tss_tx_ids" not in g_doc["exon_link_cols"]:
        g_doc["exon_link_cols"].append("other_gene_tss_tx_ids")
    g_doc["exon_tss_scope"] = "row_tx_ids_intersection (is_tss=1 iff tss_tx_ids intersect tx_ids is non-empty; extra gene-level TSS transcripts stored in other_gene_tss_tx_ids)"
    g_doc["exon_te_meta_file"] = "exonized_te_meta.json.gz"
    g_doc["hml2_tier_source"] = "authoritative_full_precision_pax_shard_builder"
    with open(g_path, "w", encoding="utf-8") as fh:
        json.dump(g_doc, fh, indent=2, ensure_ascii=True)
        fh.write("\n")

    r_path = os.path.join(EXPR, "expr_build_receipt.json")
    r_doc = json.load(open(r_path, "r", encoding="utf-8"))
    r_doc["exon_link_shards"] = exon_receipt_shards
    r_doc["exon_te_meta"] = {"file": "exonized_te_meta.json.gz", "rows": len(meta_rows), "bytes": meta_sz}
    r_doc["exon_tss_audit_20261218"] = {
        "row_level_tss_rows": n_row_tss,
        "demoted_disjoint_gene_level_tss": n_demoted_disjoint,
        "trimmed_partial_gene_level_tss": n_trimmed_partial,
        "rows_with_other_gene_tss_tx_ids": n_with_other,
    }
    r_doc["hml2_tier_unified_from_ltr_shards"] = True
    with open(r_path, "w", encoding="utf-8") as fh:
        json.dump(r_doc, fh, indent=2, ensure_ascii=True)
        fh.write("\n")
    print("Updated groups_111.json and expr_build_receipt.json")


if __name__ == "__main__":
    main()
