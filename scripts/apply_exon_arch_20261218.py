#!/usr/bin/env python3
"""
Apply PanDarkDB 2026-12-18 exonization accuracy & TE/transcript architecture updates:
1. Reclassify Dfam 4.0 / RM 4.2.4 dual-length LTR/internal loci (40 LTR/ERVL-MaLR
   subfamilies + LTR81AB) whose joined internal segments reuse the LTR subfamily name:
   update `structure` in-place in docs/data/shards/herv/*.herv.json.gz and
   docs/data/expr/features_ltr_*.json.gz (preserves all locus_ids, f_ids, coords, TPM).
2. Update `coding_role` (col 8) in docs/data/expr/exonized_tx_links_*.json.gz from
   strict direct (TE BED12 ∩ exon) vs THAT row's own GENCODE v50 transcript CDS/UTR5/UTR3
   (eliminates sibling-isoform CDS leakage onto retained_intron/lncRNA rows and UTR-only
   TEs sharing an exon with CDS). Also verify/sync `flags & 2` in features_*.json.gz.
3. Install per-chromosome GENCODE v50 transcript models (docs/data/expr/tx_models/)
   and RepeatMasker 4.2.4 consensus-segment + embedded exon-link shards
   (docs/data/expr/rm_arch/), ensuring both vocab.json files are plain UTF-8 JSON.
4. Record exact before/after counts in docs/data/expr/expr_build_receipt.json.
"""
import argparse
import glob
import gzip
import json
import os
import shutil
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
EXPR = os.path.join(DOCS, "data", "expr")
HERV_DIR = os.path.join(DOCS, "data", "shards", "herv")


def load_json_any(path):
    with open(path, "rb") as fh:
        raw = fh.read()
    if len(raw) >= 2 and raw[0] == 0x1F and raw[1] == 0x8B:
        raw = gzip.decompress(raw)
    return json.loads(raw.decode("utf-8"))


def write_gz_json(path, obj):
    raw = json.dumps(obj, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    with open(path, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=9, mtime=0) as gz:
            gz.write(raw)
    return os.path.getsize(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--staging", required=True, help="Local directory holding pulled Pax track4_exon_arch_20261218 files")
    args = ap.parse_args()
    stg = os.path.abspath(args.staging)

    vocab = load_json_any(os.path.join(EXPR, "vocab.json"))
    struct_idx = {s: i for i, s in enumerate(vocab["structure"])}
    cr_names = vocab["coding_role"]

    # 1. Reclassify LTR structure in shards/herv and features_ltr
    rc = load_json_any(os.path.join(stg, "reclass_ltr_struct.json.gz"))
    rc_patch = rc["patch"]
    herv_changed = Counter()
    for fp in sorted(glob.glob(os.path.join(HERV_DIR, "*.herv.json.gz"))):
        if os.path.basename(fp) == "alt_fix_unplaced.herv.json.gz":
            continue
        rows = load_json_any(fp)
        dirty = False
        for r in rows:
            nst = rc_patch.get(r[0])
            if nst and r[7] != nst:
                herv_changed[(r[7], nst)] += 1
                r[7] = nst
                dirty = True
        if dirty:
            write_gz_json(fp, rows)
    print(f"[1a] shards/herv reclassified: {sum(herv_changed.values()):,} {dict(herv_changed)}")

    # 2. Patch exonized_tx_links coding_role & collect te_id lookup
    ep = load_json_any(os.path.join(stg, "exonized_coding_role_patch.json.gz"))
    cr_patch = ep["patch"]
    true_cds_te_ids = set(ep["true_cds_te_ids"])

    # Also update features_ltr structure AND sync flags & 2 across all feature shards
    feat_struct_changed = Counter()
    feat_cds_added = 0
    feat_cds_removed = 0
    feat_cds_total_by_cls = Counter()
    cls_names = vocab["top_class"]
    for fp in sorted(glob.glob(os.path.join(EXPR, "features_*.json.gz"))):
        bn = os.path.basename(fp)
        if bn == "features_genes.json.gz":
            continue
        is_ltr = bn.startswith("features_ltr_")
        rows = load_json_any(fp)
        dirty = False
        for r in rows:
            tid = r[2]
            if is_ltr:
                nst = rc_patch.get(tid)
                if nst and nst in struct_idx:
                    ni = struct_idx[nst]
                    if r[12] != ni:
                        feat_struct_changed[(vocab["structure"][r[12]], nst)] += 1
                        r[12] = ni
                        dirty = True
            should_cds = tid in true_cds_te_ids
            has_cds = bool(r[15] & 2)
            if should_cds and not has_cds:
                r[15] |= 2
                feat_cds_added += 1
                dirty = True
            elif not should_cds and has_cds:
                r[15] &= ~2
                feat_cds_removed += 1
                dirty = True
            if should_cds:
                feat_cds_total_by_cls[cls_names[r[8]]] += 1
        if dirty:
            write_gz_json(fp, rows)
    print(f"[1b] features_ltr struct reclassified: {sum(feat_struct_changed.values()):,} {dict(feat_struct_changed)}")
    print(f"[2a] features flags&2 synced: +{feat_cds_added}, -{feat_cds_removed}; totals={dict(feat_cds_total_by_cls)}")

    # Map te_f_id -> te_id from exonized_te_meta.json.gz
    em = load_json_any(os.path.join(EXPR, "exonized_te_meta.json.gz"))
    fid_to_teid = {r[0]: r[1] for r in em["rows"]}

    ex_changed = Counter()
    ex_final = Counter()
    for fp in sorted(glob.glob(os.path.join(EXPR, "exonized_tx_links_*.json.gz"))):
        rows = load_json_any(fp)
        dirty = False
        for r in rows:
            teid = fid_to_teid.get(r[0], "")
            key = f"{teid}|{r[3]}|{r[5]}|{r[6]}"
            ncr_i = cr_patch.get(key)
            if ncr_i is not None and r[8] != ncr_i:
                ex_changed[(cr_names[r[8]], cr_names[ncr_i])] += 1
                r[8] = ncr_i
                dirty = True
            ex_final[cr_names[r[8]]] += 1
        if dirty:
            write_gz_json(fp, rows)
    print(f"[2b] exonized_tx_links coding_role updated: {sum(ex_changed.values()):,}")
    print(f"     final coding_role counts: {dict(ex_final)}")

    # 3. Install tx_models and rm_arch directories (plain JSON vocab.json)
    for sub in ("tx_models", "rm_arch"):
        src_dir = os.path.join(stg, sub)
        dst_dir = os.path.join(EXPR, sub)
        if os.path.isdir(dst_dir):
            shutil.rmtree(dst_dir)
        os.makedirs(dst_dir, exist_ok=True)
        tot_b = 0
        n_f = 0
        for fn in sorted(os.listdir(src_dir)):
            sp = os.path.join(src_dir, fn)
            dp = os.path.join(dst_dir, fn)
            if fn == "vocab.json":
                vobj = load_json_any(sp)
                with open(dp, "w", encoding="utf-8") as fh:
                    json.dump(vobj, fh, separators=(",", ":"), ensure_ascii=True)
            else:
                shutil.copy2(sp, dp)
            tot_b += os.path.getsize(dp)
            n_f += 1
        print(f"[3] installed docs/data/expr/{sub}/: {n_f} files, {tot_b / 1e6:.2f} MB")

    # 4. Update expr_build_receipt.json
    rec_path = os.path.join(EXPR, "expr_build_receipt.json")
    rec = load_json_any(rec_path)
    rec["exon_arch_and_coding_role_fix_20261218"] = {
        "dual_length_ltr_names_count": len(rc["dual_names"]),
        "dual_length_ltr_rule": "Dfam 4.0 / RM 4.2.4 ProcessRepeats reuses LTR subfamily names for joined internal segments (clen >= 1200 bp vs LTR clen <= 750 bp) across LTR/ERVL-MaLR and LTR81AB (LTR/Gypsy); MER52A/C/D and LTR12C/E retained as true long LTRs.",
        "ltr_struct_reclassified_herv_shards": {f"{a}->{b}": n for (a, b), n in sorted(herv_changed.items())},
        "ltr_struct_reclassified_features_ltr": {f"{a}->{b}": n for (a, b), n in sorted(feat_struct_changed.items())},
        "coding_role_rule": "Direct (TE BED12 block ∩ exon) vs ONLY that row's own GENCODE v50 transcript CDS/UTR5/UTR3 intervals (replaces genome-wide merged CDS mask).",
        "coding_role_transitions": {f"{a}->{b}": n for (a, b), n in sorted(ex_changed.items())},
        "coding_role_final_counts": dict(sorted(ex_final.items())),
        "features_cds_flag_added": feat_cds_added,
        "features_cds_flag_removed": feat_cds_removed,
        "features_cds_true_totals_by_class": dict(sorted(feat_cds_total_by_cls.items())),
        "tx_models_dir": "docs/data/expr/tx_models/",
        "rm_arch_dir": "docs/data/expr/rm_arch/",
    }
    with open(rec_path, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, indent=2)
        fh.write("\n")
    print("[4] Updated expr_build_receipt.json")


if __name__ == "__main__":
    main()
