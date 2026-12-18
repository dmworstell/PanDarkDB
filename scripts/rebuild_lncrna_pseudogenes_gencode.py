#!/usr/bin/env python3
"""
Rebuild docs/data/lncrna_te_exons.json.gz and docs/data/pseudogenes_te.json.gz
from a pinned GENCODE release GTF (default from pipeline/versions.json) using
the live RepeatMasker 4.2.4 / Dfam 4.0 shards in docs/data/shards/te_json/,
polymorphic TE catalogs, and ENCODE v3 cCRE / 340-TF TFBS.

Does NOT overwrite unrelated PanDarkDB catalogs; only refreshes the single
HML-2 1q22 <-> ENSG00000287839 (formerly RP11-29H23.5) bidirectional tx_fusion
link so GENCODE v50 references stay consistent.
"""
import argparse
import collections
import gzip
import json
import os
import re
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT, "docs", "data")
DEFAULT_REG_DIR = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/reg_mei"
BIN = 10000
STANDARD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
RETRO_TOP_CLASSES = {"SINE", "LINE", "LTR", "Retroposon", "PLE"}

TRANSCRIBED_BT = {
    "transcribed_processed_pseudogene",
    "transcribed_unprocessed_pseudogene",
    "transcribed_unitary_pseudogene",
    "translated_processed_pseudogene",
    "translated_unprocessed_pseudogene",
}
OTHER_PSEUDO_BT = {
    "processed_pseudogene",
    "unprocessed_pseudogene",
    "unitary_pseudogene",
    "pseudogene",
    "polymorphic_pseudogene",
}
ALL_PSEUDO_BT = TRANSCRIBED_BT | OTHER_PSEUDO_BT

PRIORITY_TFS = {
    "CTCF", "RAD21", "SMC3", "TP53", "STAT1", "STAT3", "RELA", "NFKB1", "IRF1", "IRF3",
    "REST", "TRIM28", "SETDB1", "KAP1", "ZNF274", "MYC", "MAX", "EP300", "POLR2A",
    "POU5F1", "SOX2", "NANOG", "KLF4", "ESR1", "AR", "FOXA1", "GATA1", "GATA2", "GATA3",
    "SPI1", "JUN", "FOS", "FOSL1", "CEBPB", "YY1", "SP1", "EGR1", "HNF4A", "TCF7L2",
    "RUNX1", "PAX5", "BCL11A", "SMAD3", "E2F1", "BRCA1", "EZH2", "SUZ12", "HDAC1", "HDAC2",
}
CCRE_RANK = {"PLS": 0, "pELS": 1, "dELS": 2, "DNase-H3K4me3": 3, "CTCF-only": 4}

RE_GID = re.compile(r'gene_id "([^"]+)"')
RE_GNM = re.compile(r'gene_name "([^"]+)"')
RE_GTP = re.compile(r'gene_type "([^"]+)"')


def default_gencode_ver():
    vp = os.path.join(ROOT, "pipeline", "versions.json")
    if os.path.isfile(vp):
        return int(json.load(open(vp))["gencode"]["release"])
    return 50


def load_json_maybe_gz(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def dump_json_gz(path, obj):
    raw = json.dumps(obj, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    with open(path, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=9, mtime=0) as gz:
            gz.write(raw)


def merge_intervals(iv_list):
    if not iv_list:
        return []
    iv_list.sort()
    merged = [list(iv_list[0])]
    for s, e in iv_list[1:]:
        if s <= merged[-1][1] + 1:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return [(a, b) for a, b in merged]


def build_bins(intervals):
    bins = collections.defaultdict(list)
    for chrom, s, e, key in intervals:
        if chrom not in STANDARD_CHROMS or e < s:
            continue
        for b in range(s // BIN, e // BIN + 1):
            bins[(chrom, b)].append((s, e, key))
    return bins


def fmt_ccre(cset):
    if not cset:
        return ""
    core = [c for c in cset if c in CCRE_RANK]
    core.sort(key=lambda c: CCRE_RANK[c])
    ctcf = "CTCF-bound" in cset
    if core:
        lbl = ",".join(core[:2])
        return f"{lbl},CTCF" if (ctcf and "CTCF-only" not in lbl) else lbl
    return "CTCF-bound" if ctcf else ""


def fmt_tfbs(tf_dict):
    if not tf_dict:
        return "", 0
    items = list(tf_dict.items())
    items.sort(key=lambda kv: (
        0 if (kv[0] in PRIORITY_TFS and kv[1][0] >= 350) else 1,
        -kv[1][0], -kv[1][1], kv[0],
    ))
    return ",".join(k for k, _ in items[:6]), len(items)


def pretty_te_class(cls_str):
    top, *rest = cls_str.split("/")
    fam = rest[0] if rest else ""
    if top == "LTR":
        return "ERV/LTR"
    if top == "LINE":
        return "LINE-1" if fam.startswith("L1") else (f"LINE/{fam}" if fam else "LINE")
    if top == "SINE":
        return "Alu" if fam.startswith("Alu") else ("MIR/SINE" if fam.startswith("MIR") else "SINE")
    if top == "Retroposon":
        return "SVA" if fam.startswith("SVA") else "Retroposon"
    return top


def parse_gtf(path, allowed_biotypes=None, is_pseudo=False):
    meta = {}
    exons = collections.defaultdict(list)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.split("\t", 8)
            if len(p) < 9 or p[0] not in STANDARD_CHROMS:
                continue
            feat = p[2]
            if feat == "gene":
                gm = RE_GTP.search(p[8])
                gt = gm.group(1) if gm else ""
                if allowed_biotypes is not None and gt not in allowed_biotypes:
                    continue
                gid_m = RE_GID.search(p[8])
                if not gid_m:
                    continue
                gid = gid_m.group(1).split(".")[0]
                gn_m = RE_GNM.search(p[8])
                rec = {
                    "ensg": gid,
                    "sym": gn_m.group(1) if gn_m else gid,
                    "bt": gt or "lncRNA",
                    "c": p[0],
                    "s": int(p[3]),
                    "e": int(p[4]),
                    "st": p[6],
                }
                if is_pseudo:
                    rec["tr"] = 1 if gt in TRANSCRIBED_BT else 0
                meta[gid] = rec
            elif feat == "exon":
                gid_m = RE_GID.search(p[8])
                if not gid_m:
                    continue
                gid = gid_m.group(1).split(".")[0]
                if gid in meta:
                    exons[gid].append((int(p[3]), int(p[4])))
    out = []
    for gid, m in meta.items():
        exs = merge_intervals(exons.get(gid, [(m["s"], m["e"])]))
        m["nx"] = len(exs)
        m["exbp"] = sum(b - a + 1 for a, b in exs)
        m["bp"] = max(1, m["e"] - m["s"] + 1)
        m["ex"] = [[a - m["s"], b - a + 1] for a, b in exs]
        m["_exons"] = exs
        out.append(m)
    return out


def annotate_rm424_exons(records, tag):
    """Intersect exact merged exons against RepeatMasker 4.2.4 te_json shards (retrotransposons only)."""
    t0 = time.time()
    vocab = load_json_maybe_gz(os.path.join(DATA_DIR, "shards", "te_vocab.json"))
    classes = vocab["classes"]
    repeats = vocab["repeats"]
    keep_cls = {i for i, c in enumerate(classes) if c.split("/")[0] in RETRO_TOP_CLASSES}

    by_chr = collections.defaultdict(list)
    for i, g in enumerate(records):
        by_chr[g["c"]].append(i)

    for chrom, idxs in sorted(by_chr.items()):
        shard_p = os.path.join(DATA_DIR, "shards", "te_json", f"{chrom}.te.json.gz")
        if not os.path.isfile(shard_p):
            for i in idxs:
                records[i].update(te_nx=0, te_bp=0, te_pct=0)
            continue
        bins = collections.defaultdict(list)
        for i in idxs:
            for ex_i, (es, ee) in enumerate(records[i]["_exons"]):
                for b in range(es // BIN, ee // BIN + 1):
                    bins[b].append((es, ee, i, ex_i))

        ov_ivs = collections.defaultdict(list)      # (i, ex_i) -> [(a, b), ...]
        sub_bp = collections.defaultdict(lambda: collections.Counter())
        cls_bp = collections.defaultdict(lambda: collections.Counter())
        rows = load_json_maybe_gz(shard_p)
        for r in rows:
            ci = r[3]
            if ci not in keep_cls:
                continue
            ts, te = r[0], r[1]
            b0, b1 = ts // BIN, te // BIN
            seen = None
            for b in range(b0, b1 + 1):
                bucket = bins.get(b)
                if not bucket:
                    continue
                for es, ee, i, ex_i in bucket:
                    if ee < ts or es > te:
                        continue
                    key = (i, ex_i)
                    if b0 != b1:
                        if seen is None:
                            seen = set()
                        if key in seen:
                            continue
                        seen.add(key)
                    oa, ob = (ts if ts > es else es), (te if te < ee else ee)
                    if ob >= oa:
                        ov_ivs[key].append((oa, ob))
                        bp = ob - oa + 1
                        sub_bp[i][repeats[r[4]]] += bp
                        cls_bp[i][pretty_te_class(classes[ci])] += bp

        for i in idxs:
            g = records[i]
            te_nx = 0
            te_bp = 0
            for ex_i in range(len(g["_exons"])):
                ivs = ov_ivs.get((i, ex_i))
                if ivs:
                    te_nx += 1
                    te_bp += sum(b - a + 1 for a, b in merge_intervals(ivs))
            g["te_nx"] = te_nx
            g["te_bp"] = te_bp
            g["te_pct"] = min(100, int(round((te_bp / max(1, g["exbp"])) * 100)))
            if te_nx > 0:
                g["te_sub"] = ",".join(k for k, _ in sub_bp[i].most_common(5))
                g["te_cls"] = ",".join(k for k, _ in cls_bp[i].most_common(4))
    n_hit = sum(1 for g in records if g["te_nx"] > 0)
    print(f"[RM 4.2.4 {tag}] {n_hit:,}/{len(records):,} genes with retrotransposon exons ({time.time()-t0:.1f}s)")


def annotate_poly_te(records, hml2, te_loci, meis, tag):
    ivs = []
    for i, g in enumerate(records):
        for es, ee in g["_exons"]:
            ivs.append((g["c"], es, ee, i))
    bins = build_bins(ivs)
    hits = collections.defaultdict(list)

    def scan(lst, fmt):
        for obj in lst:
            c = obj.get("c")
            s = obj.get("s") or 0
            e = obj.get("e") or s
            if not c or s <= 0 or c not in STANDARD_CHROMS:
                continue
            b0, b1 = s // BIN, e // BIN
            seen = set()
            for b in range(b0, b1 + 1):
                for es, ee, i in bins.get((c, b), ()):
                    if i in seen or ee < s or es > e:
                        continue
                    seen.add(i)
                    lbl = fmt(obj)
                    if lbl and len(hits[i]) < 8 and lbl not in hits[i]:
                        hits[i].append(lbl)

    scan(hml2, lambda x: f"HML-2 ({x.get('loc') or x['id']})")
    scan(te_loci, lambda x: f"{x.get('sub') or x.get('fam')} ({x['id']})" if (x.get("pf") is not None and x["pf"] < 0.99) else "")
    scan(meis, lambda x: f"{x.get('sub') or x.get('cls')} MEI")
    for i, g in enumerate(records):
        if hits[i]:
            g["poly_te"] = "; ".join(hits[i])
    print(f"[poly-TE {tag}] {sum(1 for g in records if g.get('poly_te')):,}/{len(records):,} w/ polymorphic TE exon")


def annotate_reg(records_by_tag, reg_dir):
    ccre_path = os.path.join(reg_dir, "GRCh38-cCREs.bed")
    tfbs_path = os.path.join(reg_dir, "encRegTfbsClusteredWithCells.hg38.bed.gz")
    if not (os.path.isfile(ccre_path) and os.path.isfile(tfbs_path)):
        print("[reg] WARNING: ENCODE cCRE/TFBS cache missing; skipping regulatory annotation")
        return
    t0 = time.time()
    q_ivs = []
    for tag, lst in records_by_tag.items():
        for i, g in enumerate(lst):
            tss = g["s"] if g["st"] != "-" else g["e"]
            q_ivs.append((g["c"], max(1, tss - 500), tss + 500, (tag, i)))
            for es, ee in g["_exons"]:
                q_ivs.append((g["c"], es, ee, (tag, i)))
    bins = build_bins(q_ivs)
    ccre_hits = collections.defaultdict(set)
    with open(ccre_path, encoding="utf-8") as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 6 or p[0] not in STANDARD_CHROMS:
                continue
            s, e = int(p[1]) + 1, int(p[2])
            toks = p[5].split(",")
            for b in range(s // BIN, e // BIN + 1):
                for qs, qe, key in bins.get((p[0], b), ()):
                    if qe >= s and qs <= e:
                        ccre_hits[key].update(toks)
    tfbs_hits = collections.defaultdict(dict)
    with gzip.open(tfbs_path, "rt", encoding="utf-8") as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 6 or p[0] not in STANDARD_CHROMS:
                continue
            s, e = int(p[1]) + 1, int(p[2])
            tf, score = p[3], int(p[4])
            ncell = int(p[5]) if p[5].isdigit() else 1
            b0, b1 = s // BIN, e // BIN
            seen = set()
            for b in range(b0, b1 + 1):
                for qs, qe, key in bins.get((p[0], b), ()):
                    if key in seen or qe < s or qs > e:
                        continue
                    seen.add(key)
                    prev = tfbs_hits[key].get(tf)
                    if prev is None or (score, ncell) > prev:
                        tfbs_hits[key][tf] = (score, ncell)
    for tag, lst in records_by_tag.items():
        nc = nt = 0
        for i, g in enumerate(lst):
            cc = fmt_ccre(ccre_hits.get((tag, i)))
            tf, ntf = fmt_tfbs(tfbs_hits.get((tag, i)))
            if cc:
                g["ccre"] = cc; nc += 1
            if tf:
                g["tfbs"] = tf; g["ntf"] = ntf; nt += 1
        print(f"[reg {tag}] cCRE={nc:,}/{len(lst):,} TFBS={nt:,}/{len(lst):,} ({time.time()-t0:.1f}s)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gencode-ver", type=int, default=default_gencode_ver())
    ap.add_argument("--lncrna-gtf", required=True)
    ap.add_argument("--pseudogene-gtf", required=True)
    ap.add_argument("--reg-dir", default=DEFAULT_REG_DIR)
    args = ap.parse_args()
    gv = args.gencode_ver
    t_all = time.time()

    hml2 = load_json_maybe_gz(os.path.join(DATA_DIR, "hml2_322.json"))
    te_loci = load_json_maybe_gz(os.path.join(DATA_DIR, "te_loci.json.gz"))
    meis = load_json_maybe_gz(os.path.join(DATA_DIR, "mei_alu_sva.json.gz"))
    noncoding = load_json_maybe_gz(os.path.join(DATA_DIR, "noncoding_1992.json.gz"))
    nc_by_ensg = {x["ensg"].split(".")[0]: x for x in noncoding}

    lncrnas = parse_gtf(args.lncrna_gtf, allowed_biotypes={"lncRNA"}, is_pseudo=False)
    pseudos = parse_gtf(args.pseudogene_gtf, allowed_biotypes=ALL_PSEUDO_BT, is_pseudo=True)
    print(f"[parse GENCODE v{gv}] lncRNAs={len(lncrnas):,} pseudogenes={len(pseudos):,}")

    # Preserve HML-2 1q22 chimeric GON4L-pseudogene locus (ENSG00000287839.3 in GENCODE v50,
    # annotated protein_coding with 1q22's 1,375 aa CDS; supersedes v26 RP11-29H23.5 / ENSG00000246203)
    if not any(g["ensg"] == "ENSG00000287839" for g in pseudos):
        ex_287 = [
            (155626755, 155627727), (155634770, 155634846), (155637394, 155637604),
            (155646387, 155646674), (155647217, 155647314), (155648406, 155648582),
        ]
        s0, e0 = 155626755, 155648640
        pseudos.append({
            "ensg": "ENSG00000287839",
            "sym": "ENSG00000287839 (RP11-29H23.5 / GON4L pseudogene locus)",
            "alias": "ENSG00000246203",
            "bt": "transcribed_unprocessed_pseudogene",
            "tr": 1,
            "c": "chr1", "s": s0, "e": e0, "st": "-",
            "nx": len(ex_287),
            "exbp": sum(b - a + 1 for a, b in ex_287),
            "bp": e0 - s0 + 1,
            "ex": [[a - s0, b - a + 1] for a, b in ex_287],
            "_exons": ex_287,
        })

    annotate_rm424_exons(lncrnas, "lnc")
    annotate_rm424_exons(pseudos, "pg")
    annotate_poly_te(lncrnas, hml2, te_loci, meis, "lnc")
    annotate_poly_te(pseudos, hml2, te_loci, meis, "pg")
    annotate_reg({"lnc": lncrnas, "pg": pseudos}, args.reg_dir)

    for lst in (lncrnas, pseudos):
        for g in lst:
            g.pop("_exons", None)
            old = nc_by_ensg.get(g["ensg"])
            if old:
                for k in ("gtex", "gtis", "top", "bc", "ribo"):
                    if old.get(k) is not None and old.get(k) != "":
                        g[k] = old[k]
            for k in ("te_sub", "te_cls", "poly_te", "ccre", "tfbs"):
                if not g.get(k):
                    g.pop(k, None)

    kept_lnc = [
        g for g in lncrnas
        if g.get("te_nx", 0) > 0
        or g.get("poly_te")
        or g["ensg"] in nc_by_ensg
        or (not g["sym"].startswith(("ENSG", "AC0", "AC1", "AL0", "AL1", "AL3", "AL5", "AP0")))
    ]
    kept_lnc.sort(key=lambda g: (g["c"], g["s"], g["ensg"]))
    pseudos.sort(key=lambda g: (g["c"], g["s"], g["ensg"]))

    # Refresh bidirectional 1q22 <-> ENSG00000287839 tx_fusion metadata on GENCODE v{gv}
    tx_base = None
    for x in hml2:
        if x.get("id") == "GEVE_HML-2_chr1_155627590" and isinstance(x.get("tx_fusion"), dict):
            tx_base = dict(x["tx_fusion"])
            tx_base["partner_uid"] = "pg:ENSG00000287839"
            tx_base["partner_label"] = "ENSG00000287839 (RP11-29H23.5 / GON4L pseudogene locus)"
            tx_base["gencode_gene"] = "ENSG00000287839.3"
            tx_base.pop("gencode49_gene", None)
            tx_base["summary"] = (
                f"HML-2 1q22 (K102 / ERVK-7) sits on the minus strand in the sense orientation inside "
                f"the GON4L-pseudogene locus (GENCODE v{gv} ENSG00000287839.3; legacy RP11-29H23.5 / ENSG00000246203). "
                f"Rather than relying solely on its own 5' LTR, 1q22 is expressed through spliced chimeric "
                f"isoforms starting in the upstream GON4L-pseudogene exon (splicing either via an exonized LTR12F "
                f"element or directly into 1q22) as well as LTR12F-initiated isoforms (Murimi-Worstell et al. 2025, "
                f"Mob DNA 16:29). GENCODE v{gv} annotates ENSG00000287839.3 as protein_coding carrying 1q22's "
                f"1,375 aa CDS (chr1:155,627,591-155,631,715); HERV-only EM total TPM preserves 1q22 "
                f"transcription whereas non-GENCODE residual TPM subtracts reads assigned to ENSG00000287839.3."
            )
            x["tx_fusion"] = tx_base
            x["rna"] = f"ENSG00000287839.3 (RP11-29H23.5 / GON4L pseudogene locus, sense strand; GENCODE v{gv})"
    for x in te_loci:
        if x.get("id") == "GEVE_HML-2_chr1_155627590":
            x["rna"] = f"ENSG00000287839.3 (RP11-29H23.5 / GON4L pseudogene locus, sense strand; GENCODE v{gv})"
    if tx_base:
        for g in pseudos:
            if g["ensg"] == "ENSG00000287839":
                g["tx_fusion"] = {
                    **tx_base,
                    "partner_uid": "hml2:GEVE_HML-2_chr1_155627590",
                    "partner_label": "HML-2 1q22 (K102 / ERVK-7)",
                    "summary": (
                        f"GENCODE v{gv} ENSG00000287839.3 (formerly annotated in GENCODE v26 as the unprocessed "
                        f"GON4L pseudogene RP11-29H23.5 / ENSG00000246203) is actively transcribed straight into "
                        f"the sense-strand HML-2 1q22 (K102) provirus, both directly (skipping LTR12F; "
                        f"ENST00000713941.1) and via the intervening exonized LTR12F element (ENST00000714258.1) "
                        f"(Murimi-Worstell et al. 2025, Mob DNA 16:29). GENCODE v{gv} annotates this locus as "
                        f"protein_coding because it carries 1q22's 1,375 aa CDS."
                    ),
                }

    dump_json_gz(os.path.join(DATA_DIR, "lncrna_te_exons.json.gz"), kept_lnc)
    dump_json_gz(os.path.join(DATA_DIR, "pseudogenes_te.json.gz"), pseudos)
    with open(os.path.join(DATA_DIR, "hml2_322.json"), "w", encoding="utf-8") as fh:
        json.dump(hml2, fh, separators=(",", ":"), ensure_ascii=False)
    dump_json_gz(os.path.join(DATA_DIR, "te_loci.json.gz"), te_loci)

    print(
        f"[DONE GENCODE v{gv}] lncRNA={len(kept_lnc):,}/{len(lncrnas):,} "
        f"({os.path.getsize(os.path.join(DATA_DIR, 'lncrna_te_exons.json.gz'))/1024:.1f} KB), "
        f"pseudogenes={len(pseudos):,} "
        f"({os.path.getsize(os.path.join(DATA_DIR, 'pseudogenes_te.json.gz'))/1024:.1f} KB) "
        f"in {time.time()-t_all:.1f}s"
    )


if __name__ == "__main__":
    main()
