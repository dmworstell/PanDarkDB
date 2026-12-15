#!/usr/bin/env python3
"""
1. Deduplicate redundant HGSVC3 HERVK MEIs that overlap curated HML-2 loci (e.g. 7p22.1, 11q22.1, chrX).
2. Extract GENCODE v46 transcribed pseudogenes (processed, unprocessed, unitary, translated) AND
   TE-exon-overlapping processed/unprocessed pseudogenes, intersecting exact exons against
   UCSC RepeatMasker, polymorphic HPRC/HGSVC3 TEs, ENCODE v3 cCREs, and ENCODE 340-TF TFBS.
"""
import collections
import gzip
import json
import os
import re
import time

SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/reg_mei"
DATA_DIR = "/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data"
BIN = 10000
STANDARD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
TE_CLASSES = {"SINE", "LINE", "LTR", "DNA", "Retroposon"}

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
}
ALL_PSEUDO_BT = TRANSCRIBED_BT | OTHER_PSEUDO_BT

PRIORITY_TFS = {
    "CTCF", "RAD21", "SMC3", "TP53", "STAT1", "STAT3", "RELA", "NFKB1", "IRF1", "IRF3",
    "REST", "TRIM28", "SETDB1", "MYC", "MAX", "EP300", "POLR2A", "POU5F1", "SOX2",
    "ESR1", "AR", "FOXA1", "GATA1", "GATA2", "GATA3", "SPI1", "JUN", "FOS", "CEBPB",
    "YY1", "SP1", "EGR1", "HNF4A", "TCF7L2", "RUNX1", "EZH2", "SUZ12", "HDAC1", "HDAC2",
}
CCRE_RANK = {"PLS": 0, "pELS": 1, "dELS": 2, "DNase-H3K4me3": 3, "CTCF-only": 4}


def load_json_maybe_gz(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as f:
            return json.load(f)
    with open(path) as f:
        return json.load(f)


def dump_json_gz(path, obj):
    with gzip.open(path, "wt", compresslevel=9) as f:
        json.dump(obj, f, separators=(",", ":"))


def dump_json(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, separators=(",", ":"))


def merge_intervals(iv_list):
    if not iv_list:
        return []
    iv_list.sort()
    merged = [list(iv_list[0])]
    for s, e in iv_list[1:]:
        if s <= merged[-1][1]:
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


def main():
    t0 = time.time()
    hml2 = load_json_maybe_gz(f"{DATA_DIR}/hml2_322.json")
    te_loci = load_json_maybe_gz(f"{DATA_DIR}/te_loci.json.gz")
    sololtr = load_json_maybe_gz(f"{DATA_DIR}/sololtr_217.json")
    meis = load_json_maybe_gz(f"{DATA_DIR}/mei_alu_sva.json.gz")
    noncoding = load_json_maybe_gz(f"{DATA_DIR}/noncoding_1992.json.gz")

    # 1. Remove redundant HGSVC3 HERVK MEIs that overlap curated HML-2 loci
    before_mei = len(meis)
    dedup_meis = []
    removed_hervk = []
    for m in meis:
        if m["cls"] == "HERVK":
            overlaps_hml2 = any(
                h.get("c") == m["c"] and h.get("s", 0) > 0 and m["e"] >= h["s"] - 5000 and m["s"] <= h["e"] + 5000
                for h in hml2
            )
            if overlaps_hml2:
                removed_hervk.append(m["id"])
                continue
        dedup_meis.append(m)
    print(f"[Dedupe HERVK MEIs] {before_mei} -> {len(dedup_meis)} (removed {len(removed_hervk)}: {removed_hervk})")

    # 2. Parse GENCODE v46 pseudogenes & exons
    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_gnm = re.compile(r'gene_name "([^"]+)"')
    re_gtp = re.compile(r'gene_type "([^"]+)"')

    pg_meta = {}
    pg_exons = collections.defaultdict(list)
    with gzip.open(f"{SCRATCH}/gencode.v46.basic.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            chrom = p[0]
            if chrom not in STANDARD_CHROMS:
                continue
            feat = p[2]
            if feat == "gene":
                gt_m = re_gtp.search(p[8])
                if not gt_m:
                    continue
                gt = gt_m.group(1)
                if gt not in ALL_PSEUDO_BT:
                    continue
                gid = re_gid.search(p[8]).group(1).split(".")[0]
                gn_m = re_gnm.search(p[8])
                pg_meta[gid] = {
                    "ensg": gid,
                    "sym": gn_m.group(1) if gn_m else gid,
                    "bt": gt,
                    "tr": 1 if gt in TRANSCRIBED_BT else 0,
                    "c": chrom,
                    "s": int(p[3]),
                    "e": int(p[4]),
                    "st": p[6],
                }
            elif feat == "exon":
                gid = re_gid.search(p[8]).group(1).split(".")[0]
                if gid in pg_meta:
                    pg_exons[gid].append((int(p[3]), int(p[4])))

    # 2b. Also include any GENCODE v26 pseudogenes (e.g. RP11-29H23.5 / ENSG00000246203, GON4L pseudogene at 1q22)
    g26_path = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/pancancer_hprc/g026_tracked_genes.json"
    if os.path.exists(g26_path):
        g26 = json.load(open(g26_path))
        added_g26 = 0
        for eid_raw, v in g26.items():
            eid = eid_raw.split(".")[0]
            bt = v.get("biotype", "")
            chrom = v.get("chrom", "")
            if eid in pg_meta or chrom not in STANDARD_CHROMS or bt not in ALL_PSEUDO_BT:
                continue
            sym = v.get("sym") or eid
            if eid == "ENSG00000246203":
                sym = "RP11-29H23.5 (GON4L pseudogene)"
            pg_meta[eid] = {
                "ensg": eid,
                "sym": sym,
                "bt": bt,
                "tr": 1 if bt in TRANSCRIBED_BT else 0,
                "c": chrom,
                "s": int(v["start"]),
                "e": int(v["end"]),
                "st": v.get("strand", "."),
            }
            pg_exons[eid].append((int(v["start"]), int(v["end"])))
            added_g26 += 1
        print(f"[GENCODE v26 pseudogenes added] {added_g26}")

    pseudos = []
    for gid, m in pg_meta.items():
        exs = merge_intervals(pg_exons.get(gid, [(m["s"], m["e"])]))
        m["nx"] = len(exs)
        m["exbp"] = sum(b - a + 1 for a, b in exs)
        m["bp"] = max(1, m["e"] - m["s"])
        m["_exons"] = exs
        pseudos.append(m)
    print(f"[Pseudogenes] Parsed {len(pseudos)} total ({sum(p['tr'] for p in pseudos)} transcribed) in {time.time()-t0:.1f}s")

    # 3. Intersect RepeatMasker with pseudogene exons
    t1 = time.time()
    q_ivs = []
    for i, g in enumerate(pseudos):
        for ex_idx, (es, ee) in enumerate(g["_exons"]):
            q_ivs.append((g["c"], es, ee, (i, ex_idx)))
    rm_bins = build_bins(q_ivs)

    pg_te = [collections.defaultdict(int) for _ in range(len(pseudos))]
    pg_cls = [collections.Counter() for _ in range(len(pseudos))]
    pg_ex_hit = [set() for _ in range(len(pseudos))]
    pg_te_ivs = [[] for _ in range(len(pseudos))]

    with gzip.open(f"{SCRATCH}/rmsk.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 13 or p[11] not in TE_CLASSES:
                continue
            chrom = p[5]
            s, e = int(p[6]), int(p[7])
            b0, b1 = s // BIN, e // BIN
            if not any((chrom, b) in rm_bins for b in range(b0, b1 + 1)):
                continue
            sub, rcls, rfam = p[10], p[11], p[12]
            short_cls = (
                "Alu" if rfam == "Alu" else
                ("SVA" if rfam == "SVA" or rcls == "Retroposon" else
                ("LINE-1" if rfam == "L1" else
                ("ERV/LTR" if rcls == "LTR" else
                ("LINE-2/other" if rcls == "LINE" else
                ("MIR/SINE" if rcls == "SINE" else "DNA")))))
            )
            seen = set()
            for b in range(b0, b1 + 1):
                for qs, qe, key in rm_bins.get((chrom, b), ()):
                    if e >= qs and s <= qe and key not in seen:
                        seen.add(key)
                        ov_s, ov_e = max(s, qs), min(e, qe)
                        ov = ov_e - ov_s + 1
                        if ov < 10:
                            continue
                        idx, ex_idx = key
                        pg_te[idx][sub] += ov
                        pg_cls[idx][short_cls] += ov
                        pg_ex_hit[idx].add(ex_idx)
                        pg_te_ivs[idx].append((ov_s, ov_e))

    for i, g in enumerate(pseudos):
        if pg_ex_hit[i]:
            merged_te = merge_intervals(pg_te_ivs[i])
            te_bp = sum(b - a + 1 for a, b in merged_te)
            g["te_nx"] = len(pg_ex_hit[i])
            g["te_bp"] = te_bp
            g["te_pct"] = round(min(100.0, 100.0 * te_bp / max(1, g["exbp"])))
            g["te_sub"] = ",".join(k for k, _ in sorted(pg_te[i].items(), key=lambda kv: -kv[1])[:5])
            g["te_cls"] = ",".join(k for k, _ in pg_cls[i].most_common(4))
        else:
            g["te_nx"] = 0
            g["te_bp"] = 0
            g["te_pct"] = 0
    print(f"[RMSK pseudogenes] {sum(1 for g in pseudos if g['te_nx'] > 0)}/{len(pseudos)} w/ TE exons in {time.time()-t1:.1f}s")

    # 4. Cross-link polymorphic TEs <-> pseudogene exons
    pg_poly = [set() for _ in range(len(pseudos))]

    def append_rna(obj, tags):
        existing = [t.strip() for t in (obj.get("rna") or "").split(";") if t.strip()]
        for tg in tags:
            if tg not in existing:
                existing.append(tg)
        if existing:
            obj["rna"] = "; ".join(existing[:5])

    def scan_tes(items, get_coords, get_label):
        hits_n = 0
        for obj in items:
            c, s, e = get_coords(obj)
            if c not in STANDARD_CHROMS or s <= 0:
                continue
            ps, pe = (s - 250, e + 250) if (e - s) <= 2 else (s, e)
            found = []
            seen_i = set()
            lbl = get_label(obj)
            for b in range(ps // BIN, pe // BIN + 1):
                for qs, qe, (idx, _) in rm_bins.get((c, b), ()):
                    if pe >= qs and ps <= qe and idx not in seen_i:
                        seen_i.add(idx)
                        g = pseudos[idx]
                        pg_poly[idx].add(lbl)
                        tag_kind = "transcribed pseudogene" if g["tr"] else "pseudogene"
                        found.append(g["sym"] if "pseudogene" in g["sym"].lower() else f"{g['sym']} ({tag_kind})")
            if found:
                hits_n += 1
                append_rna(obj, found)
        return hits_n

    n_h = scan_tes(hml2, lambda x: (x.get("c",""), x.get("s",0), x.get("e",0)), lambda x: f"HML-2 ({x.get('loc') or x['id']})")
    n_m = scan_tes(dedup_meis, lambda m: (m["c"], m["s"], m["e"]), lambda m: f"{m['sub']} ({'non-ref' if m['src']=='NONREF' else 'ref-poly'})")
    n_l = scan_tes(te_loci, lambda x: (x.get("c",""), x.get("s",0), x.get("e",0)), lambda x: f"{x.get('sub') or x.get('fam')} ({x['id']})")
    n_s = scan_tes(sololtr, lambda x: (x.get("c",""), x.get("s",0), x.get("e",0)), lambda x: f"Solo-LTR {x.get('sub')}")
    # Also annotate HML-2 loci with host pseudogene gene-body (intron) overlaps when not already exonic
    body_bins = build_bins([(g["c"], g["s"], g["e"], i) for i, g in enumerate(pseudos)])
    for h in hml2:
        c, s, e = h.get("c", ""), h.get("s", 0), h.get("e", 0)
        if c not in STANDARD_CHROMS or s <= 0:
            continue
        found = []
        seen_i = set()
        for b in range(s // BIN, e // BIN + 1):
            for qs, qe, idx in body_bins.get((c, b), ()):
                if e >= qs and s <= qe and idx not in seen_i:
                    seen_i.add(idx)
                    g = pseudos[idx]
                    tag_kind = "transcribed pseudogene" if g["tr"] else "pseudogene"
                    found.append(g["sym"] if "pseudogene" in g["sym"].lower() else f"{g['sym']} ({tag_kind})")
                    pg_poly[idx].add(f"HML-2 ({h.get('loc') or h['id']})")
        if found:
            append_rna(h, found)

    for i, g in enumerate(pseudos):
        if pg_poly[i]:
            g["poly_te"] = "; ".join(sorted(pg_poly[i])[:4])
    print(f"[Poly-TE <-> Pseudogenes] HML-2:{n_h} MEI:{n_m} TE_loci:{n_l} SoloLTR:{n_s} | pseudos w/ poly-TE:{sum(1 for x in pg_poly if x)}")

    # 5. Keep ALL GENCODE v46 + v26 transcribed, processed, unprocessed, and unitary pseudogenes
    nc_by_ensg = {x["ensg"].split(".")[0]: x for x in noncoding}
    kept = []
    for g in pseudos:
        old = nc_by_ensg.get(g["ensg"])
        if old:
            for k in ("gtex", "gtis", "top", "bc", "ribo"):
                if old.get(k) not in (None, ""):
                    g[k] = old[k]
        kept.append(g)
    print(f"[Kept pseudogenes] {len(kept)} / {len(pseudos)} (transcribed: {sum(g['tr'] for g in kept)}, TE-exon: {sum(1 for g in kept if g['te_nx']>0)})")

    # 6. Annotate kept pseudogenes with ENCODE cCREs & 340-TF TFBS
    t2 = time.time()
    reg_ivs = []
    for i, g in enumerate(kept):
        tss = g["s"] if g["st"] != "-" else g["e"]
        reg_ivs.append((g["c"], max(0, tss - 500), tss + 500, i))
        for es, ee in g["_exons"]:
            reg_ivs.append((g["c"], es, ee, i))
    reg_bins = build_bins(reg_ivs)

    ccre_hits = collections.defaultdict(set)
    with open(f"{SCRATCH}/GRCh38-cCREs.bed") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            b0, b1 = s // BIN, e // BIN
            if not any((c, b) in reg_bins for b in range(b0, b1 + 1)):
                continue
            seen_i = set()
            for b in range(b0, b1 + 1):
                for qs, qe, idx in reg_bins.get((c, b), ()):
                    if e >= qs and s <= qe and idx not in seen_i:
                        seen_i.add(idx)
                        for tok in p[5].split(","):
                            if tok.strip():
                                ccre_hits[idx].add(tok.strip())

    tfbs_hits = collections.defaultdict(dict)
    with gzip.open(f"{SCRATCH}/encRegTfbsClusteredWithCells.hg38.bed.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            b0, b1 = s // BIN, e // BIN
            if not any((c, b) in reg_bins for b in range(b0, b1 + 1)):
                continue
            tf = p[3]
            score = int(p[4]) if p[4].isdigit() else 0
            ncells = p[5].count(",") + 1 if len(p) > 5 and p[5] else 1
            seen_i = set()
            for b in range(b0, b1 + 1):
                for qs, qe, idx in reg_bins.get((c, b), ()):
                    if e >= qs and s <= qe and idx not in seen_i:
                        seen_i.add(idx)
                        prev = tfbs_hits[idx].get(tf)
                        if prev is None or score > prev[0]:
                            tfbs_hits[idx][tf] = (score, ncells)

    for i, g in enumerate(kept):
        g.pop("_exons", None)
        cc = fmt_ccre(ccre_hits.get(i))
        tf, ntf = fmt_tfbs(tfbs_hits.get(i))
        if cc: g["ccre"] = cc
        if tf:
            g["tfbs"] = tf
            g["ntf"] = ntf

    print(f"[Reg pseudogenes] cCRE:{len(ccre_hits)} TFBS:{len(tfbs_hits)} in {time.time()-t2:.1f}s")

    dump_json_gz(f"{DATA_DIR}/pseudogenes_te.json.gz", kept)
    dump_json_gz(f"{DATA_DIR}/mei_alu_sva.json.gz", dedup_meis)
    dump_json(f"{DATA_DIR}/hml2_322.json", hml2)
    dump_json_gz(f"{DATA_DIR}/te_loci.json.gz", te_loci)
    dump_json(f"{DATA_DIR}/sololtr_217.json", sololtr)

    sz = os.path.getsize(f"{DATA_DIR}/pseudogenes_te.json.gz") / 1024.0
    print(f"Wrote pseudogenes_te.json.gz ({sz:.1f} KB, {len(kept)} records) in {time.time()-t0:.1f}s total")


if __name__ == "__main__":
    main()
