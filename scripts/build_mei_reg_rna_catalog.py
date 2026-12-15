#!/usr/bin/env python3
"""
Build PanDarkDB regulatory (ENCODE cCREs + 340-TF TFBS), polymorphic Alu/SVA/L1 MEI (HGSVC3),
and miRNA / lncRNA TE-exon overlap datasets, and annotate existing PanDarkDB catalogs.
"""
import collections
import csv
import gzip
import json
import math
import os
import re
import time

csv.field_size_limit(10**7)

SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/reg_mei"
DATA_DIR = "/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data"

BIN = 10000
STANDARD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
TE_CLASSES = {"SINE", "LINE", "LTR", "DNA", "Retroposon"}

# High-interest TFs prioritized when summarizing >5 bound TFs (still keeping top-scored TFs too)
PRIORITY_TFS = {
    "CTCF", "RAD21", "SMC3", "TP53", "STAT1", "STAT3", "RELA", "NFKB1", "IRF1", "IRF3",
    "REST", "TRIM28", "SETDB1", "KAP1", "ZNF274", "MYC", "MAX", "EP300", "POLR2A",
    "POU5F1", "SOX2", "NANOG", "KLF4", "ESR1", "AR", "FOXA1", "GATA1", "GATA2", "GATA3",
    "SPI1", "JUN", "FOS", "FOSL1", "CEBPB", "YY1", "SP1", "EGR1", "HNF4A", "TCF7L2",
    "RUNX1", "PAX5", "BCL11A", "SMAD3", "E2F1", "BRCA1", "EZH2", "SUZ12", "HDAC1", "HDAC2",
}

CCRE_RANK = {"PLS": 0, "pELS": 1, "dELS": 2, "DNase-H3K4me3": 3, "CTCF-only": 4}
CCRE_SHORT = {
    "PLS": "Promoter (PLS)",
    "pELS": "Proximal enhancer (pELS)",
    "dELS": "Distal enhancer (dELS)",
    "DNase-H3K4me3": "Poised regulatory",
    "CTCF-only": "CTCF insulator",
}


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


def load_pop_map():
    pm = {}
    with open(f"{SCRATCH}/1kgp_3202.panel") as f:
        f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) >= 7:
                pm[p[1]] = (p[5], p[6])
    # Known Coriell / GIAB / HGSVC3 samples outside 3202 panel
    pm.setdefault("NA24385", ("AJI", "EUR"))  # HG002 Ashkenazi Jewish
    pm.setdefault("NA21487", ("MKK", "AFR"))  # Maasai in Kinyawa, Kenya
    return pm


def parse_gt_alleles(gt):
    if not gt or gt == ".":
        return []
    parts = gt.split("|")
    out = []
    if len(parts) >= 2:
        for a in parts[:2]:
            if a in ("0", "1"):
                out.append(a)
        if not out and len(parts) >= 3 and parts[2] in ("0", "1"):
            out.append(parts[2])
    else:
        for a in re.split(r"[/|]", gt):
            if a in ("0", "1"):
                out.append(a)
    return out


def compute_fst(sp_freqs):
    vals = [v for v in sp_freqs.values() if v is not None]
    if len(vals) < 2:
        return 0.0
    pbar = sum(vals) / len(vals)
    denom = pbar * (1.0 - pbar)
    if denom <= 1e-6:
        return 0.0
    var = sum((v - pbar) ** 2 for v in vals) / len(vals)
    return round(min(1.0, max(0.0, var / denom)), 3)


def parse_mei_subfamily(te_desig, l1_info, palmer_info):
    sub = ""
    ori = ""
    tsd = ""
    tail = ""
    if l1_info and l1_info != "NONE":
        m = re.search(r"RM_Annotation:([^;]+)", l1_info)
        if m and m.group(1) not in ("NONE", "NA", ""):
            sub = m.group(1).strip()
        m = re.search(r"Orientation:([+-])", l1_info)
        if m:
            ori = m.group(1)
        m = re.search(r"Tail_Type:([^;]+)", l1_info)
        if m and m.group(1) != "NONE":
            tail = m.group(1).replace("Possible_", "").replace("_", " ").strip()
    if palmer_info and palmer_info != "NONE":
        if not sub or sub in ("Alu", "L1Ambig", "SVA"):
            m = re.search(r"SUBFAM=([^;]+)", palmer_info)
            if m and m.group(1) not in ("NONE", "L1Ambig", ""):
                sub = m.group(1).strip()
        if not ori:
            m = re.search(r"STRAND=([+-])", palmer_info)
            if m:
                ori = m.group(1)
        m = re.search(r"TSD=([ACGTacgt]+)", palmer_info)
        if m:
            tsd = m.group(1).upper()[:24]
    if not sub:
        if "Alu" in te_desig:
            sub = "Alu"
        elif "SVA" in te_desig:
            sub = "SVA"
        elif "L1" in te_desig:
            sub = "L1"
        else:
            sub = te_desig
    return sub, ori, tsd, tail


def parse_hgsvc3_meis(pop_map):
    t0 = time.time()
    meis = []

    def process_file(fname, is_ref_del):
        with gzip.open(f"{SCRATCH}/{fname}", "rt") as f:
            r = csv.DictReader(f)
            samps = [c for c in r.fieldnames if c.startswith(("HG", "NA"))]
            samp_sp = {s: pop_map.get(s, ("", ""))[1] for s in samps}
            for row in r:
                chrom = row["CHROM"]
                if chrom not in STANDARD_CHROMS:
                    continue
                te = row.get("TE_Designation", "")
                if te == "SINE/Alu":
                    cls = "Alu"
                elif te == "Retroposon/SVA":
                    cls = "SVA"
                elif te == "LINE/L1":
                    cls = "LINE1"
                elif te == "HERVK":
                    cls = "HERVK"
                else:
                    continue

                pos = int(row["POS"])
                if is_ref_del:
                    svlen = max(1, len(row["REF"]) - len(row["ALT"]))
                    start, end = pos, pos + svlen
                    sub, ori, tsd, tail = cls, "", "", ""
                else:
                    svlen = max(1, len(row["ALT"]) - len(row["REF"]))
                    start, end = pos, pos + 1
                    sub, ori, tsd, tail = parse_mei_subfamily(
                        te, row.get("L1ME-AID_INFO", ""), row.get("PALMER_INFO", "")
                    )

                # Compute presence allele frequency globally & per superpopulation
                # Non-ref INS: '1' = MEI present; Ref DEL: '0' = MEI present
                pres_allele = "0" if is_ref_del else "1"
                tot_pres, tot_n = 0, 0
                sp_pres = collections.Counter()
                sp_n = collections.Counter()
                for s in samps:
                    als = parse_gt_alleles(row[s])
                    if not als:
                        continue
                    sp = samp_sp[s]
                    for a in als:
                        tot_n += 1
                        is_p = 1 if a == pres_allele else 0
                        tot_pres += is_p
                        if sp:
                            sp_n[sp] += 1
                            sp_pres[sp] += is_p
                if tot_n < 10:
                    continue
                af = round(tot_pres / tot_n, 4)
                sp_f = {}
                for sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
                    sp_f[sp] = round(sp_pres[sp] / sp_n[sp], 3) if sp_n[sp] > 0 else None
                fst = compute_fst(sp_f)

                rec = {
                    "id": row["ID"],
                    "c": chrom,
                    "s": start,
                    "e": end,
                    "len": svlen,
                    "cls": cls,
                    "sub": sub,
                    "st": ori,
                    "src": "REF_POLY" if is_ref_del else "NONREF",
                    "af": af,
                    "np": tot_pres,
                    "nh": tot_n,
                    "afr": sp_f["AFR"],
                    "amr": sp_f["AMR"],
                    "eas": sp_f["EAS"],
                    "eur": sp_f["EUR"],
                    "sas": sp_f["SAS"],
                    "fst": fst,
                }
                if tsd:
                    rec["tsd"] = tsd
                if tail:
                    rec["tail"] = tail
                meis.append(rec)

    process_file("MEI_Callset_GRCh38.csv.gz", is_ref_del=False)
    process_file("GRCh38_MEIs.csv.gz", is_ref_del=True)
    cnt = collections.Counter((m["cls"], m["src"]) for m in meis)
    print(f"[HGSVC3 MEIs] Parsed {len(meis)} in {time.time()-t0:.1f}s: {dict(cnt)}")
    return meis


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


def parse_mirnas_and_lncrnas():
    t0 = time.time()
    mirnas = []
    with gzip.open(f"{SCRATCH}/wgRna.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10 or p[9] != "miRNA":
                continue
            chrom = p[1]
            if chrom not in STANDARD_CHROMS:
                continue
            s, e = int(p[2]), int(p[3])
            name = p[4]
            strand = p[6]
            mirnas.append({
                "id": f"miR:{name}:{chrom}:{s}",
                "sym": name,
                "c": chrom,
                "s": s,
                "e": e,
                "st": strand,
                "bp": max(1, e - s),
            })

    # Parse GENCODE v46 lncRNA genes & exons
    lnc_meta = {}
    lnc_exons = collections.defaultdict(list)
    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_gnm = re.compile(r'gene_name "([^"]+)"')
    re_gtp = re.compile(r'gene_type "([^"]+)"')

    with gzip.open(f"{SCRATCH}/gencode.v46.lncRNA.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            chrom = p[0]
            if chrom not in STANDARD_CHROMS:
                continue
            feat = p[2]
            if feat == "gene":
                attrs = p[8]
                gid = re_gid.search(attrs).group(1).split(".")[0]
                gnm_m = re_gnm.search(attrs)
                gtp_m = re_gtp.search(attrs)
                lnc_meta[gid] = {
                    "ensg": gid,
                    "sym": gnm_m.group(1) if gnm_m else gid,
                    "bt": gtp_m.group(1) if gtp_m else "lncRNA",
                    "c": chrom,
                    "s": int(p[3]),
                    "e": int(p[4]),
                    "st": p[6],
                }
            elif feat == "exon":
                gid = re_gid.search(p[8]).group(1).split(".")[0]
                lnc_exons[gid].append((int(p[3]), int(p[4])))

    lncrnas = []
    for gid, m in lnc_meta.items():
        exs = merge_intervals(lnc_exons.get(gid, [(m["s"], m["e"])]))
        exbp = sum(b - a + 1 for a, b in exs)
        m["nx"] = len(exs)
        m["exbp"] = exbp
        m["bp"] = max(1, m["e"] - m["s"])
        m["_exons"] = exs
        lncrnas.append(m)

    print(f"[RNAs] Parsed {len(mirnas)} miRNAs + {len(lncrnas)} GENCODE v46 lncRNAs in {time.time()-t0:.1f}s")
    return mirnas, lncrnas


def build_bins(intervals):
    """intervals: list of (chrom, start, end, key)"""
    bins = collections.defaultdict(list)
    for chrom, s, e, key in intervals:
        if chrom not in STANDARD_CHROMS or e < s:
            continue
        b0 = s // BIN
        b1 = e // BIN
        for b in range(b0, b1 + 1):
            bins[(chrom, b)].append((s, e, key))
    return bins


def annotate_ccre_and_tfbs(query_intervals):
    """
    query_intervals: list of (chrom, start, end, key)
    Returns:
      ccre_hits: dict[key -> set of cCRE classes]
      tfbs_hits: dict[key -> dict[tf_name -> (max_score, n_cells)]]
    """
    t0 = time.time()
    bins = build_bins(query_intervals)
    print(f"[Reg Index] {len(query_intervals)} query intervals across {len(bins)} 10kb bins")

    ccre_hits = collections.defaultdict(set)
    with open(f"{SCRATCH}/GRCh38-cCREs.bed") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            chrom = p[0]
            s, e = int(p[1]), int(p[2])
            b0, b1 = s // BIN, e // BIN
            seen_k = None
            for b in range(b0, b1 + 1):
                lst = bins.get((chrom, b))
                if not lst:
                    continue
                for qs, qe, key in lst:
                    if e >= qs and s <= qe:
                        if seen_k is None:
                            seen_k = set()
                        if key not in seen_k:
                            seen_k.add(key)
                            # p[5] e.g. "dELS,CTCF-bound" or "PLS"
                            for tok in p[5].split(","):
                                tok = tok.strip()
                                if tok:
                                    ccre_hits[key].add(tok)
    print(f"[cCRE] Matched {len(ccre_hits)} elements in {time.time()-t0:.1f}s")

    t1 = time.time()
    tfbs_hits = collections.defaultdict(dict)
    with gzip.open(f"{SCRATCH}/encRegTfbsClusteredWithCells.hg38.bed.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            chrom = p[0]
            s, e = int(p[1]), int(p[2])
            b0, b1 = s // BIN, e // BIN
            any_hit = False
            for b in range(b0, b1 + 1):
                if (chrom, b) in bins:
                    any_hit = True
                    break
            if not any_hit:
                continue
            tf = p[3]
            score = int(p[4]) if p[4].isdigit() else 0
            ncells = p[5].count(",") + 1 if len(p) > 5 and p[5] else 1
            seen_k = set()
            for b in range(b0, b1 + 1):
                lst = bins.get((chrom, b))
                if not lst:
                    continue
                for qs, qe, key in lst:
                    if e >= qs and s <= qe and key not in seen_k:
                        seen_k.add(key)
                        prev = tfbs_hits[key].get(tf)
                        if prev is None or score > prev[0]:
                            tfbs_hits[key][tf] = (score, ncells)
    print(f"[TFBS] Matched {len(tfbs_hits)} elements in {time.time()-t1:.1f}s")
    return ccre_hits, tfbs_hits


def fmt_ccre(cset):
    if not cset:
        return ""
    core = [c for c in cset if c in CCRE_RANK]
    core.sort(key=lambda c: CCRE_RANK[c])
    ctcf = "CTCF-bound" in cset
    if core:
        lbl = core[0]
        if len(core) > 1:
            lbl = ",".join(core[:2])
        return f"{lbl},CTCF" if (ctcf and "CTCF-only" not in lbl) else lbl
    return "CTCF-bound" if ctcf else ""


def fmt_tfbs(tf_dict):
    if not tf_dict:
        return "", 0
    # Rank: priority TFs with decent score first, then highest score/cell count
    items = list(tf_dict.items())
    items.sort(key=lambda kv: (
        0 if (kv[0] in PRIORITY_TFS and kv[1][0] >= 350) else 1,
        -kv[1][0],
        -kv[1][1],
        kv[0],
    ))
    top = [k for k, _ in items[:6]]
    return ",".join(top), len(items)


def intersect_rmsk(mirnas, lncrnas, ref_poly_meis):
    """
    Single streaming pass over UCSC rmsk.txt.gz (5.68M rows) to:
    1) Map exact RepeatMasker TE overlaps on ALL 1,918 miRNAs
    2) Map exact RepeatMasker TE overlaps on ALL GENCODE v46 lncRNA EXONS
    3) Assign exact RepeatMasker subfamilies (AluYa5, SVA_F, L1HS...) to HGSVC3 ref-poly MEIs
    """
    t0 = time.time()
    q_intervals = []
    for i, m in enumerate(mirnas):
        q_intervals.append((m["c"], m["s"], m["e"], ("M", i, 0)))
    for i, g in enumerate(lncrnas):
        for ex_idx, (es, ee) in enumerate(g["_exons"]):
            q_intervals.append((g["c"], es, ee, ("L", i, ex_idx)))
    for i, mei in enumerate(ref_poly_meis):
        q_intervals.append((mei["c"], mei["s"], mei["e"], ("R", i, 0)))

    bins = build_bins(q_intervals)
    print(f"[RMSK Index] {len(q_intervals)} exon/miRNA/refMEI intervals across {len(bins)} bins")

    mir_te = [collections.defaultdict(int) for _ in range(len(mirnas))]       # subfam -> bp
    mir_cls = [collections.Counter() for _ in range(len(mirnas))]            # te_class -> bp
    lnc_te = [collections.defaultdict(int) for _ in range(len(lncrnas))]     # subfam -> bp
    lnc_cls = [collections.Counter() for _ in range(len(lncrnas))]           # te_class -> bp
    lnc_ex_hit = [set() for _ in range(len(lncrnas))]                        # exon indices with TE
    lnc_te_ivs = [[] for _ in range(len(lncrnas))]                           # for exact non-redundant TE bp
    ref_mei_best = [None] * len(ref_poly_meis)                               # (ov_bp, subfam, strand)

    with gzip.open(f"{SCRATCH}/rmsk.txt.gz", "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 13:
                continue
            rcls = p[11]
            if rcls not in TE_CLASSES:
                continue
            chrom = p[5]
            s, e = int(p[6]), int(p[7])
            b0, b1 = s // BIN, e // BIN
            any_hit = False
            for b in range(b0, b1 + 1):
                if (chrom, b) in bins:
                    any_hit = True
                    break
            if not any_hit:
                continue

            sub = p[10]
            rfam = p[12]
            rst = p[9]
            if rfam == "Alu":
                short_cls = "Alu"
            elif rfam == "SVA" or rcls == "Retroposon":
                short_cls = "SVA"
            elif rfam == "L1":
                short_cls = "LINE-1"
            elif rcls == "LTR":
                short_cls = "ERV/LTR"
            elif rcls == "LINE":
                short_cls = "LINE-2/other"
            elif rcls == "SINE":
                short_cls = "MIR/SINE"
            else:
                short_cls = "DNA"

            seen = set()
            for b in range(b0, b1 + 1):
                lst = bins.get((chrom, b))
                if not lst:
                    continue
                for qs, qe, key in lst:
                    if e >= qs and s <= qe and key not in seen:
                        seen.add(key)
                        ov_s = max(s, qs)
                        ov_e = min(e, qe)
                        ov = ov_e - ov_s + 1
                        if ov < 10:
                            continue
                        kind, idx, ex_idx = key
                        if kind == "M":
                            mir_te[idx][sub] += ov
                            mir_cls[idx][short_cls] += ov
                        elif kind == "L":
                            lnc_te[idx][sub] += ov
                            lnc_cls[idx][short_cls] += ov
                            lnc_ex_hit[idx].add(ex_idx)
                            lnc_te_ivs[idx].append((ov_s, ov_e))
                        elif kind == "R":
                            cur = ref_mei_best[idx]
                            if cur is None or ov > cur[0]:
                                ref_mei_best[idx] = (ov, sub, rst)

    # Apply exact subfamilies to ref-poly MEIs
    updated_ref = 0
    for i, mei in enumerate(ref_poly_meis):
        best = ref_mei_best[i]
        if best:
            mei["sub"] = best[1]
            if not mei["st"]:
                mei["st"] = best[2]
            updated_ref += 1

    # Summarize TE overlaps on miRNAs
    n_mir_te = 0
    for i, m in enumerate(mirnas):
        if mir_te[i]:
            n_mir_te += 1
            top_subs = [k for k, _ in sorted(mir_te[i].items(), key=lambda kv: -kv[1])[:4]]
            top_clss = [k for k, _ in mir_cls[i].most_common(3)]
            te_bp = min(m["bp"], sum(mir_te[i].values()))
            m["te_sub"] = ",".join(top_subs)
            m["te_cls"] = ",".join(top_clss)
            m["te_pct"] = round(100.0 * te_bp / max(1, m["bp"]))
        else:
            m["te_sub"] = ""
            m["te_cls"] = ""
            m["te_pct"] = 0

    # Summarize TE-exon overlaps on lncRNAs
    n_lnc_te = 0
    for i, g in enumerate(lncrnas):
        if lnc_ex_hit[i]:
            n_lnc_te += 1
            merged_te = merge_intervals(lnc_te_ivs[i])
            te_bp = sum(b - a + 1 for a, b in merged_te)
            top_subs = [k for k, _ in sorted(lnc_te[i].items(), key=lambda kv: -kv[1])[:5]]
            top_clss = [k for k, _ in lnc_cls[i].most_common(4)]
            g["te_nx"] = len(lnc_ex_hit[i])
            g["te_bp"] = te_bp
            g["te_pct"] = round(min(100.0, 100.0 * te_bp / max(1, g["exbp"])))
            g["te_sub"] = ",".join(top_subs)
            g["te_cls"] = ",".join(top_clss)
        else:
            g["te_nx"] = 0
            g["te_bp"] = 0
            g["te_pct"] = 0
            g["te_sub"] = ""
            g["te_cls"] = ""

    print(f"[RMSK Done in {time.time()-t0:.1f}s] ref-poly subfam updated: {updated_ref}/{len(ref_poly_meis)} | miRNAs w/ TE: {n_mir_te}/{len(mirnas)} | lncRNAs w/ TE-exon: {n_lnc_te}/{len(lncrnas)}")


def crosslink_polymorphic_tes_and_rnas(mirnas, lncrnas, meis, hml2, te_loci, sololtr):
    """
    Bidirectionally annotate:
    - Which miRNAs / lncRNA exons overlap a polymorphic TE (HGSVC3 Alu/SVA/L1 or HPRC HERV/L1/solo-LTR)
    - Which polymorphic TEs (MEIs, HML-2, TE loci, solo-LTRs) overlap a miRNA or lncRNA exon
    """
    t0 = time.time()
    # Index miRNAs & lncRNA exons into bins
    rna_ivs = []
    for i, m in enumerate(mirnas):
        rna_ivs.append((m["c"], m["s"], m["e"], ("M", i, m["sym"])))
    for i, g in enumerate(lncrnas):
        for es, ee in g["_exons"]:
            rna_ivs.append((g["c"], es, ee, ("L", i, g["sym"])))
    rna_bins = build_bins(rna_ivs)

    mir_poly = [set() for _ in range(len(mirnas))]
    lnc_poly = [set() for _ in range(len(lncrnas))]

    def scan_te_list(items, get_coords, get_label, set_rna_fn):
        n_hit = 0
        for obj in items:
            c, s, e = get_coords(obj)
            if c not in STANDARD_CHROMS or s <= 0:
                continue
            # Use +/-250 bp pad for point non-ref MEI insertions to catch exact exon insertion
            ps, pe = (s - 250, e + 250) if (e - s) <= 2 else (s, e)
            b0, b1 = ps // BIN, pe // BIN
            hits = []
            seen = set()
            lbl = get_label(obj)
            for b in range(b0, b1 + 1):
                lst = rna_bins.get((c, b))
                if not lst:
                    continue
                for qs, qe, (rk, ridx, rsym) in lst:
                    if pe >= qs and ps <= qe and (rk, ridx) not in seen:
                        seen.add((rk, ridx))
                        tag = f"{rsym} ({'miRNA' if rk == 'M' else 'lncRNA exon'})"
                        hits.append(tag)
                        if rk == "M":
                            mir_poly[ridx].add(lbl)
                        else:
                            lnc_poly[ridx].add(lbl)
            if hits:
                n_hit += 1
                set_rna_fn(obj, "; ".join(hits[:4]))
        return n_hit

    n_mei = scan_te_list(
        meis,
        lambda m: (m["c"], m["s"], m["e"]),
        lambda m: f"{m['sub']} ({'non-ref' if m['src']=='NONREF' else 'ref-poly'})",
        lambda m, v: m.__setitem__("rna", v),
    )
    n_hml2 = scan_te_list(
        hml2,
        lambda x: (x.get("c", ""), x.get("s", 0), x.get("e", 0)),
        lambda x: f"HML-2 ({x.get('loc') or x['id']})",
        lambda x, v: x.__setitem__("rna", v),
    )
    n_loc = scan_te_list(
        te_loci,
        lambda x: (x.get("c", ""), x.get("s", 0), x.get("e", 0)),
        lambda x: f"{x.get('sub') or x.get('fam')} ({x['id']})",
        lambda x, v: x.__setitem__("rna", v),
    )
    n_sltr = scan_te_list(
        sololtr,
        lambda x: (x.get("c", ""), x.get("s", 0), x.get("e", 0)),
        lambda x: f"Solo-LTR {x.get('sub')}",
        lambda x, v: x.__setitem__("rna", v),
    )

    for i, m in enumerate(mirnas):
        if mir_poly[i]:
            m["poly_te"] = "; ".join(sorted(mir_poly[i])[:4])
    for i, g in enumerate(lncrnas):
        if lnc_poly[i]:
            g["poly_te"] = "; ".join(sorted(lnc_poly[i])[:4])

    print(
        f"[Poly-TE <-> RNA Exons in {time.time()-t0:.1f}s] "
        f"MEIs hitting RNA exons: {n_mei} | HML-2: {n_hml2} | TE loci: {n_loc} | Solo-LTR: {n_sltr} | "
        f"miRNAs w/ poly-TE: {sum(1 for x in mir_poly if x)} | lncRNAs w/ poly-TE exon: {sum(1 for x in lnc_poly if x)}"
    )


def main():
    t_start = time.time()
    pop_map = load_pop_map()

    # Load existing PanDarkDB JSONs
    hml2 = load_json_maybe_gz(f"{DATA_DIR}/hml2_322.json")
    te_loci = load_json_maybe_gz(f"{DATA_DIR}/te_loci.json.gz")
    sololtr = load_json_maybe_gz(f"{DATA_DIR}/sololtr_217.json")
    ncorfs = load_json_maybe_gz(f"{DATA_DIR}/ncorfs.json.gz")
    noncoding = load_json_maybe_gz(f"{DATA_DIR}/noncoding_1992.json.gz")

    # 1. Parse HGSVC3 polymorphic Alu / SVA / L1 / HERVK MEIs
    meis = parse_hgsvc3_meis(pop_map)
    ref_poly_meis = [m for m in meis if m["src"] == "REF_POLY"]

    # 2. Parse miRNAs & GENCODE v46 lncRNAs
    mirnas, lncrnas = parse_mirnas_and_lncrnas()

    # 3. Intersect UCSC RepeatMasker against miRNAs, lncRNA EXONS, and ref-poly MEIs
    intersect_rmsk(mirnas, lncrnas, ref_poly_meis)

    # 4. Cross-link polymorphic TEs <-> miRNAs / lncRNA exons
    crosslink_polymorphic_tes_and_rnas(mirnas, lncrnas, meis, hml2, te_loci, sololtr)

    # 5. Intersect ENCODE v3 cCREs + ENCODE 340-TF TFBS against ALL PanDarkDB elements!
    reg_queries = []
    for i, m in enumerate(meis):
        # For non-ref point insertions, check +/-150 bp regulatory window
        pad = 150 if m["src"] == "NONREF" else 0
        reg_queries.append((m["c"], max(0, m["s"] - pad), m["e"] + pad, ("mei", i)))
    for i, x in enumerate(hml2):
        if x.get("s", 0) > 0:
            reg_queries.append((x["c"], x["s"], x["e"], ("hml2", i)))
    for i, x in enumerate(te_loci):
        if x.get("s", 0) > 0:
            reg_queries.append((x["c"], x["s"], x["e"], ("loc", i)))
    for i, x in enumerate(sololtr):
        if x.get("s", 0) > 0:
            reg_queries.append((x["c"], x["s"], x["e"], ("sltr", i)))
    for i, x in enumerate(ncorfs):
        if x.get("s", 0) > 0:
            reg_queries.append((x["c"], x["s"], x["e"], ("ncorf", i)))
    for i, m in enumerate(mirnas):
        reg_queries.append((m["c"], max(0, m["s"] - 250), m["e"] + 250, ("mir", i)))
    for i, g in enumerate(lncrnas):
        # Check TSS promoter (+/-500 bp) AND exons!
        tss = g["s"] if g["st"] != "-" else g["e"]
        reg_queries.append((g["c"], max(0, tss - 500), tss + 500, ("lnc", i)))
        for es, ee in g["_exons"]:
            reg_queries.append((g["c"], es, ee, ("lnc", i)))

    ccre_hits, tfbs_hits = annotate_ccre_and_tfbs(reg_queries)

    def attach_reg(lst, tag):
        n_ccre, n_tf = 0, 0
        for i, obj in enumerate(lst):
            cc = fmt_ccre(ccre_hits.get((tag, i)))
            tf, ntf = fmt_tfbs(tfbs_hits.get((tag, i)))
            if cc:
                obj["ccre"] = cc
                n_ccre += 1
            elif "ccre" not in obj:
                obj.pop("ccre", None)
            if tf:
                obj["tfbs"] = tf
                obj["ntf"] = ntf
                n_tf += 1
            else:
                obj.pop("tfbs", None)
                obj.pop("ntf", None)
        print(f"  [{tag:5s}] cCRE: {n_ccre:6d}/{len(lst)} | TFBS: {n_tf:6d}/{len(lst)}")

    attach_reg(meis, "mei")
    attach_reg(hml2, "hml2")
    attach_reg(te_loci, "loc")
    attach_reg(sololtr, "sltr")
    attach_reg(ncorfs, "ncorf")
    attach_reg(mirnas, "mir")
    attach_reg(lncrnas, "lnc")

    # 6. Merge TCGA/GTEx cancer/healthy expression from noncoding_1992 into GENCODE v46 lncRNAs
    nc_by_ensg = {x["ensg"].split(".")[0]: x for x in noncoding}
    lnc_ensgs = set()
    for g in lncrnas:
        g.pop("_exons", None)
        eid = g["ensg"]
        lnc_ensgs.add(eid)
        old = nc_by_ensg.get(eid)
        if old:
            if old.get("gtex") is not None:
                g["gtex"] = old["gtex"]
            if old.get("gtis"):
                g["gtis"] = old["gtis"]
            if old.get("top"):
                g["top"] = old["top"]
            if old.get("bc"):
                g["bc"] = old["bc"]
            if old.get("ribo"):
                g["ribo"] = old["ribo"]
        # Strip empty keys to keep gzip tiny
        for k in ("te_sub", "te_cls", "poly_te", "ccre", "tfbs"):
            if not g.get(k):
                g.pop(k, None)

    for m in mirnas:
        for k in ("te_sub", "te_cls", "poly_te", "ccre", "tfbs"):
            if not m.get(k):
                m.pop(k, None)

    # Filter lncRNAs for browser speed: keep ALL lncRNAs that either
    # (a) overlap a TE exon, OR (b) overlap a polymorphic TE, OR (c) are in noncoding_1992 (TCGA/GTEx), OR (d) have an HGNC-named symbol (not ENSG/AC/AL/AP/FP/BX clone)
    # Wait: let's check how many total lncRNAs that is vs all 20,310!
    kept_lnc = [
        g for g in lncrnas
        if g.get("te_nx", 0) > 0
        or g.get("poly_te")
        or g["ensg"] in nc_by_ensg
        or (not g["sym"].startswith(("ENSG", "AC0", "AC1", "AL0", "AL1", "AL3", "AL5", "AP0")))
    ]
    print(f"[lncRNAs] Keeping {len(kept_lnc)} / {len(lncrnas)} (TE-exon: {sum(1 for g in kept_lnc if g.get('te_nx',0)>0)}, poly-TE: {sum(1 for g in kept_lnc if g.get('poly_te'))})")

    # Deduplicate HGSVC3 LINE-1s that are already within 100 bp of an existing te_loci LINE-1?
    # Better: keep ALL HGSVC3 Alu + SVA + HGSVC3 non-ref/ref-poly L1/HERVK clearly tagged as HGSVC3 MEIs,
    # excluding only exact duplicates if needed — actually HGSVC3 Alu & SVA are 100% net-new (0 Alu/SVA in te_loci!),
    # and HGSVC3 L1 adds non-ref L1HS insertions absent from GRCh38!
    # Keep Alu + SVA + non-ref L1 + non-ref HERVK from HGSVC3 (avoid duplicating GRCh38 fixed L1s already in te_loci)
    mei_out = [m for m in meis if m["cls"] in ("Alu", "SVA") or m["src"] == "NONREF"]
    print(f"[MEIs out] {len(mei_out)} total ({collections.Counter(m['cls'] for m in mei_out)})")

    # Save new + updated datasets
    dump_json_gz(f"{DATA_DIR}/mei_alu_sva.json.gz", mei_out)
    dump_json_gz(f"{DATA_DIR}/mirnas_1918.json.gz", mirnas)
    dump_json_gz(f"{DATA_DIR}/lncrna_te_exons.json.gz", kept_lnc)

    # Save enriched existing datasets
    dump_json(f"{DATA_DIR}/hml2_322.json", hml2)
    dump_json_gz(f"{DATA_DIR}/te_loci.json.gz", te_loci)
    dump_json(f"{DATA_DIR}/sololtr_217.json", sololtr)
    dump_json_gz(f"{DATA_DIR}/ncorfs.json.gz", ncorfs)

    for fn in ["mei_alu_sva.json.gz", "mirnas_1918.json.gz", "lncrna_te_exons.json.gz", "hml2_322.json", "te_loci.json.gz", "sololtr_217.json", "ncorfs.json.gz"]:
        sz = os.path.getsize(f"{DATA_DIR}/{fn}") / 1024.0
        print(f"  wrote {fn:28s}: {sz:7.1f} KB")
    print(f"ALL DONE in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
