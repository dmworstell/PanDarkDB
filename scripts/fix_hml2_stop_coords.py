#!/usr/bin/env python3
"""
Surgically recompute HML-2 nonsense stop-codon coordinates and Type 1 canonical ORF
lengths in docs/data/hap_diversity.json.gz by projecting each KCON-coordinate MSA onto
ungapped KCON columns (9,472 bp) and using the corrected Rec exon-2 boundary (8410..8467).

Commit 0f996e7 sliced raw MSA columns without dropping KCON gap columns; 92 of 99 MSAs
contain gap columns in KCON, which shifted 108 stop-codon calls off-frame and hid stops
such as HML-2 5q33.3 pol W831*.
"""
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HAP_DIV_PATH = ROOT / "docs" / "data" / "hap_diversity.json.gz"
PROJ = Path("/Users/Daniel/Documents/HML-2 manuscript work/project")
KCON_MSA_DIR = PROJ / "data"
EXTRA_MSAS = {
    "HML-2_Xq28a": PROJ / "results" / "dating_v1_pilots" / "connected_biology_0f149bb" / "Xq28a_carrier_kcon.aln.fa.kcon_coordinate_msa.fa",
}
HML2_ORF_TSV = PROJ / "inputs" / "orf_analysis" / "current_v3r1" / "combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz"

CODON_TBL = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

CANON_T2 = {"gag": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
CANON_T1 = {"gag": 666, "pro": 334, "pol": 874, "env": 581, "rec": 105, "np9": 74}

KCON_T2 = {
    "gag": [(1111, 3112)],
    "pro": [(2913, 3918)],
    "pol": [(3878, 6749)],
    "env": [(6450, 8550)],
    "rec": [(6450, 6711), (8410, 8467)],
    "np9": [(6450, 6494), (8410, 8591)],
}
KCON_T1 = {
    **KCON_T2,
    "pol": [(3878, 6501)],
    "env": [(6804, 8550)],
}


def read_fa(path: Path):
    recs, hdr, chunks = [], None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(chunks).upper()))
                hdr, chunks = line[1:], []
            else:
                chunks.append(line)
        if hdr is not None:
            recs.append((hdr, "".join(chunks).upper()))
    return recs


def load_nonsense_ids():
    out = defaultdict(set)
    if not HML2_ORF_TSV.exists():
        return out
    with gzip.open(HML2_ORF_TSV, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            loc = row.get("Locus") or ""
            sid = row.get("ID") or ""
            id_full = row.get("ID_Full") or ""
            for g in ("gag", "pro", "pol", "env", "rec", "np9"):
                if row.get(g) == "Nonsense":
                    if id_full:
                        out[(loc, g)].add(id_full)
                    if sid:
                        out[(loc, g)].add(sid)
    return out


def match_nonsense_haps(hdr_seqs, ns_ids):
    if not ns_ids:
        return []
    matched = []
    for hdr, seq in hdr_seqs:
        tok0 = hdr.split()[0]
        tok_prefix = tok0.split("#")[0]
        if tok0 in ns_ids or tok_prefix in ns_ids or any(t in ns_ids for t in tok0.split("|")):
            matched.append((hdr, seq))
    return matched


def main():
    with gzip.open(HAP_DIV_PATH, "rt", encoding="utf-8") as fh:
        hd = json.load(fh)

    msa_by_loc = {}
    for mp in sorted(KCON_MSA_DIR.glob("*.kcon_coordinate_msa.fa")):
        raw = mp.name.split("_carrier_kcon")[0]
        msa_by_loc[f"HML-2_{raw}"] = mp
        msa_by_loc.setdefault(f"HML-2_{raw.replace('_hg38', '')}", mp)
    for loc, mp in EXTRA_MSAS.items():
        if mp.exists():
            msa_by_loc.setdefault(loc, mp)

    ns_ids_map = load_nonsense_ids()

    changed = 0
    newly_resolved = 0
    cleared = 0
    canon_updated = 0
    same = 0
    still_missing = []

    for loc, entry in sorted(hd["hml2"].items()):
        if not isinstance(entry, dict):
            continue
        pt = entry.get("pt") or "Type 2"
        dis = entry.get("dis") or {}
        canon_tbl = CANON_T1 if pt == "Type 1" else CANON_T2
        span_tbl = KCON_T1 if pt == "Type 1" else KCON_T2

        for g, d in dis.items():
            if g in canon_tbl and d.get("canon") != canon_tbl[g]:
                d["canon"] = canon_tbl[g]
                canon_updated += 1

        need_g = [g for g, d in dis.items() if (d.get("stop") or 0) > 0]
        if not need_g:
            continue
        mp = msa_by_loc.get(loc)
        if not mp:
            for g in need_g:
                still_missing.append((loc, g, dis[g].get("stop"), "no_msa"))
            continue

        recs = read_fa(mp)
        if len(recs) < 2:
            continue
        ref_raw = recs[0][1]
        keep = [i for i, ch in enumerate(ref_raw) if ch != "-"]
        if len(keep) != 9472:
            for g in need_g:
                still_missing.append((loc, g, dis[g].get("stop"), f"bad_kcon_len_{len(keep)}"))
            continue
        uref = "".join(ref_raw[i] for i in keep)
        all_hdr_raw = [(hdr, seq) for hdr, seq in recs[1:] if "KCON" not in hdr.upper()]
        proj_cache = {}

        def get_proj(seq):
            sid = id(seq)
            val = proj_cache.get(sid)
            if val is None:
                val = "".join(seq[i] for i in keep)
                proj_cache[sid] = val
            return val

        for g in need_g:
            d = dis[g]
            old_lbl = d.get("stop_lbl")
            spans = span_tbl[g]
            rd = "".join(uref[a:b] for a, b in spans)
            ra = [CODON_TBL.get(rd[i:i+3], "X") for i in range(0, len(rd) - 2, 3)]

            # Prefer haplotypes actually called Nonsense in the TSV when header matches
            ns_pool = match_nonsense_haps(all_hdr_raw, ns_ids_map.get((loc, g)))
            pools = [ns_pool, all_hdr_raw] if ns_pool else [all_hdr_raw]

            found = None
            for pool in pools:
                stops = Counter()
                for _, rseq in pool:
                    useq = get_proj(rseq)
                    dna = "".join(useq[a:b] for a, b in spans)
                    for k, ref_res in enumerate(ra):
                        if ref_res in ("*", "X"):
                            continue
                        cod = dna[3*k:3*k+3]
                        if len(cod) == 3 and CODON_TBL.get(cod) == "*":
                            stops[(k + 1, f"{ref_res}{k+1}*")] += 1
                            break
                if stops:
                    found = stops.most_common(1)[0][0]
                    break

            if found is None:
                # Fallback for insertion-induced stops (keep insertions relative to KCON)
                for pool in pools:
                    raw_stops = Counter()
                    for _, rseq in pool:
                        sdna = "".join(rseq[keep[a]:keep[b - 1] + 1] for a, b in spans if b > a).replace("-", "")
                        for k in range(len(sdna) // 3):
                            if CODON_TBL.get(sdna[3*k:3*k+3]) == "*":
                                if k + 1 < canon_tbl[g]:
                                    raw_stops[(k + 1, f"Stop@{k+1} (ins)")] += 1
                                break
                    if raw_stops:
                        found = raw_stops.most_common(1)[0][0]
                        break

            if found is not None:
                s_aa, s_lbl = found
                d["stop_aa"] = s_aa
                d["stop_lbl"] = s_lbl
                if not d.get("pos") or (d.get("stop", 0) > d.get("fs", 0) and (d["pos"].startswith("FS@") or d["pos"] == old_lbl)) or d.get("pos") == old_lbl:
                    d["pos"] = s_lbl
                if not old_lbl:
                    newly_resolved += 1
                elif old_lbl == s_lbl:
                    same += 1
                else:
                    changed += 1
            else:
                if old_lbl:
                    if d.get("pos") == old_lbl:
                        d.pop("pos", None)
                    d.pop("stop_aa", None)
                    d.pop("stop_lbl", None)
                    cleared += 1
                still_missing.append((loc, g, d.get("stop"), "no_stop"))

    # Also preserve exact UNKNOWN_TECHNICAL observation_state_reason codes for physical loci with unk > 0
    if HML2_ORF_TSV.exists():
        unk_by_loc = defaultdict(set)
        with gzip.open(HML2_ORF_TSV, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("observation_state") == "UNKNOWN_TECHNICAL" or row.get("presence_call") == "technical_missing":
                    unk_by_loc[row.get("Locus") or ""].add(row.get("observation_state_reason") or "UNKNOWN_TECHNICAL")
        with open(ROOT / "docs" / "data" / "hml2_322.json", encoding="utf-8") as fh:
            hml2_rows = json.load(fh)
        hd["unk_r"] = {
            x["loc"]: sorted(unk_by_loc[x["loc"]]) if unk_by_loc.get(x["loc"]) else ["UNRESOLVED_IN_TABLE_S5"]
            for x in hml2_rows
            if x.get("cnv") and x["cnv"].get("scope") == "physical_locus" and (x["cnv"].get("unk") or 0) > 0 and x.get("loc")
        }
        ins_ctr = defaultdict(Counter)
        with gzip.open(HML2_ORF_TSV, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                loc = row.get("Locus") or ""
                for g in ("gag", "pro", "pol", "env", "rec", "np9"):
                    if row.get(g) == "Insertion":
                        toks = re.findall(r"(\d+)ins([^\s,;]+)", row.get(f"missense_{g}") or "")
                        if not toks:
                            continue
                        def _sc(t):
                            pos, val = int(t[0]), t[1]
                            mb = re.match(r"~?(\d+)bp$", val)
                            if mb:
                                nb = int(mb.group(1))
                                return (1 if nb % 3 != 0 else 0, nb, -pos)
                            ma = re.match(r"(\d+)aa$", val)
                            return (0, int(ma.group(1)) * 3, -pos) if ma else (0, len(val) * 3, -pos)
                        pos, val = max(toks, key=_sc)
                        pos = int(pos)
                        ins_ctr[(loc, g)][(pos, f"Ins@{pos}", f"({val})" if len(val) <= 6 else f"({len(val)}aa)")] += 1
        for loc, entry in hd["hml2"].items():
            if not isinstance(entry, dict):
                continue
            for g, d in (entry.get("dis") or {}).items():
                if (d.get("ins") or 0) > 0 and ins_ctr.get((loc, g)):
                    pos, lbl, detail = ins_ctr[(loc, g)].most_common(1)[0][0]
                    d["ins_aa"], d["ins_lbl"], d["ins_detail"] = pos, lbl, detail
                    if d["ins"] >= max(d.get("fs", 0), d.get("stop", 0), d.get("del", 0), d.get("start", 0)):
                        d["pos"] = lbl

    with gzip.open(HAP_DIV_PATH, "wt", encoding="utf-8") as fh:
        json.dump(hd, fh, separators=(",", ":"))

    print(f"Updated {HAP_DIV_PATH}")
    print(f"  canon updated (Type 1 pol/env): {canon_updated}")
    print(f"  same: {same}, changed: {changed}, newly_resolved: {newly_resolved}, cleared: {cleared}")
    print(f"  still_missing ({len(still_missing)}): {still_missing}")
    print("  HML-2_5q33.3:", json.dumps(hd["hml2"]["HML-2_5q33.3"]["dis"]))
    print("  HML-2_1q22:", json.dumps(hd["hml2"]["HML-2_1q22"]["dis"]))
    print("  HML-2_Xq28a:", json.dumps(hd["hml2"]["HML-2_Xq28a"]["dis"]))


if __name__ == "__main__":
    main()
