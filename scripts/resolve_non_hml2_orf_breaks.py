#!/usr/bin/env python3
"""
Resolve exact nucleotide-level ORF disruption / restoration mechanisms
(premature stop codons, frameshift indels, start-codon gains/losses, large indels)
for all polymorphic non-HML-2 HERV, Metaviridae, and LINE-1 coding ORFs
using GRCh38 DNA (UCSC API) and the HPRC Release 2 minigraph-cactus wave VCF (tabix).

Also corrects sex-chromosome haplotype denominators (chrX=562, chrY=192 vs. autosomes=754)
in PanDarkDB/docs/data/te_orfs_16013.json.gz and embeds compact break annotations (`brk`)
on every resolved ORF record.
"""
from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, "/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv")
from pan_herv.orf.orf_caller import find_orfs, reverse_complement, translate_dna

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA_DIR = ROOT / "PanDarkDB/docs/data"
CACHE_DIR = ROOT / "PanDarkDB/scripts/.cache_non_hml2"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
DNA_CACHE = CACHE_DIR / "ucsc_dna_cache.json.gz"
VCF_CACHE = CACHE_DIR / "hprc_v2_vcf_cache.json.gz"
OUT_MAP = CACHE_DIR / "resolved_non_hml2_breaks.json"

HPRC_VCF_URL = (
    "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/"
    "release2/minigraph-cactus/hprc-v2.0-mc-grch38.wave.vcf.gz"
)

CHROM_ORDER = {f"chr{i}": i for i in range(1, 23)}
CHROM_ORDER.update({"chrX": 23, "chrY": 24, "chrM": 25})


def load_gz_json(path: Path):
    if not path.exists():
        return {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def save_gz_json(path: Path, obj):
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"))


def fetch_ensembl_dna_batch(batch: list[tuple[str, str, int, int]]) -> dict[str, str]:
    """Fetch up to 50 GRCh38 DNA sequences in a single Ensembl REST POST request."""
    # Ensembl 1-based inclusive coords: chrom_no_chr:start..end:1
    out: dict[str, str] = {}
    regions = []
    idx_to_key = []
    for key, chrom, s0, e0 in batch:
        c_ens = chrom[3:] if chrom.startswith("chr") else chrom
        if c_ens == "M":
            c_ens = "MT"
        regions.append(f"{c_ens}:{s0 + 1}..{e0}:1")
        idx_to_key.append((key, chrom, s0, e0))

    body = json.dumps({"regions": regions}).encode("utf-8")
    req = urllib.request.Request(
        "https://rest.ensembl.org/sequence/region/human",
        data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                rows = json.loads(resp.read().decode("utf-8"))
                if isinstance(rows, list) and len(rows) == len(idx_to_key):
                    for (key, _, _, _), row in zip(idx_to_key, rows):
                        seq = str(row.get("seq", "")).upper()
                        if seq:
                            out[key] = seq
                    return out
        except Exception:
            time.sleep(0.8 * (attempt + 1))

    # Fallback to UCSC single requests for any failed batch
    for key, chrom, s0, e0 in batch:
        if key in out:
            continue
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={s0};end={e0}"
        try:
            with urllib.request.urlopen(url, timeout=15) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                seq = str(data.get("dna", "")).upper()
                if seq:
                    out[key] = seq
        except Exception:
            pass
    return out


def fetch_vcf_for_chrom(chrom: str, intervals: list[tuple[str, int, int]]) -> dict[str, list]:
    """Run `tabix -R` for a chunk of intervals on one chromosome (clean timeout + retry)."""
    if not intervals:
        return {}
    sorted_iv = sorted(intervals, key=lambda x: (x[1], x[2]))
    merged: list[list[int]] = []
    for _, s0, e0 in sorted_iv:
        if not merged or s0 > merged[-1][1] + 50:
            merged.append([s0, e0])
        else:
            merged[-1][1] = max(merged[-1][1], e0)

    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
        for s0, e0 in merged:
            tf.write(f"{chrom}\t{s0}\t{e0}\n")
        bed_path = tf.name

    raw_lines: list[str] = []
    ok = False
    try:
        for attempt in range(3):
            try:
                out = subprocess.check_output(
                    ["tabix", "-R", bed_path, HPRC_VCF_URL],
                    cwd=str(ROOT),
                    text=True,
                    timeout=55,
                    stderr=subprocess.DEVNULL,
                )
                raw_lines = out.splitlines()
                ok = True
                break
            except Exception as exc:
                if attempt == 2:
                    print(f"  [WARN] tabix chunk failed for {chrom} ({len(intervals)} loci): {exc}", flush=True)
                else:
                    time.sleep(1.0 * (attempt + 1))
    finally:
        try:
            os.unlink(bed_path)
        except OSError:
            pass

    if not ok:
        return {}

    parsed_vars = []
    for line in raw_lines:
        cols = line.split("\t")
        if len(cols) < 8:
            continue
        pos = int(cols[1])
        ref = cols[3].upper()
        alts = cols[4].upper().split(",")
        info_str = cols[7]
        af_str = ""
        for part in info_str.split(";"):
            if part.startswith("AF="):
                af_str = part[3:]
                break
        af_parts = af_str.split(",") if af_str else []
        for ai, alt in enumerate(alts):
            if not alt or alt == "*" or "<" in alt:
                continue
            try:
                af = float(af_parts[ai]) if ai < len(af_parts) else 0.0
            except ValueError:
                af = 0.0
            if af >= 0.004:
                parsed_vars.append((pos, ref, alt, round(af, 5)))

    # Map parsed variants back to each locus key
    by_key: dict[str, list] = {k: [] for k, _, _ in intervals}
    if not parsed_vars:
        return by_key
    parsed_vars.sort(key=lambda v: v[0])
    import bisect
    positions = [v[0] for v in parsed_vars]
    for key, s0, e0 in intervals:
        lo = bisect.bisect_left(positions, s0 + 1)
        hi = bisect.bisect_right(positions, e0)
        by_key[key] = parsed_vars[lo:hi]
    return by_key


def apply_single_var(seq: str, s0: int, pos: int, ref: str, alt: str) -> str | None:
    off = pos - 1 - s0
    if off < 0 or off + len(ref) > len(seq):
        return None
    if seq[off : off + len(ref)] != ref:
        return None
    return seq[:off] + alt + seq[off + len(ref) :]


def apply_multi_vars(seq: str, s0: int, vars_list: list[tuple[int, str, str, float]]):
    """Apply non-overlapping variants from highest coordinate to lowest.
    Returns (mutated_seq, applied_vars_sorted_asc)."""
    # Prefer variants closest to target (caller orders priority), deduplicate overlapping spans
    chosen = []
    occupied: list[tuple[int, int]] = []
    for pos, ref, alt, af in vars_list:
        off = pos - 1 - s0
        end = off + len(ref)
        if off < 0 or end > len(seq):
            continue
        if seq[off:end] != ref:
            continue
        if any(not (end <= a or off >= b) for a, b in occupied):
            continue
        occupied.append((off, end))
        chosen.append((pos, ref, alt, af))
    mut = seq
    for pos, ref, alt, _ in sorted(chosen, key=lambda x: -x[0]):
        off = pos - 1 - s0
        mut = mut[:off] + alt + mut[off + len(ref) :]
    chosen.sort(key=lambda x: x[0])
    return mut, chosen


def classify_causal_variant(
    chrom: str,
    st: str,
    s0: int,
    ref_seq: str,
    alt_seq: str,
    pos: int,
    ref: str,
    alt: str,
    af: float,
    orf_obj,
    mode: str,
    direction: str,
    ref_aa_orig: int,
    pos_in_alt: int | None = None,
):
    """Classify a single variant inside an intact ORF (`orf_obj`).
    - direction='restored': `orf_obj` is on `alt_seq` (intact ALT ORF), `ref_seq` is disrupted.
    - direction='lost': `orf_obj` is on `ref_seq` (intact REF ORF), `alt_seq` is disrupted.
    """
    delta = len(alt) - len(ref)
    v_s = (pos_in_alt if pos_in_alt is not None else (pos - 1 - s0))
    v_e = v_s + (len(alt) if direction == "restored" else len(ref))
    if v_e <= orf_obj.start_nt or v_s >= orf_obj.end_nt:
        return None

    if st == "+":
        rel_nt = max(0, v_s - orf_obj.start_nt)
    else:
        rel_nt = max(0, orf_obj.end_nt - v_e)
    aa_pos = max(1, min(orf_obj.aa_len, (rel_nt // 3) + 1))

    var_str = f"{chrom}:{pos} {ref[:10]}>{alt[:10]}"
    if len(ref) > 10 or len(alt) > 10:
        var_str = f"{chrom}:{pos} ({len(ref)}bp>{len(alt)}bp)"

    if abs(delta) >= 30:
        kind = "del" if ((delta < 0 and direction == "lost") or (delta > 0 and direction == "restored")) else "ins"
        aa_d = max(1, abs(delta) // 3)
        return {
            "m": kind,
            "p": aa_pos,
            "o": orf_obj.aa_len,
            "l": f"{'Del' if kind == 'del' else 'Ins'} {aa_d}aa@{aa_pos}",
            "v": var_str,
            "d": direction,
            "af": round(af, 4),
        }

    if delta % 3 != 0:
        bp_tag = f"{'+' if delta > 0 else ''}{delta}bp"
        return {
            "m": "fs",
            "p": aa_pos,
            "o": orf_obj.aa_len,
            "l": f"FS@{aa_pos}",
            "v": f"{var_str} ({bp_tag})",
            "d": direction,
            "af": round(af, 4),
        }

    if delta == 0:
        codon_idx = aa_pos - 1
        if st == "+":
            c_start = orf_obj.start_nt + codon_idx * 3
            if direction == "restored":
                # Reconstruct exact codon before reverting this single SNP in alt_seq
                c_alt = alt_seq[c_start : c_start + 3]
                local_off = v_s - c_start
                if 0 <= local_off < 3 and local_off + len(ref) <= 3:
                    c_ref = c_alt[:local_off] + ref + c_alt[local_off + len(ref) :]
                else:
                    c_ref = ref_seq[c_start : c_start + 3]
            else:
                c_ref = ref_seq[c_start : c_start + 3]
                c_alt = alt_seq[c_start : c_start + 3]
        else:
            c_end = orf_obj.end_nt - codon_idx * 3
            c_start = c_end - 3
            if direction == "restored":
                c_alt_fwd = alt_seq[c_start:c_end]
                local_off = v_s - c_start
                if 0 <= local_off < 3 and local_off + len(ref) <= 3:
                    c_ref_fwd = c_alt_fwd[:local_off] + ref + c_alt_fwd[local_off + len(ref) :]
                else:
                    c_ref_fwd = ref_seq[c_start:c_end]
                c_ref = reverse_complement(c_ref_fwd)
                c_alt = reverse_complement(c_alt_fwd)
            else:
                c_ref = reverse_complement(ref_seq[c_start:c_end])
                c_alt = reverse_complement(alt_seq[c_start:c_end])

        aa_ref = translate_dna(c_ref)
        aa_alt = translate_dna(c_alt)
        if direction == "restored":
            if aa_ref == "*" and aa_alt != "*":
                # Distinguish real premature stop in GRCh38 from short C-terminal stop-loss readthrough
                is_short_ext = ref_aa_orig > 0 and (orf_obj.aa_len - ref_aa_orig) < 25 and abs(aa_pos - (ref_aa_orig + 1)) <= 2
                if is_short_ext:
                    return {
                        "m": "stop_ext",
                        "p": aa_pos,
                        "o": orf_obj.aa_len,
                        "l": f"*{aa_pos}{aa_alt} ext",
                        "v": var_str,
                        "d": direction,
                        "af": round(af, 4),
                    }
                return {
                    "m": "stop",
                    "p": aa_pos,
                    "o": orf_obj.aa_len,
                    "l": f"{aa_alt}{aa_pos}*",
                    "v": var_str,
                    "d": direction,
                    "af": round(af, 4),
                }
            if aa_pos == 1 and aa_alt == "M" and aa_ref != "M":
                return {
                    "m": "start",
                    "p": 1,
                    "o": orf_obj.aa_len,
                    "l": f"Start ({aa_ref}1M)",
                    "v": var_str,
                    "d": direction,
                    "af": round(af, 4),
                }
        else:
            if aa_alt == "*" and aa_ref != "*":
                return {
                    "m": "stop",
                    "p": aa_pos,
                    "o": orf_obj.aa_len,
                    "l": f"{aa_ref}{aa_pos}*",
                    "v": var_str,
                    "d": direction,
                    "af": round(af, 4),
                }
            if aa_pos == 1 and aa_ref == "M" and aa_alt != "M":
                return {
                    "m": "start_loss",
                    "p": 1,
                    "o": orf_obj.aa_len,
                    "l": f"M1{aa_alt}",
                    "v": var_str,
                    "d": direction,
                    "af": round(af, 4),
                }
    return None


def resolve_one_orf(
    chrom: str,
    s0: int,
    dna: str,
    variants: list,
    st: str,
    ref_aa: int,
    mod_aa: int,
    max_aa: int,
    is_restored: bool,
    target_af: float,
):
    if not dna or not variants:
        return None
    strands = (st,) if st in ("+", "-") else ("+", "-")
    min_aa = max(55, min([x for x in (ref_aa, mod_aa, max_aa) if x and x > 0] or [90]) - 25)
    # Sort variants closest to expected AF
    v_sorted = sorted(variants, key=lambda v: abs(v[3] - target_af))

    if is_restored:
        targets = [x for x in (max_aa, mod_aa) if x and x > (ref_aa or 0) + 5]
        if not targets:
            targets = [x for x in (max_aa, mod_aa) if x and x > 0]
        if not targets:
            return None

        for mode in ("met_to_stop", "stop_to_stop"):
            ref_orfs = find_orfs(dna, mode=mode, min_aa_len=min_aa, strands=strands)
            ref_lens = {x.aa_len for x in ref_orfs}
            if all(any(abs(rl - tgt) <= 2 for rl in ref_lens) for tgt in targets):
                continue

            # Pass 1: Single variant test
            for pos, ref, alt, af in v_sorted:
                alt_dna = apply_single_var(dna, s0, pos, ref, alt)
                if not alt_dna:
                    continue
                for ao in find_orfs(alt_dna, mode=mode, min_aa_len=max(min_aa, min(targets) - 5), strands=strands):
                    if any(abs(ao.aa_len - tgt) <= 3 for tgt in targets):
                        res = classify_causal_variant(
                            chrom, ao.strand, s0, dna, alt_dna, pos, ref, alt, af, ao, mode, "restored", ref_aa
                        )
                        if res:
                            return res

            # Pass 2: Multi-variant haplotype reconstruction + leave-one-out causal dissection
            for band_lo, band_hi in (
                (max(0.02, target_af - 0.30), min(1.0, target_af + 0.30)),
                (0.15, 1.0),
                (0.03, 1.0),
            ):
                cand_vars = [v for v in v_sorted if band_lo <= v[3] <= band_hi]
                if len(cand_vars) < 2:
                    continue
                hap_dna, applied = apply_multi_vars(dna, s0, cand_vars)
                hap_orfs = find_orfs(hap_dna, mode=mode, min_aa_len=max(min_aa, min(targets) - 5), strands=strands)
                matched_ao = next((ao for ao in hap_orfs if any(abs(ao.aa_len - tgt) <= 3 for tgt in targets)), None)
                if not matched_ao:
                    continue

                # Compute shifted coordinates of each applied variant in hap_dna
                shift = 0
                shifted = []
                for pos, ref, alt, af in applied:
                    off_alt = (pos - 1 - s0) + shift
                    shifted.append((pos, ref, alt, af, off_alt))
                    shift += len(alt) - len(ref)

                # Leave-one-out: revert each variant overlapping matched_ao back to GRCh38
                causal_hits = []
                for idx_v, (pos, ref, alt, af, off_alt) in enumerate(shifted):
                    if off_alt + len(alt) <= matched_ao.start_nt or off_alt >= matched_ao.end_nt:
                        continue
                    loo_dna = hap_dna[:off_alt] + ref + hap_dna[off_alt + len(alt) :]
                    loo_orfs = find_orfs(loo_dna, mode=mode, min_aa_len=max(min_aa, matched_ao.aa_len - 10), strands=(matched_ao.strand,))
                    still_long = any(abs(o.aa_len - matched_ao.aa_len) <= 4 for o in loo_orfs)
                    if not still_long:
                        res = classify_causal_variant(
                            chrom, matched_ao.strand, s0, dna, hap_dna, pos, ref, alt, af, matched_ao, mode, "restored", ref_aa, pos_in_alt=off_alt
                        )
                        if res:
                            causal_hits.append(res)
                if causal_hits:
                    # Pick earliest / primary causal site, and summarize if multiple
                    causal_hits.sort(key=lambda h: (0 if h["m"] in ("stop", "fs") else 1, h["p"]))
                    best = dict(causal_hits[0])
                    if len(causal_hits) > 1:
                        best["l"] = " + ".join(h["l"] for h in causal_hits[:2])
                        best["n_sites"] = len(causal_hits)
                    return best
    else:
        if not ref_aa or ref_aa < 60:
            return None
        for mode in ("met_to_stop", "stop_to_stop"):
            ref_orfs = [x for x in find_orfs(dna, mode=mode, min_aa_len=max(55, ref_aa - 5), strands=strands) if abs(x.aa_len - ref_aa) <= 3]
            if not ref_orfs:
                continue
            ro = ref_orfs[0]
            for pos, ref, alt, af in v_sorted:
                alt_dna = apply_single_var(dna, s0, pos, ref, alt)
                if not alt_dna:
                    continue
                res = classify_causal_variant(chrom, ro.strand, s0, dna, alt_dna, pos, ref, alt, af, ro, mode, "lost", ref_aa)
                if not res:
                    continue
                alt_orfs = find_orfs(alt_dna, mode=mode, min_aa_len=max(55, int(ro.aa_len * 0.88)), strands=(ro.strand,))
                still_full = any(abs(ao.aa_len - ro.aa_len) <= 4 and abs(ao.start_nt - ro.start_nt) < 25 for ao in alt_orfs)
                if not still_full:
                    return res
    return None


def main():
    t_start = time.time()
    pt = load_gz_json(DATA_DIR / "poly_traits.json.gz")
    orfs = load_gz_json(DATA_DIR / "te_orfs_16013.json.gz")
    loci = load_gz_json(DATA_DIR / "te_loci.json.gz")

    orf_by_key = {(o["lid"], o["ft"]): o for o in orfs}
    loc_nh = {l["id"]: int(l.get("nh") or 0) for l in loci}
    pt_nh = {}
    for t in pt:
        if t.get("nh"):
            pt_nh[t["lid"]] = max(pt_nh.get(t["lid"], 0), int(t["nh"]))

    # 1. Collect all target non-HML-2 coding traits from poly_traits + high-count restored/lost HERV ORFs
    targets = []
    seen = set()
    coding_cats = {
        "HERV_ORF_RESTORED",
        "HERV_ORF_POLYMORPHIC_LOSS",
        "METAVIRIDAE_CODING_POLY",
        "LINE1_ORF_RESTORED",
        "LINE1_INTACT_POLY",
    }
    for t in pt:
        if t["cat"] not in coding_cats:
            continue
        if t.get("sub") == "HML-2" or t.get("fam") == "HML-2":
            continue
        lid = t["lid"]
        ft = t["ft"]
        if ft == "L1_ORF1p_ORF2p_both_intact":
            # Resolve BOTH orf1p and orf2p for dual-intact L1 traits!
            for sub_ft in ("orf1p", "orf2p"):
                o = orf_by_key.get((lid, sub_ft))
                if o and (lid, sub_ft) not in seen:
                    seen.add((lid, sub_ft))
                    is_res = (o.get("n_res") or 0) > (o.get("n_lost") or 0) and (o.get("max_aa") or 0) > (o.get("ref_aa") or 0) + 5
                    nh_use = pt_nh.get(lid) or (562 if t["c"] == "chrX" else (192 if t["c"] == "chrY" else 754))
                    taf = (o["n_res"] / nh_use) if is_res else max(0.01, 1.0 - (o.get("n_int", 0) / nh_use))
                    targets.append((lid, sub_ft, t["c"], int(t["s"]), int(t["e"]), t.get("st") or o.get("st") or "+", is_res, taf, True))
            continue
        if (lid, ft) in seen:
            continue
        o = orf_by_key.get((lid, ft))
        if not o:
            continue
        seen.add((lid, ft))
        is_l1 = "LINE1" in t["cat"]
        is_res = "RESTORED" in t["cat"]
        af_val = float(t.get("af") or 0.0)
        taf = af_val if is_res else max(0.01, 1.0 - af_val)
        targets.append((lid, ft, t["c"], int(t["s"]), int(t["e"]), t.get("st") or o.get("st") or "+", is_res, taf, is_l1))

    # Also include non-HML-2 HERV/Metaviridae ORFs with n_res >= 10 or n_lost >= 10 outside poly_traits
    for o in orfs:
        if o.get("fam") in ("LINE-1", "HML-2") or o.get("sub") == "HML-2":
            continue
        lid, ft = o["lid"], o["ft"]
        if (lid, ft) in seen:
            continue
        nr, nl = int(o.get("n_res") or 0), int(o.get("n_lost") or 0)
        if nr >= 10 or nl >= 10:
            seen.add((lid, ft))
            nh_use = pt_nh.get(lid) or loc_nh.get(lid) or (562 if o["c"] == "chrX" else (192 if o["c"] == "chrY" else 754))
            is_res = nr >= nl and (o.get("max_aa") or 0) > (o.get("ref_aa") or 0) + 5
            taf = (nr / nh_use) if is_res else max(0.01, nl / nh_use)
            targets.append((lid, ft, o["c"], int(o["s"]), int(o["e"]), o.get("st") or "+", is_res, taf, False))

    print(f"Target non-HML-2 coding ORFs to resolve: {len(targets)}", flush=True)

    # 2. Build unique locus genomic windows
    locus_windows: dict[str, tuple[str, int, int]] = {}
    for lid, ft, chrom, s, e, st, is_res, taf, is_l1 in targets:
        if not chrom.startswith("chr") or s <= 0:
            continue
        pad = 1500 if is_l1 else 2500
        s0 = max(0, s - pad)
        e0 = e + pad
        if lid not in locus_windows:
            locus_windows[lid] = (chrom, s0, e0)
        else:
            oc, os0, oe0 = locus_windows[lid]
            locus_windows[lid] = (oc, min(os0, s0), max(oe0, e0))

    print(f"Unique loci to fetch DNA + HPRC v2 VCF: {len(locus_windows)}", flush=True)

    # 3. Fetch GRCh38 DNA in batches of 45 via Ensembl REST POST (with cache)
    dna_cache = load_gz_json(DNA_CACHE)
    missing_dna = [(k, v[0], v[1], v[2]) for k, v in locus_windows.items() if k not in dna_cache or not dna_cache[k]]
    if missing_dna:
        batches = [missing_dna[i : i + 45] for i in range(0, len(missing_dna), 45)]
        print(f"Fetching GRCh38 DNA for {len(missing_dna)} loci in {len(batches)} Ensembl REST batches...", flush=True)
        t0 = time.time()
        done_b = 0
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = [ex.submit(fetch_ensembl_dna_batch, b) for b in batches]
            for fut in as_completed(futs):
                dna_cache.update(fut.result())
                done_b += 1
                if done_b % 10 == 0 or done_b == len(batches):
                    print(f"  DNA batches done: {done_b}/{len(batches)} ({len(dna_cache)} cached, {time.time()-t0:.1f}s)", flush=True)
        save_gz_json(DNA_CACHE, dna_cache)

    # 4. Fetch HPRC v2 wave VCF via per-chromosome tabix -R (with cache)
    vcf_cache = load_gz_json(VCF_CACHE)
    missing_vcf_by_chr: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    for k, (c, s0, e0) in locus_windows.items():
        if k not in vcf_cache:
            missing_vcf_by_chr[c].append((k, s0, e0))

    if missing_vcf_by_chr:
        # Chunk each chromosome into 25-locus batches (sorted by coord) to avoid S3 libcurl drops
        chunks: list[tuple[str, list[tuple[str, int, int]]]] = []
        for c in sorted(missing_vcf_by_chr.keys(), key=lambda c: CHROM_ORDER.get(c, 99)):
            ivs = sorted(missing_vcf_by_chr[c], key=lambda x: x[1])
            for i in range(0, len(ivs), 25):
                chunks.append((c, ivs[i : i + 25]))
        n_miss = sum(len(v) for v in missing_vcf_by_chr.values())
        print(f"Fetching HPRC v2 wave VCF via tabix -R for {n_miss} loci in {len(chunks)} chunks (4 workers)...", flush=True)
        t0 = time.time()
        done_c = 0
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(fetch_vcf_for_chrom, c, ivs): (c, len(ivs)) for c, ivs in chunks}
            for fut in as_completed(futs):
                c, n_iv = futs[fut]
                res_map = fut.result()
                vcf_cache.update(res_map)
                done_c += 1
                if done_c % 10 == 0 or done_c == len(chunks):
                    save_gz_json(VCF_CACHE, vcf_cache)
                    print(f"  tabix chunks: {done_c}/{len(chunks)} ({len(vcf_cache)} loci cached, {time.time()-t0:.1f}s)", flush=True)
        save_gz_json(VCF_CACHE, vcf_cache)

    # 5. Resolve exact causal variants in parallel!
    print("Classifying causal ORF disruption / restoration mechanisms...", flush=True)
    resolved: dict[str, dict] = {}
    counts_by_mut = defaultdict(int)
    herv_ok, herv_tot = 0, 0
    l1_ok, l1_tot = 0, 0

    def worker(item):
        lid, ft, chrom, s, e, st, is_res, taf, is_l1 = item
        if lid not in locus_windows:
            return lid, ft, is_l1, None
        _, s0, _ = locus_windows[lid]
        dna = dna_cache.get(lid, "")
        vlist = vcf_cache.get(lid, [])
        o = orf_by_key.get((lid, ft), {})
        res = resolve_one_orf(
            chrom,
            s0,
            dna,
            vlist,
            st,
            int(o.get("ref_aa") or 0),
            int(o.get("mod_aa") or 0),
            int(o.get("max_aa") or 0),
            is_res,
            taf,
        )
        return lid, ft, is_l1, res

    with ThreadPoolExecutor(max_workers=10) as ex:
        for lid, ft, is_l1, res in ex.map(worker, targets):
            if is_l1:
                l1_tot += 1
            else:
                herv_tot += 1
            if res:
                resolved[f"{lid}::{ft}"] = res
                counts_by_mut[res["m"]] += 1
                if is_l1:
                    l1_ok += 1
                else:
                    herv_ok += 1

    print(
        f"Resolved {len(resolved)}/{len(targets)} ({100*len(resolved)/max(1,len(targets)):.1f}%) | "
        f"HERV/Meta: {herv_ok}/{herv_tot} ({100*herv_ok/max(1,herv_tot):.1f}%) | "
        f"LINE-1: {l1_ok}/{l1_tot} ({100*l1_ok/max(1,l1_tot):.1f}%)",
        flush=True,
    )
    print("Breakdown by mechanism:", dict(counts_by_mut), flush=True)
    OUT_MAP.write_text(json.dumps(resolved, indent=2))

    # 6. Embed `brk` + corrected `nh` / `freq` (for chrX/chrY) into te_orfs_16013.json.gz!
    n_brk_attached = 0
    n_sex_fixed = 0
    for o in orfs:
        lid = o["lid"]
        ft = o["ft"]
        chrom = o.get("c", "")
        # Use locus-level catalog denominator strictly without capping at 1.0 or substituting unrelated traits.
        n_int = int(o.get("n_int") or 0)
        nh = loc_nh.get(lid)
        for fk in ("nh_753", "nh_flag", "nh_note", "nh_src"):
            o.pop(fk, None)
        if chrom not in ("chrX", "chrY") and n_int == 754:
            o["nh"] = 754
            o["freq"] = 1.0
            o["nh_src"] = "panel_max_754"
        elif nh and nh > 0 and n_int <= nh:
            o["nh"] = nh
            o["freq"] = round(n_int / nh, 4)
            o["nh_src"] = "02_catalog_753"
            if chrom in ("chrX", "chrY"):
                n_sex_fixed += 1
        elif nh and n_int > nh:
            o["nh"] = None
            o["freq"] = None
            o["nh_753"] = nh
            o["nh_src"] = "withheld_hg002_split"
            o["nh_flag"] = "denom_mismatch_hg002_split"
            o["nh_note"] = (
                "Withheld: intact count exceeds the pre-split 753-haplotype catalog denominator "
                "(hg002v1 split mismatch); never cap at 1.0."
            )

        brk = resolved.get(f"{lid}::{ft}")
        if brk:
            o["brk"] = brk
            n_brk_attached += 1
        elif "brk" in o:
            del o["brk"]

    save_gz_json(DATA_DIR / "te_orfs_16013.json.gz", orfs)
    print(
        f"Updated te_orfs_16013.json.gz: {n_brk_attached} exact causal break annotations attached, "
        f"{n_sex_fixed} chrX/chrY haplotype denominators corrected. Total time: {time.time()-t_start:.1f}s",
        flush=True,
    )
    # Print a few example HERV resolutions including GEVE_HERVE_chrX_77295403
    for ex_k in ("GEVE_HERVE_chrX_77295403::gag", "GEVE_HML-4_chr1_3801998::pol", "GEVE_HERVW_chr1_54912444::env"):
        if ex_k in resolved:
            print(f"  CHECK {ex_k}: {resolved[ex_k]}", flush=True)


if __name__ == "__main__":
    main()
