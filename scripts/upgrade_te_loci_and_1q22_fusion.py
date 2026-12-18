#!/usr/bin/env python3
"""
Systematic accuracy upgrade on rebuild-20261217-rm424-754hap:
  1. Cross-match te_loci.json.gz HERV/retro records lacking `ltr` (including
     legacy GEVE_* and DISCOV_* seed IDs) against RM 4.2.4 / Dfam 4.0 stitched
     HERV/LTR shards; attach rm424_* metadata, fix `rs="provirus"` on short
     internal_only/ltr_fragment/solo_ltr hits, and add clean `disp` labels
     while preserving legacy `id` / `te_orfs.lid` keys for compatibility.
  2. Clean te_orfs_16013.json.gz flank-bloat artifacts, clade-impossible domain
     bleed, out-of-bounds `brk` variants, and bogus ref_aa=0 / n_res=n_int
     restoration flags using pan_herv_project's raw ref_core_max_aa,
     ref_pad_max_aa, and extracted_span audit. Archive every removed row to
     data_sources/rebuild_20261217/archived_flank_bleed_te_orfs.tsv.gz.
  3. Add structured chimeric/spliced transcription metadata (`tx_fusion`) for
     RP11-29H23.5 (GON4L pseudogene, ENSG00000246203) -> HML-2 1q22 (K102 /
     ERVK-7, GEVE_HML-2_chr1_155627590; GENCODE v49 ENSG00000287839.3), citing
     Murimi-Worstell et al. 2025 (Mob DNA 16:29) + recount3 + public kidney SJ.
  4. Attach raw ONT R10 / HiFi BAM verification badges from
     tandem_extreme_verification.json onto matching loci in
     tandem_754hap_locus_summary.json.gz.
"""
import argparse
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

BETA_ONLY_DOMS = {"Gag_p10", "Gag_p24_C", "HERV-K_env_2", "HERV-K_REC"}
CLASS1_FAMS = {
    "HERV-H", "HERV-W", "HERV-E", "HERV-9", "HERV-I", "HERV-R",
    "HARLEQUIN", "MER4", "HERV-T", "HERV-F", "HERV-3", "HERV-4",
    "HERV-15", "HERV-1", "ERV1", "ERV1-other", "HERV-Fc1", "HERV-Fc2",
    "HERV-FRD", "HERV-E-like", "HERV17", "HERV9NC", "HERVH", "HERVW",
    "HERVE", "HERVI", "HERVP71A", "HERVFH21", "HERVFH19", "HERVS71",
    "HERVIP10F", "HERVIP10FH", "HERVIP10B3", "HUERS", "PRIMA4", "PRIMA41",
    "PABLB", "ERVLE", "ERVLB4", "MER52", "MER41", "MER4B", "MER50",
    "MER57A", "MER66", "LTR25", "LTR46", "LTR12_",
}
DEL_RE = re.compile(r"\((\d+)bp>(\d+)bp\)")


def load_json_gz(p: Path):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return json.load(f)


def save_json_gz(p: Path, obj):
    with gzip.open(p, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump(obj, f, separators=(",", ":"), ensure_ascii=False)


def clean_disp_for_locus(x: dict, band: str) -> str:
    lid = x.get("id", "")
    if not lid.startswith(("GEVE_", "DISCOV_")):
        return ""
    rs = x.get("rs", "")
    if rs in ("empty_site", "ABSENT"):
        sub = x.get("rm424_sub") or x.get("sub") or x.get("fam") or "TE"
        sub = sub.replace("_ORF1_ORF2_candidate", "").replace("-int", "")
        b = band or x.get("c", "")
        return f"Non-ref {sub} {b}".strip()
    clade = x.get("rm424_clade") or ""
    sub = x.get("sub") or x.get("fam") or ""
    label = clade if (clade and clade not in ("LTR", "ERV1-other", "ERVL", "ERVL-MaLR")) else (sub or clade or "TE")
    label = label.replace("_ORF1_ORF2_candidate", "")
    if x.get("cls") == "NonLTR_Retrotransposon_LINE1" and sub:
        label = sub
    elif label == "HERVH":
        label = "HERV-H"
    elif label == "HERVE":
        label = "HERV-E"
    elif label == "HERVW":
        label = "HERV-W"
    elif label == "HERVL":
        label = "HERV-L"
    b = x.get("rm424_band") or band or x.get("c", "")
    if b:
        return f"{label} {b}"
    return f"{label} {x.get('c','')}:{x.get('s','')}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--wt", required=True)
    ap.add_argument("--audit-json", required=True)
    args = ap.parse_args()

    wt = Path(args.wt)
    data = wt / "docs" / "data"
    ds = wt / "data_sources" / "rebuild_20261217"
    ds.mkdir(parents=True, exist_ok=True)

    # Load cytobands for fallback band labels
    cyto_by_chr = defaultdict(list)
    cyto = json.loads((data / "cytobands_hg38.json").read_text())
    for c in cyto:
        if isinstance(c, list):
            cyto_by_chr[c[0]].append((int(c[1]), int(c[2]), c[3]))
        elif isinstance(c, dict):
            cyto_by_chr[c.get("c") or c.get("chrom")].append((int(c.get("s") or c.get("start") or 0), int(c.get("e") or c.get("end") or 0), c.get("b") or c.get("name") or ""))

    def lookup_band(chrom, pos):
        for s, e, b in cyto_by_chr.get(chrom, []):
            if s <= pos <= e:
                ch = chrom.replace("chr", "")
                return b if b.startswith(ch) else f"{ch}{b}"
        return ""

    # Load RM 4.2.4 stitched HERV shards
    rm_by_chr = {}
    herv_dir = data / "shards" / "herv"
    for p in sorted(herv_dir.glob("chr*.herv.json.gz")):
        ch = p.name.split(".")[0]
        rows = load_json_gz(p)
        rows.sort(key=lambda r: r[1])
        rm_by_chr[ch] = rows

    def best_rm_match(chrom, s0, e0, strand):
        rows = rm_by_chr.get(chrom)
        if not rows or e0 <= s0:
            return None
        # Linear scan with coarse filter (max ~50k rows per chr, <1s total across ~200 target loci)
        want_st = 1 if strand == "+" else (0 if strand == "-" else None)
        best = None
        best_key = (-1, -1, -1)
        for r in rows:
            rs, re_ = r[1], r[2]
            if re_ < s0:
                continue
            if rs > e0:
                break
            ov = min(re_, e0) - max(rs, s0)
            if ov <= 0:
                continue
            st_ok = 1 if (want_st is None or r[3] == want_st) else 0
            # Prefer provirus > internal_only > solo_ltr > ltr_fragment
            struct = r[7]
            srank = {"provirus_2ltr": 4, "provirus_1ltr": 3, "internal_only": 2, "ltr_bearing_remnant": 2, "solo_ltr": 1, "ltr_fragment": 0}.get(struct, 0)
            key = (st_ok, srank, ov)
            if key > best_key:
                best_key = key
                best = r
        return best

    # 1. Upgrade te_loci.json.gz
    loci = load_json_gz(data / "te_loci.json.gz")
    rm_span_by_lid = {}
    rm_coords_by_lid = {}
    stats_loci = Counter()

    for x in loci:
        lid = x["id"]
        c, s, e, st = x.get("c", ""), int(x.get("s") or 0), int(x.get("e") or 0), x.get("st", ".")
        is_herv = x.get("cls") == "HERV_Retroviridae"
        if is_herv and x.get("rs") not in ("empty_site", "ABSENT") and c in rm_by_chr and e > s:
            if not x.get("ltr") or lid.startswith(("GEVE_", "DISCOV_")):
                m = best_rm_match(c, s, e, st)
                if m is not None:
                    x["rm424_id"] = m[0]
                    x["rm424_s"] = m[1]
                    x["rm424_e"] = m[2]
                    x["rm424_band"] = m[4]
                    x["rm424_clade"] = m[5]
                    x["rm424_sub"] = m[6]
                    x["rm424_struct"] = m[7]
                    rm_span_by_lid[lid] = m[2] - m[1] + 1
                    rm_coords_by_lid[lid] = (m[1], m[2])
                    stats_loci["rm424_matched"] += 1
                    if lid.startswith(("GEVE_", "DISCOV_")) and x.get("rs") == "provirus":
                        st_rm = m[7]
                        if st_rm in ("internal_only", "ltr_bearing_remnant"):
                            x["rs"] = "internal_fragment"
                            stats_loci["rs_prov_to_internal_frag"] += 1
                        elif st_rm == "ltr_fragment":
                            x["rs"] = "ltr_fragment"
                            stats_loci["rs_prov_to_ltr_frag"] += 1
                        elif st_rm == "solo_ltr":
                            x["rs"] = "solo_ltr"
                            stats_loci["rs_prov_to_sololtr"] += 1
                        else:
                            stats_loci["rs_prov_confirmed_rm424"] += 1
                    # Also flag opposite-strand overlap if nested (e.g. DISCOV_HERV_H_chr1_205874093)
                    want_st = 1 if st == "+" else (0 if st == "-" else None)
                    if want_st is not None:
                        opp = [r for r in rm_by_chr[c] if r[2] >= s and r[1] <= e and r[3] != want_st and (min(r[2], e) - max(r[1], s)) >= 300 and r[7] in ("provirus_2ltr", "provirus_1ltr", "internal_only")]
                        if opp:
                            x["rm424_nested_opp"] = f"{opp[0][5]} ({opp[0][6]})"
                            stats_loci["rm424_nested_opp_flagged"] += 1
        # Update 1q22 rna text on te_loci copy too
        if lid == "GEVE_HML-2_chr1_155627590":
            x["rna"] = "RP11-29H23.5 (GON4L unprocessed pseudogene, sense strand; GENCODE v49 ENSG00000287839.3)"

        if lid.startswith(("GEVE_", "DISCOV_")):
            band = lookup_band(c, (s + e) // 2) if (c and s > 0) else ""
            disp = clean_disp_for_locus(x, band)
            if disp:
                x["disp"] = disp
                stats_loci["disp_added"] += 1

    # Disambiguate identical `disp` labels by adding short coordinate suffix only on collisions
    disp_counts = Counter(x.get("disp", "") for x in loci if x.get("disp"))
    for x in loci:
        d = x.get("disp", "")
        if d and disp_counts[d] > 1:
            pos_mb = (int(x.get("s") or 0)) / 1e6
            x["disp"] = f"{d} ({pos_mb:.2f} Mb)"
    # Second pass if still colliding within same 10 kb
    disp_counts2 = Counter(x.get("disp", "") for x in loci if x.get("disp"))
    for x in loci:
        d = x.get("disp", "")
        if d and disp_counts2[d] > 1:
            x["disp"] = f"{d.split(' (')[0]} ({int(x.get('s') or 0):,})"

    loc_by_id = {x["id"]: x for x in loci}

    # 2. Systematically clean te_orfs_16013.json.gz
    aud = json.loads(Path(args.audit_json).read_text())
    meta = aud["all_meta"]
    orfs = load_json_gz(data / "te_orfs_16013.json.gz")
    kept_orfs = []
    archived = []
    stats_orf = Counter()

    for o in orfs:
        lid = o["lid"]
        ft = o["ft"]
        fam = o.get("fam") or ""
        loc = loc_by_id.get(lid) or {}
        rs = loc.get("rs", "")
        is_empty = rs in ("empty_site", "ABSENT")
        is_l1 = (o.get("cls") == "NonLTR_Retrotransposon_LINE1") or (loc.get("cls") == "NonLTR_Retrotransposon_LINE1")
        loc_s = int(loc.get("s") or o.get("s") or 0)
        loc_e = int(loc.get("e") or o.get("e") or 0)
        loc_span = max(1, loc_e - loc_s)
        rm_s, rm_e = rm_coords_by_lid.get(lid, (loc_s, loc_e))
        rm_span = rm_span_by_lid.get(lid, 0)
        raw_lid = o.get("geve_src") or lid
        m = meta.get(f"{raw_lid}|{ft}") or meta.get(f"{lid}|{ft}")

        dom_tokens = {t.strip() for t in str(o.get("dom") or "").replace(";", ",").split(",") if t.strip()}
        is_generic_fam = fam in ("RT_Coding_Retroelement", "HERV_ORF_Discovery", "")
        is_hervk = is_generic_fam or any(k in fam.upper() for k in ("HERV-K", "HERVK", "HML", "ERVK", "MMTV")) or any(k in lid.upper() for k in ("HERV-K", "HERVK", "HML"))

        reason = None
        if (not is_hervk) and (dom_tokens & BETA_ONLY_DOMS):
            reason = "cross_clade_hervk_domain:" + ",".join(sorted(dom_tokens & BETA_ONLY_DOMS))
        elif (fam in CLASS1_FAMS) and ("dUTPase" in dom_tokens):
            reason = "cross_clade_class1_dutpase"
        elif (not is_empty) and m is not None:
            rc, rp, emin, lspan = m["rc"], m["rp"], m["emin"], m["lspan"]
            eff_span = max(lspan, loc_span, rm_span)
            if rs == "solo_ltr" and rc == 0 and emin > eff_span + 3500:
                reason = f"sololtr_flank_bloat:ext{emin}_span{eff_span}"
            elif rc == 0 and rp == 0 and emin > max(eff_span, 6500 if is_l1 else 0) + 5000:
                reason = f"ref0_flank_bloat:ext{emin}_span{eff_span}_rc0_rp0"
            elif rc == 0 and rp > 0 and (not is_l1) and emin > eff_span + 5000:
                reason = f"ref_pad_flank_bloat:ext{emin}_span{eff_span}_rc0_rp{rp}"

        if reason:
            stats_orf["dropped_total"] += 1
            stats_orf["drop_" + reason.split(":")[0]] += 1
            archived.append((
                lid, raw_lid, ft, fam, rs, o.get("dom", ""), str(o.get("mod_aa", 0)),
                str(o.get("n_int", 0)), str(o.get("nh", 0)), o.get("tier", ""),
                str(loc_span), str(m["emin"] if m else ""), str(m["rc"] if m else ""),
                str(m["rp"] if m else ""), reason,
            ))
            continue

        # Fix false ref_aa=0 restorations on kept rows
        if (not is_empty) and m is not None:
            rc, rp = m["rc"], m["rp"]
            mod_aa = int(o.get("mod_aa") or 0)
            if rc == 0 and rp > 0 and int(o.get("ref_aa") or 0) == 0:
                o["ref_aa"] = rp
                o["ref_aa_src"] = "grch38_pad"
                stats_orf["ref_aa_restored_from_pad"] += 1
                if mod_aa > 0 and rp >= 0.85 * mod_aa and int(o.get("n_res") or 0) > 0:
                    o["n_res"] = 0
                    stats_orf["n_res_cleared_pad_present"] += 1
            elif rc == 0 and rp == 0 and lid.startswith("DISCOV_") and int(o.get("n_res") or 0) > 0:
                o["ref_aa_src"] = "unscanned_ref"
                o["n_res"] = 0
                stats_orf["n_res_cleared_discov_unscanned"] += 1

        # Check out-of-bounds brk variant against union of [loc_s, loc_e] and [rm_s, rm_e]
        brk = o.get("brk")
        if isinstance(brk, dict) and (not is_empty):
            v = str(brk.get("v") or "")
            if v.startswith("chr") and ":" in v:
                try:
                    bpos = int(v.split(":")[1].split()[0])
                    dm = DEL_RE.search(v)
                    ref_len = int(dm.group(1)) if dm else 1
                    bend = bpos + max(1, ref_len) - 1
                    lo = min(loc_s, rm_s) - 10
                    hi = max(loc_e, rm_e) + 10
                    if bend < lo or bpos > hi:
                        del o["brk"]
                        stats_orf["brk_oob_removed"] += 1
                except Exception:
                    pass

        kept_orfs.append(o)

    # Recompute nf & ft on te_loci
    fts_by_lid = defaultdict(list)
    for o in kept_orfs:
        fts_by_lid[o["lid"]].append(o["ft"])
    for x in loci:
        lid = x["id"]
        if lid in fts_by_lid:
            uniq_ft = sorted(set(fts_by_lid[lid]))
            x["nf"] = len(uniq_ft)
            x["ft"] = ",".join(uniq_ft)
        elif x.get("cls") != "HERV_Retroviridae" or x.get("sub") != "HML-2":
            # Only reset nf if locus previously had ORFs that were all removed
            if int(x.get("nf") or 0) > 0 and x.get("sub") != "HML-2" and lid not in {"GEVE_HML-2_chr1_155627590"}:
                x["nf"] = 0
                x["ft"] = "none"
                stats_loci["loci_nf_reset_to_0"] += 1

    # Write archive TSV
    arch_p = ds / "archived_flank_bleed_te_orfs.tsv.gz"
    with gzip.open(arch_p, "wt", encoding="utf-8") as f:
        f.write("lid\traw_lid\tft\tfam\trs\tdom\tmod_aa\tn_int\tnh\ttier\tloc_span\tmin_ext_span\tref_core_max_aa\tref_pad_max_aa\treason\n")
        for row in archived:
            f.write("\t".join(row) + "\n")

    save_json_gz(data / "te_loci.json.gz", loci)
    save_json_gz(data / "te_orfs_16013.json.gz", kept_orfs)

    # 3. Add structured RP11-29H23.5 (GON4L pseudogene) -> HML-2 1q22 chimeric transcription metadata
    tx_fusion_1q22 = {
        "partner_uid": "pg:ENSG00000246203",
        "partner_label": "RP11-29H23.5 (GON4L pseudogene, ENSG00000246203)",
        "gencode49_gene": "ENSG00000287839.3",
        "orientation": "sense (- strand)",
        "summary": (
            "HML-2 1q22 (K102 / ERVK-7) sits on the minus strand in the sense orientation inside "
            "RP11-29H23.5 (ENSG00000246203, an unprocessed GON4L pseudogene). Rather than relying "
            "solely on its own 5' LTR, 1q22 is expressed through spliced chimeric isoforms starting "
            "in RP11-29H23.5 (splicing either via an exonized LTR12F element or directly into 1q22) "
            "as well as LTR12F-initiated isoforms (Murimi-Worstell et al. 2025, Mob DNA 16:29). "
            "GENCODE v49 annotates these chimeric transcripts under ENSG00000287839.3, carrying "
            "1q22's own 1,375 aa CDS (chr1:155,627,591-155,631,715); consequently, HERV-only EM "
            "total TPM preserves 1q22 transcription whereas non-GENCODE residual TPM subtracts "
            "reads assigned to ENSG00000287839.3."
        ),
        "citation": "Murimi-Worstell et al. 2025, Mobile DNA 16:29",
        "doi": "10.1186/s13100-025-00365-w",
        "junctions": [
            {
                "route": "LTR12F -> 1q22 5' LTR/leader (LTR12G in Dfam 4.0)",
                "intron": "chr1:155,634,847-155,637,393 (-)",
                "tx": "ENST00000668003.2, ENST00000713940.1, ENST00000714258.1",
                "tcga_ge3": "7,651 (33/33 cancers; max 600 reads)",
                "gtex_ge3": "8,895 somatic (4/4 kidney medulla)",
                "kidney_12": "12/12 (65 unique reads)",
            },
            {
                "route": "RP11-29H23.5 (GON4L pg exon) -> LTR12F",
                "intron": "chr1:155,637,493-155,648,405 (-)",
                "tx": "ENST00000714258.1",
                "tcga_ge3": "1,799 (26 cancers; max 192 reads)",
                "gtex_ge3": "2,764 somatic",
                "kidney_12": "0/12",
            },
            {
                "route": "Direct RP11-29H23.5 (GON4L pg exon) -> 1q22 (skips LTR12F)",
                "intron": "chr1:155,634,847-155,648,405 (-)",
                "tx": "ENST00000713941.1 (CDS 155,627,591-155,631,715)",
                "tcga_ge3": "31 (5 cancers; 269 >=1 read)",
                "gtex_ge3": "16 somatic (350 >=1 read)",
                "kidney_12": "0/12",
            },
            {
                "route": "1q22 internal leader -> 3' (Np9) splice",
                "intron": "chr1:155,627,728-155,634,769 (-)",
                "tx": "ENST00000668003.2, ENST00000714258.1",
                "tcga_ge3": "4,829 (32 cancers)",
                "gtex_ge3": "4,961 somatic (3/4 kidney medulla >=1)",
                "kidney_12": "12/12 (43 unique reads)",
            },
        ],
    }

    hml2 = json.loads((data / "hml2_322.json").read_text())
    for x in hml2:
        if x.get("id") == "GEVE_HML-2_chr1_155627590":
            x["rna"] = "RP11-29H23.5 (GON4L unprocessed pseudogene, sense strand; GENCODE v49 ENSG00000287839.3)"
            x["tx_fusion"] = tx_fusion_1q22
    (data / "hml2_322.json").write_text(json.dumps(hml2, separators=(",", ":"), ensure_ascii=False))

    pgs = load_json_gz(data / "pseudogenes_te.json.gz")
    for x in pgs:
        if x.get("ensg") == "ENSG00000246203":
            x["tx_fusion"] = {
                **tx_fusion_1q22,
                "partner_uid": "hml2:GEVE_HML-2_chr1_155627590",
                "partner_label": "HML-2 1q22 (K102 / ERVK-7)",
                "summary": (
                    "Although GENCODE v26 annotated ENSG00000246203 (RP11-29H23.5, GON4L pseudogene) "
                    "as an unprocessed pseudogene, RNA-seq and isoform mapping show active transcription "
                    "proceeding from RP11-29H23.5 straight into the sense-strand HML-2 1q22 (K102) "
                    "provirus—both directly (skipping LTR12F; ENST00000713941.1) and via the intervening "
                    "exonized LTR12F element (ENST00000714258.1) (Murimi-Worstell et al. 2025, Mob DNA "
                    "16:29). GENCODE v49 now captures these chimeric isoforms under ENSG00000287839.3."
                ),
            }
    save_json_gz(data / "pseudogenes_te.json.gz", pgs)

    # 4. Attach raw ONT R10 verification summary to tandem_754hap_locus_summary.json.gz
    tand = load_json_gz(data / "tandem_754hap_locus_summary.json.gz")
    ver_map = {
        "TH_097_HERVH_chr19_43323k": {
            "status": "ont_r10_confirmed",
            "note": "n=12 (HG00117 hap2, 65.7 kb): 10/10 strict MQ60 ONT R10 reads span end-to-end (longest 290.5 kb, max_indel<500 bp; ONT depth ratio 1.016; Flagger/NucFlag clean). Three n=7 carriers also confirmed by 10-17 strict spanning ONT R10 reads.",
            "n_alleles_verified": 4,
            "receipt": "data_sources/rebuild_20261217/tandem_extreme_verification.json",
        },
        "TH_046_HERVH_chr11_94345k": {
            "status": "ont_r10_confirmed",
            "note": "n=8 (HG01433 hap2, 34.6 kb): 14/14 strict MQ60 ONT R10 reads span end-to-end (longest 222.4 kb, max_indel<500 bp; ONT & HiFi depth ratio 1.042; 0 clips >=2 kb; Flagger/NucFlag clean).",
            "n_alleles_verified": 1,
            "receipt": "data_sources/rebuild_20261217/tandem_extreme_verification.json",
        },
        "TH_084_HERVH_chr17_11971k": {
            "status": "quaak_flank_clean_awaiting_bam",
            "note": "n=7 (HG02642 hap1, 33.4 kb): clean CN=1 QUAAK flanking block on CHM13; sample not yet uploaded to HPRC R3 QC BAM bucket.",
            "n_alleles_verified": 0,
        },
        "TH_176_HML2_chr7_4582k": {
            "status": "quaak_flank_clean_awaiting_bam",
            "note": "n=6 (HG04115 hap1, 52.0 kb) & n=5 (HG03669 hap1, 43.5 kb): clean CN=1 QUAAK flanking blocks on CHM13; samples not yet uploaded to HPRC R3 QC BAM bucket.",
            "n_alleles_verified": 0,
        },
    }
    for loc in tand.get("loci", []):
        v = ver_map.get(loc.get("locus_id"))
        if v:
            loc["raw_read_ver"] = v
    save_json_gz(data / "tandem_754hap_locus_summary.json.gz", tand)

    # Save receipt
    receipt = {
        "loci_total": len(loci),
        "loci_stats": dict(stats_loci),
        "orfs_before": len(orfs),
        "orfs_after": len(kept_orfs),
        "orfs_dropped": len(archived),
        "orf_stats": dict(stats_orf),
        "archive_file": "data_sources/rebuild_20261217/archived_flank_bleed_te_orfs.tsv.gz",
    }
    (ds / "te_loci_orf_cleanup_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))
    # Print the 2 example loci after cleanup
    for target in ("GEVE_HERVE_chr10_14974010", "DISCOV_HERV_H_chr1_205874093_205875807"):
        print(f"=== AFTER {target} ===")
        print("  locus:", json.dumps({k: v for k, v in loc_by_id[target].items() if k in ("id","disp","rs","c","s","e","st","nf","ft","rm424_id","rm424_struct","rm424_s","rm424_e","rm424_clade","rm424_sub","rm424_nested_opp")}))
        lo = [o for o in kept_orfs if o["lid"] == target]
        print("  kept orfs:", [(o["ft"], o["dom"], o["mod_aa"], o.get("ref_aa"), o.get("n_res"), o.get("tier"), "brk" in o) for o in lo])


if __name__ == "__main__":
    main()
