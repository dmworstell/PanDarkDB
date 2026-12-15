#!/usr/bin/env python3
"""
Build PanDarkDB production data bundle (static GitHub Pages JSON/JSON.gz/FASTA + SQLite DB).
Unifies:
  1. Pan-HERV & Human Retroelement Pangenome Reference v1.0 (377 donors / 754 HPRC R2+R3 haplotypes,
     9,988 GRCh38 TE loci, ALL 16,013 Pfam ATG-ORFs, 6,165 rescued ORFs, 2,489 polymorphic traits,
     4,913 coding / 1,341 replication-competent LINE-1 loci, 217 purified solo-LTRs, 322 HML-2 loci,
     441 GWAS/QTL links, 76 epigenome leads)
  2. ALL 7,264 GENCODE Phase-I Ribo-seq ORFs genotyped across HPRC Release 2 (462 autosome /
     346 chrX / 116 chrY phased haplotypes), plus 75 pan-cancer nuORFdb ORFs, 28 HPRC Aim (a)
     non-reference restored/fused & polymorphic TE insertion ORFs, and 24 radiation-inducible ORFs.
"""
import csv
import gzip
import json
import math
import os
import shutil
import sqlite3
from collections import Counter

BASE = "/Users/Daniel/Documents/Gemini/HML2_Work"
PANHERV_T = f"{BASE}/pan_herv_github/reference_v1.0/tables"
SCRATCH = "/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch"
PANC = f"{SCRATCH}/pancancer_hprc"
DM6 = f"{SCRATCH}/dm6"
OUT_DATA = f"{BASE}/PanDarkDB/docs/data"
OUT_SQLITE = f"{BASE}/PanDarkDB/api/pandarkdb.sqlite"

os.makedirs(OUT_DATA, exist_ok=True)
os.makedirs(os.path.dirname(OUT_SQLITE), exist_ok=True)

def fnum(v, default=None):
    if v is None or v == "" or v == "NA" or v == "nan" or v == "None":
        return default
    try:
        x = float(v)
        return None if math.isnan(x) or math.isinf(x) else round(x, 4)
    except Exception:
        return default

def inum(v, default=0):
    if v is None or v == "" or v == "NA":
        return default
    try:
        return int(float(v))
    except Exception:
        return default

def read_tsv(path):
    with open(path, encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_gz_json(path, obj):
    with gzip.open(path, "wt", compresslevel=9) as w:
        json.dump(obj, w, separators=(",", ":"))
    print(f"  wrote {os.path.basename(path):34s} ({os.path.getsize(path)/1e3:7.1f} KB)")

def write_json(path, obj):
    with open(path, "w") as w:
        json.dump(obj, w, separators=(",", ":"))
    print(f"  wrote {os.path.basename(path):34s} ({os.path.getsize(path)/1e3:7.1f} KB)")

print("1. Loading Pan-HERV & Retroelement v1.0 tables (377 donors / 754 haplotypes)...")
donors_raw = read_tsv(f"{PANHERV_T}/01_cohort_377_donors.tsv")
loci_raw = read_tsv(f"{PANHERV_T}/02_master_locus_catalog_GRCh38.tsv")
traits_raw = read_tsv(f"{PANHERV_T}/03_polymorphic_traits_popgen_754hap.tsv")
te_orfs_raw = read_tsv(f"{PANHERV_T}/04_orf_intactness_by_locus_GRCh38.tsv")
rescued_raw = read_tsv(f"{PANHERV_T}/05_ref_disrupted_rescued_orfs_GRCh38.tsv")
l1_raw = read_tsv(f"{PANHERV_T}/06_line1_replication_competent_catalog.tsv")
sololtr_raw = read_tsv(f"{PANHERV_T}/07_polymorphic_sololtr_217_purified_atlas.tsv")
hml2_raw = read_tsv(f"{PANHERV_T}/08_hml2_updated_377donor_reference.tsv")
gwas_raw = read_tsv(f"{PANHERV_T}/09_tagsnps_gwas_qtl_functional_atlas.tsv")
epi_raw = read_tsv(f"{PANHERV_T}/10_epigenome_fire_5mc_hic_kinnex_atlas.tsv")
leads_raw = read_tsv(f"{PANHERV_T}/11_validated_mechanistic_leads_summary.tsv")

# Compact donor table (377 rows)
donors = []
pop_counts = Counter()
for r in donors_raw:
    sp = r["superpopulation"]
    pop_counts[sp] += 1
    donors.append({
        "id": r["sample_id"], "sp": sp, "pop": r["population"], "sex": r["sex"],
        "herv_orf": inum(r["diploid_pfam_herv_orfs"]),
        "l1_orf": inum(r["diploid_pfam_line1_orfs"]),
        "rest_herv": inum(r["diploid_restored_herv_orfs"]),
        "rest_l1": inum(r["diploid_restored_line1_orfs"]),
        "poly_prov": inum(r["poly_herv_provirus_burden"]),
        "poly_sltr": inum(r["poly_sololtr_all_burden"]),
        "poly_l1rc": inum(r["poly_l1_both_intact_burden"]),
    })
write_json(f"{OUT_DATA}/donors_377.json", donors)

# Compact master TE loci (9,988 rows)
loci = []
class_counts = Counter()
fam_counts = Counter()
for r in loci_raw:
    ec = r["element_class"]
    class_counts[ec] += 1
    fam_counts[r["family"]] += 1
    loci.append({
        "id": r["locus_id"], "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
        "cls": ec, "fam": r["family"], "sub": r["subfamily"],
        "gn": "" if r["gene_symbol"] == "NA" else r["gene_symbol"],
        "gc": "" if r["gencode_v41_gene"] == "NA" else r["gencode_v41_gene"],
        "rs": r["ref_state"], "nh": inum(r["n_interrogated_haps"]),
        "np": inum(r["n_present_haps"]), "pf": fnum(r["presence_freq"], 0.0),
        "prv": inum(r["n_provirus"]), "sltr": inum(r["n_solo_ltr"]), "mc": inum(r["n_multi_copy"]),
        "nf": inum(r["n_pfam_intact_features"]), "ft": "" if r["pfam_intact_features"] == "NA" else r["pfam_intact_features"],
        "nt": inum(r["n_polymorphic_traits"]),
        "af": fnum(r["top_trait_AF_ALL"]), "fst": fnum(r["top_trait_global_Fst"]), "r2": fnum(r["top_trait_tag_r2"]),
        "gw": inum(r["any_gwas_gold"]), "qtl": inum(r["any_mage_qtl_gold"]),
    })
write_gz_json(f"{OUT_DATA}/te_loci.json.gz", loci)

# ALL 16,013 Pfam-verified TE ATG-ORFs (754 haplotypes)
te_orfs = []
for r in te_orfs_raw:
    te_orfs.append({
        "lid": r["locus_id"], "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
        "cls": r["element_class"], "fam": r["family"], "sub": r["subfamily"],
        "gn": "" if r["gene_symbol"] == "NA" else r["gene_symbol"],
        "ft": r["feature_name"], "dom": "" if r["top_domain_hits"] == "NA" else r["top_domain_hits"],
        "ref_aa": inum(r["ref_core_max_aa"]), "mod_aa": inum(r["hap_modal_aa"]), "max_aa": inum(r["hap_max_aa"]),
        "n_int": inum(r["n_haplotypes_intact"]), "freq": fnum(r["intact_freq_754"]),
        "n_res": inum(r["n_true_restored_haps"]), "n_lost": inum(r["n_true_lost_haps"]),
        "poly": 1 if r["is_polymorphic_coding"] in ("1", "True", "TRUE", "true") else 0,
        "afr": fnum(r["AF_AFR"]), "amr": fnum(r["AF_AMR"]), "eas": fnum(r["AF_EAS"]),
        "eur": fnum(r["AF_EUR"]), "sas": fnum(r["AF_SAS"]), "fst": fnum(r["global_Fst"]),
    })
write_gz_json(f"{OUT_DATA}/te_orfs_16013.json.gz", te_orfs)

# Compact polymorphic traits (2,489 rows)
traits = []
fst_vals = []
tag_tier_counts = Counter()
trait_cat_counts = Counter()
for r in traits_raw:
    fst = fnum(r["global_Fst"])
    if fst is not None:
        fst_vals.append(fst)
    tag_tier_counts[r["tag_tier"]] += 1
    trait_cat_counts[r["trait_category"]] += 1
    traits.append({
        "tid": r["trait_id"], "lid": r["locus_id"], "cat": r["trait_category"], "tier": r["panel_tier"],
        "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
        "cls": r["element_class"], "fam": r["family"], "sub": r["subfamily"],
        "gn": "" if r["gene_symbol"] == "NA" else r["gene_symbol"],
        "ft": r["feature_name"], "def": r["allele1_def"],
        "nh": inum(r["n_called_haps"]), "af": fnum(r["AF_ALL"]), "maf": fnum(r["MAF_ALL"]),
        "afr": fnum(r["AF_AFR"]), "amr": fnum(r["AF_AMR"]), "eas": fnum(r["AF_EAS"]),
        "eur": fnum(r["AF_EUR"]), "sas": fnum(r["AF_SAS"]),
        "dpop": fnum(r["pop_max_AF_diff"]), "pspec": r["pop_specificity"],
        "fst": fst, "mfst": fnum(r["max_pairwise_Fst"]), "fpair": r["max_Fst_pair"],
        "hwe": r["HWE_P_autosome"],
        "tag": "" if r["best_1kgp_tag_vid"] == "NA" else r["best_1kgp_tag_vid"],
        "r2": fnum(r["tag_r2_anc_resid"]), "ttier": r["tag_tier"],
        "sltr": "" if r["sololtr_purity_class"] == "NA" else r["sololtr_purity_class"],
        "ngw": inum(r["n_gwas_gold"]), "tgw": "" if r["top_gwas_gold"] in ("NA", "none") else r["top_gwas_gold"],
        "nqtl": inum(r["n_mage_eqtl_gold"]) + inum(r["n_mage_sqtl_gold"]),
        "tqtl": "" if r["top_mage_eqtl_gold"] in ("NA", "none") else r["top_mage_eqtl_gold"],
        "mc5": fnum(r["mc5_het_delta_flank"]),
    })
write_gz_json(f"{OUT_DATA}/poly_traits.json.gz", traits)

# Rescued GRCh38-disrupted ORFs (6,165 rows)
rescued = []
for r in rescued_raw:
    rescued.append({
        "lid": r["locus_id"], "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
        "cls": r["element_class"], "fam": r["family"], "sub": r["subfamily"],
        "gn": "" if r["gene_symbol"] == "NA" else r["gene_symbol"],
        "ft": r["feature_name"], "dom": "" if r["top_domain_hits"] == "NA" else r["top_domain_hits"],
        "ref_aa": inum(r["ref_core_max_aa"]), "mod_aa": inum(r["hap_modal_aa"]), "max_aa": inum(r["hap_max_aa"]),
        "n_int": inum(r["n_haplotypes_intact"]), "freq": fnum(r["intact_freq_754"]),
        "n_res": inum(r["n_true_restored_haps"]), "n_exp": inum(r["n_novel_expanded_haps"]),
        "afr": fnum(r["AF_AFR"]), "amr": fnum(r["AF_AMR"]), "eas": fnum(r["AF_EAS"]),
        "eur": fnum(r["AF_EUR"]), "sas": fnum(r["AF_SAS"]), "fst": fnum(r["global_Fst"]),
    })
write_gz_json(f"{OUT_DATA}/rescued_orfs.json.gz", rescued)

# Replication-competent LINE-1 (4,913) + Solo-LTR (217) + HML-2 (322) + GWAS/QTL (441)
l1_compact = []
l1_rc_count = 0
for r in l1_raw:
    if r["rc_tier"] == "FULL_DUAL_INTACT_RC":
        l1_rc_count += 1
    l1_compact.append({
        "lid": r["locus_id"], "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
        "sub": r["subfamily"], "tier": r["rc_tier"],
        "o1h": inum(r["orf1p_intact_haps"]), "o1aa": inum(r["orf1p_modal_aa"]),
        "o2h": inum(r["orf2p_intact_haps"]), "o2aa": inum(r["orf2p_modal_aa"]),
        "af": fnum(r["AF_ALL"]), "afr": fnum(r["AF_AFR"]), "amr": fnum(r["AF_AMR"]),
        "eas": fnum(r["AF_EAS"]), "eur": fnum(r["AF_EUR"]), "sas": fnum(r["AF_SAS"]),
        "fst": fnum(r["global_Fst"]), "r2": fnum(r["tag_r2_anc_resid"]),
    })
write_gz_json(f"{OUT_DATA}/line1_catalog.json.gz", l1_compact)

sololtr_compact = [{
    "tid": r["trait_id"], "lid": r["locus_id"], "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]),
    "fam": r["family"], "sub": r["subfamily"], "pur": r["purity_class"], "bp": inum(r["pure_elem_bp"]),
    "tsd": "" if r["tsd"] == "none" else r["tsd"],
    "af": fnum(r["AF_ALL"]), "afr": fnum(r["AF_AFR"]), "amr": fnum(r["AF_AMR"]),
    "eas": fnum(r["AF_EAS"]), "eur": fnum(r["AF_EUR"]), "sas": fnum(r["AF_SAS"]),
    "fst": fnum(r["global_Fst"]), "r2": fnum(r["tag_r2_anc_resid"]),
    "mc5": fnum(r["het_delta_5mc_flk_1500"]), "mc5p": r["p_het_5mc_flk"],
    "ccre": "" if r["encode_ccre_1kb"] in ("NA", "none") else r["encode_ccre_1kb"],
    "gwas": "" if r["top_gwas_gold"] in ("NA", "none") else r["top_gwas_gold"],
} for r in sololtr_raw]
write_json(f"{OUT_DATA}/sololtr_217.json", sololtr_compact)

gwas_compact = [{
    "type": r["evidence_type"], "tid": r["trait_id"], "cls": r["element_class"],
    "fam": r["family"], "sub": r["subfamily"], "c": r["chrom"], "pos": inum(r["pos"]),
    "af": fnum(r["AF_ALL"]), "fst": fnum(r["global_Fst"]), "rsid": r["marker_rsid"],
    "r2": fnum(r["r2_anc_resid"]), "target": r["target_gene_or_trait"], "stat": r["stat_detail"],
} for r in gwas_raw]
write_json(f"{OUT_DATA}/gwas_qtl_441.json", gwas_compact)

hml2_compact = [{
    "id": r["hml2_id"], "src": r["source_type"], "et": r["element_type"],
    "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
    "nh": inum(r["n_interrogated_haps"]), "np": inum(r["n_present_haps"]), "pf": fnum(r["presence_freq_754"]),
    "prv": inum(r["n_provirus"]), "sltr": inum(r["n_solo_ltr"]), "ft": r["pfam_intact_features"],
    "afr": fnum(r["AF_AFR"]), "eur": fnum(r["AF_EUR"]), "eas": fnum(r["AF_EAS"]),
    "fst": fnum(r["global_Fst"]), "gwas": "" if r["top_gwas_gold"] in ("NA", "none") else r["top_gwas_gold"],
} for r in hml2_raw]
write_json(f"{OUT_DATA}/hml2_322.json", hml2_compact)

# Non-coding Epigenome / Chromatin / Long-Read RNA Regulatory Atlas (76 leads)
epi_compact = [{
    "mod": r["modality"], "tid": r["trait_id"], "cls": r["element_class"],
    "fam": r["family"], "sub": r["subfamily"], "c": r["chrom"], "pos": inum(r["start"]),
    "af": fnum(r["AF_ALL"]), "eff": fnum(r["effect_size"]), "p": r["pval"],
    "q": r["qval_bh"], "notes": r["notes"],
} for r in epi_raw]
write_json(f"{OUT_DATA}/epigenome_76.json", epi_compact)

# ALL 1,992 Dark-Genome Non-Coding Transcripts (lincRNA, antisense, pseudogenes, TEC, sense_intronic)
nc_genes_raw = read_tsv(f"{PANC}/pancancer_dark_genome_candidates.tsv")
nc_genes = []
nc_biotype_counts = Counter()
for r in nc_genes_raw:
    nc_biotype_counts[r["biotype"]] += 1
    nc_genes.append({
        "ensg": r["ensg"], "sym": r["sym"], "bt": r["biotype"],
        "ribo": inum(r["is_ribo"]), "c": r["chrom"], "s": inum(r["start"]), "e": inum(r["end"]),
        "st": r["strand"], "bp": inum(r["bp"]),
        "gtex": fnum(r["gtex_som_med"]), "gtis": r["gtex_som_max_tis"],
        "tes": fnum(r["gtex_testis_med"]), "tnorm": fnum(r["tcga_norm_max_p90"]),
        "bc": r["best_som_cancer"], "bpct": fnum(r["best_som_pct_ge1"]),
        "top": r["top_cancers"],
    })
write_gz_json(f"{OUT_DATA}/noncoding_1992.json.gz", nc_genes)

print("2. Loading ALL Dark-Genome Non-Canonical ORFs (ALL 7,264 GENCODE Ribo-seq + Aim a + nuORFdb + RT)...")
ncorfs = []

# 2A: Aim (a1) HPRC Non-Reference Restored / Extended / Fused ORFs (26 rows)
for r in read_tsv(f"{PANC}/final_verified_aim_a1_hprc_orfs.tsv"):
    ncorfs.append({
        "id": f"A1|{r['sym']}|{r['hprc_orf_aa']}aa",
        "track": "Aim (a) HPRC Non-Ref ORF",
        "cls": r["category"],
        "sym": r["sym"], "ensg": r["ensg"], "c": r["chrom"], "s": 0, "e": 0, "st": "",
        "aa": inum(r["hprc_orf_aa"]), "ref_aa": inum(r["grch38_orf_aa"]), "sc": "ATG",
        "intact": fnum(r["pct_global"]), "refprot": 0.0,
        "afr": fnum(r["pct_AFR"]), "amr": fnum(r["pct_AMR"]), "eas": fnum(r["pct_EAS"]),
        "eur": fnum(r["pct_EUR"]), "sas": fnum(r["pct_SAS"]),
        "gap": fnum(r["max_anc_delta"]),
        "sv": 1 if ("ins" in r["sample_edits"].lower() or len(r["sample_edits"]) > 25) else 0,
        "edits": r["sample_edits"], "cancer": r.get("top_cancers_exonic") or r["top_cancers"],
        "gtex": fnum(r["gtex_som_med"]), "tis": "", "seq": r["hprc_orf_seq"],
    })

# 2B: Aim (a2) Polymorphic TE / Alu Insertion ORFs (2 rows)
for r in read_tsv(f"{PANC}/verified_clean_aim_a2_insertion_orfs.tsv"):
    ncorfs.append({
        "id": f"A2|{r['sym']}|{r['te_hint']}|{r['orf_aa_len']}aa",
        "track": "Aim (a) Polymorphic TE Insertion",
        "cls": f"{r['te_hint']} (+{r['ins_len_bp']}bp)",
        "sym": r["sym"], "ensg": r["ensg"], "c": r["chrom"], "s": inum(r["pos"]), "e": inum(r["pos"]), "st": r["orf_dir"],
        "aa": inum(r["orf_aa_len"]), "ref_aa": 0, "sc": "ATG",
        "intact": fnum(r["pct_global"]), "refprot": 0.0,
        "afr": fnum(r["pct_AFR"]), "amr": fnum(r["pct_AMR"]), "eas": fnum(r["pct_EAS"]),
        "eur": fnum(r["pct_EUR"]), "sas": fnum(r["pct_SAS"]),
        "gap": round(max(fnum(r["pct_AFR"],0),fnum(r["pct_AMR"],0),fnum(r["pct_EAS"],0),fnum(r["pct_EUR"],0),fnum(r["pct_SAS"],0)) - min(fnum(r["pct_AFR"],0),fnum(r["pct_AMR"],0),fnum(r["pct_EAS"],0),fnum(r["pct_EUR"],0),fnum(r["pct_SAS"],0)), 1),
        "sv": 1, "edits": f"{r['chrom']}:{r['pos']} +{r['ins_len_bp']}bp {r['te_hint']}",
        "cancer": f"{r['best_cancer']}:{r['best_pct_ge1']}%",
        "gtex": fnum(r["gtex_som_med"]), "tis": "", "seq": r["orf_seq"],
    })

# 2C: Aim (b) Pan-Cancer nuORFdb Ribo-seq ORFs (75 rows)
for r in read_tsv(f"{PANC}/verified_pancancer_nuorfdb_hprc_v2.tsv"):
    ncorfs.append({
        "id": r["orf_id"], "track": "Aim (b) nuORFdb Ribo-seq", "cls": r["refinedType"],
        "sym": r["sym"], "ensg": r["ensg"], "c": r["chrom"], "s": 0, "e": 0, "st": r["strand"],
        "aa": inum(r["aa_len"]), "ref_aa": inum(r["aa_len"]), "sc": r["start_codon"],
        "intact": fnum(r["pct_intact"]), "refprot": fnum(r["pct_refprot"]),
        "afr": fnum(r["int_AFR"]), "amr": fnum(r["int_AMR"]), "eas": fnum(r["int_EAS"]),
        "eur": fnum(r["int_EUR"]), "sas": fnum(r["int_SAS"]),
        "gap": fnum(r["max_int_gap"]),
        "sv": 1 if inum(r["n_del"]) > 0 else 0,
        "edits": f"LoF: {r['top_lof'] or 'none'} | Mis: {r['top_mis'] or 'none'}",
        "cancer": r["top_cancers"], "gtex": fnum(r["gtex_som_med"]), "tis": "", "seq": r["ref_prot"],
    })

# 2D: GBM-RT Radiation-Induced Dark-Matter & ERVV-2 HPRC R2 ORFs (24 rows)
if os.path.exists(f"{DM6}/hprc_v2_orf_conservation.tsv"):
    for r in read_tsv(f"{DM6}/hprc_v2_orf_conservation.tsv"):
        ncorfs.append({
            "id": r["orf_id"], "track": "RT-Inducible Dark Matter (GBM)", "cls": r["source"],
            "sym": r["gene"], "ensg": "", "c": r["chrom"], "s": 0, "e": 0, "st": r["strand"],
            "aa": inum(r["aa_len"]), "ref_aa": inum(r["aa_len"]), "sc": "ATG",
            "intact": fnum(r["pct_intact_orf"]), "refprot": fnum(r["pct_ref_identical_prot"]),
            "afr": fnum(r["pct_intact_orf"]), "amr": fnum(r["pct_intact_orf"]),
            "eas": fnum(r["pct_intact_orf"]), "eur": fnum(r["pct_intact_orf"]), "sas": fnum(r["pct_intact_orf"]),
            "gap": 0.0, "sv": inum(r["sv_in_orf"]),
            "edits": f"Mis: {r.get('top_missense') or 'none'} | pN/pS={r.get('pN_pS','')}",
            "cancer": "GBM+RT (fractionated)", "gtex": 0.0, "tis": "RT-induced", "seq": "",
        })

# 2E: ALL 7,264 GENCODE Phase-I Ribo-seq ORFs genotyped across HPRC Release 2!
all_genc_path = f"{PANC}/all_7264_gencode_riboseq_hprc_v2.tsv"
genc_count = 0
genc_type_counts = Counter()
if os.path.exists(all_genc_path):
    for r in read_tsv(all_genc_path):
        genc_count += 1
        genc_type_counts[r["orf_type"]] += 1
        lof_s = r["top_lof"] or "none"
        mis_s = r["top_missense"] or "none"
        edits = f"LoF: {lof_s} | Mis: {mis_s}"
        if r.get("stoploss_ext"):
            edits += f" | StopLoss: {r['stoploss_ext']}"
        gm = fnum(r["gtex_som_med"])
        ncorfs.append({
            "id": r["orf_id"], "track": "Aim (b) GENCODE Ribo-seq", "cls": r["orf_type"],
            "sym": r["sym"], "ensg": r["ensg"], "c": r["chrom"],
            "s": inum(r["start"]), "e": inum(r["end"]), "st": r["strand"],
            "aa": inum(r["aa_len"]), "ref_aa": inum(r["aa_len"]), "sc": r["start_codon"],
            "intact": fnum(r["pct_intact"]), "refprot": fnum(r["pct_refprot"]),
            "afr": fnum(r["intact_AFR"]), "amr": fnum(r["intact_AMR"]), "eas": fnum(r["intact_EAS"]),
            "eur": fnum(r["intact_EUR"]), "sas": fnum(r["intact_SAS"]),
            "gap": fnum(r["max_intact_delta"]),
            "sv": inum(r["sv_orf"]),
            "edits": edits,
            "cancer": "GTEx-quiet (≤0.5 TPM)" if (gm is not None and gm <= 0.5) else (r["gtex_som_tis"] if r["gtex_som_tis"] != "NOT_IN_GTEX" else ""),
            "gtex": None if gm == -1.0 else gm,
            "tis": "" if r["gtex_som_tis"] == "NOT_IN_GTEX" else r["gtex_som_tis"],
            "seq": r["ref_prot"],
        })
else:
    raise FileNotFoundError(f"Missing {all_genc_path} — run genotype_all_7264_gencode_hprc.py first!")

write_gz_json(f"{OUT_DATA}/ncorfs.json.gz", ncorfs)
# Remove legacy uncompressed ncorfs.json if present so repo stays tidy
if os.path.exists(f"{OUT_DATA}/ncorfs.json"):
    os.remove(f"{OUT_DATA}/ncorfs.json")

# Copy curated 85-sequence HPRC-augmented proteomics FASTA + manifest
shutil.copyfile(f"{PANC}/pancancer_hprc_augmented_dark_orfs.fasta", f"{OUT_DATA}/pandark_hprc_proteomics.fasta")
fasta_records = []
with open(f"{PANC}/pancancer_hprc_augmented_dark_orfs.fasta") as f:
    cur_id = cur_desc = None; cur_seq = []
    for l in f:
        l = l.strip()
        if l.startswith(">"):
            if cur_id:
                fasta_records.append({"id": cur_id, "desc": cur_desc, "seq": "".join(cur_seq)})
            sp = l[1:].split(None, 1)
            cur_id = sp[0]; cur_desc = sp[1] if len(sp) > 1 else ""; cur_seq = []
        else:
            cur_seq.append(l)
    if cur_id:
        fasta_records.append({"id": cur_id, "desc": cur_desc, "seq": "".join(cur_seq)})
write_json(f"{OUT_DATA}/fasta_catalog.json", fasta_records)

fst_bins = [0] * 18
for x in fst_vals:
    fst_bins[min(17, max(0, int(x / 0.05)))] += 1

summary = {
    "version": "1.2.0",
    "build_date": "2026-12-15",
    "cohorts": {
        "te_donors": len(donors), "te_haplotypes": len(donors) * 2,
        "ncorf_donors": 231, "ncorf_haplotypes": 462,
        "superpopulations": dict(pop_counts),
    },
    "counts": {
        "te_loci": len(loci),
        "pfam_te_orfs": len(te_orfs),
        "rescued_te_orfs": len(rescued),
        "poly_traits": len(traits),
        "line1_coding": len(l1_compact),
        "line1_rc": l1_rc_count,
        "sololtr_purified": len(sololtr_compact),
        "hml2_loci": len(hml2_compact),
        "gwas_qtl_links": len(gwas_compact),
        "epigenome_leads": len(epi_compact),
        "noncoding_transcripts": len(nc_genes),
        "ncorf_records": len(ncorfs),
        "gencode_riboseq_orfs": genc_count,
        "aim_a_nonref": sum(1 for x in ncorfs if x["track"].startswith("Aim (a)")),
        "total_orfs": len(ncorfs) + len(te_orfs),
        "fasta_sequences": len(fasta_records),
    },
    "noncoding_biotypes": dict(nc_biotype_counts.most_common(10)),
    "gencode_orf_types": dict(genc_type_counts),
    "te_classes": dict(class_counts),
    "top_families": dict(fam_counts.most_common(12)),
    "tag_tiers": dict(tag_tier_counts),
    "trait_categories": dict(trait_cat_counts),
    "fst_bins_0p05": fst_bins,
    "mechanistic_leads": leads_raw,
}
write_json(f"{OUT_DATA}/summary.json", summary)

print("3. Building local SQLite database for REST API...")
if os.path.exists(OUT_SQLITE):
    os.remove(OUT_SQLITE)
conn = sqlite3.connect(OUT_SQLITE)
cur = conn.cursor()
cur.execute("""CREATE TABLE ncorfs (
    id TEXT PRIMARY KEY, track TEXT, orf_class TEXT, sym TEXT, ensg TEXT, chrom TEXT,
    start INTEGER, end INTEGER, strand TEXT, aa_len INTEGER, ref_aa INTEGER, start_codon TEXT,
    intact_pct REAL, refprot_pct REAL, afr REAL, amr REAL, eas REAL, eur REAL, sas REAL,
    max_gap REAL, sv INTEGER, edits TEXT, cancer TEXT, gtex REAL, seq TEXT)""")
cur.executemany("INSERT OR REPLACE INTO ncorfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["id"], x["track"], x["cls"], x["sym"], x["ensg"], x["c"], x["s"], x["e"], x["st"], x["aa"], x["ref_aa"],
     x["sc"], x["intact"], x["refprot"], x["afr"], x["amr"], x["eas"], x["eur"], x["sas"],
     x["gap"], x["sv"], x["edits"], x["cancer"], x["gtex"], x["seq"]) for x in ncorfs
])
cur.execute("""CREATE TABLE te_loci (
    locus_id TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
    element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, ref_state TEXT,
    n_haps INTEGER, presence_freq REAL, n_provirus INTEGER, n_solo_ltr INTEGER,
    n_pfam_features INTEGER, features TEXT, top_af REAL, top_fst REAL, top_r2 REAL,
    any_gwas INTEGER, any_qtl INTEGER)""")
cur.executemany("INSERT OR REPLACE INTO te_loci VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["id"], x["c"], x["s"], x["e"], x["st"], x["cls"], x["fam"], x["sub"], x["gn"], x["rs"],
     x["nh"], x["pf"], x["prv"], x["sltr"], x["nf"], x["ft"], x["af"], x["fst"], x["r2"], x["gw"], x["qtl"]) for x in loci
])
cur.execute("""CREATE TABLE te_orfs (
    locus_id TEXT, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
    element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, feature TEXT, domain TEXT,
    ref_aa INTEGER, modal_aa INTEGER, max_aa INTEGER, n_intact INTEGER, intact_freq REAL,
    n_restored INTEGER, n_lost INTEGER, is_poly INTEGER,
    af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL, global_fst REAL)""")
cur.executemany("INSERT INTO te_orfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["lid"], x["c"], x["s"], x["e"], x["st"], x["cls"], x["fam"], x["sub"], x["gn"], x["ft"], x["dom"],
     x["ref_aa"], x["mod_aa"], x["max_aa"], x["n_int"], x["freq"], x["n_res"], x["n_lost"], x["poly"],
     x["afr"], x["amr"], x["eas"], x["eur"], x["sas"], x["fst"]) for x in te_orfs
])
cur.execute("""CREATE TABLE poly_traits (
    trait_id TEXT PRIMARY KEY, locus_id TEXT, category TEXT, chrom TEXT, start INTEGER, end INTEGER,
    element_class TEXT, family TEXT, subfamily TEXT, feature TEXT, allele_def TEXT,
    af_all REAL, af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
    global_fst REAL, pop_spec TEXT, tag_snp TEXT, tag_r2 REAL, tag_tier TEXT,
    n_gwas INTEGER, top_gwas TEXT, n_qtl INTEGER, top_qtl TEXT)""")
cur.executemany("INSERT OR REPLACE INTO poly_traits VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["tid"], x["lid"], x["cat"], x["c"], x["s"], x["e"], x["cls"], x["fam"], x["sub"], x["ft"], x["def"],
     x["af"], x["afr"], x["amr"], x["eas"], x["eur"], x["sas"], x["fst"], x["pspec"], x["tag"], x["r2"],
     x["ttier"], x["ngw"], x["tgw"], x["nqtl"], x["tqtl"]) for x in traits
])
cur.execute("""CREATE TABLE noncoding_genes (
    ensg TEXT PRIMARY KEY, sym TEXT, biotype TEXT, has_ribo INTEGER, chrom TEXT,
    start INTEGER, end INTEGER, strand TEXT, bp INTEGER, gtex_som_med REAL,
    gtex_max_tis TEXT, gtex_testis REAL, tcga_norm_p90 REAL, best_cancer TEXT,
    best_pct REAL, top_cancers TEXT)""")
cur.executemany("INSERT OR REPLACE INTO noncoding_genes VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["ensg"], x["sym"], x["bt"], x["ribo"], x["c"], x["s"], x["e"], x["st"], x["bp"],
     x["gtex"], x["gtis"], x["tes"], x["tnorm"], x["bc"], x["bpct"], x["top"]) for x in nc_genes
])
cur.execute("""CREATE TABLE epigenome (
    modality TEXT, trait_id TEXT, element_class TEXT, family TEXT, subfamily TEXT,
    chrom TEXT, pos INTEGER, af_all REAL, effect_size REAL, pval TEXT, qval TEXT, notes TEXT)""")
cur.executemany("INSERT INTO epigenome VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", [
    (x["mod"], x["tid"], x["cls"], x["fam"], x["sub"], x["c"], x["pos"], x["af"], x["eff"],
     x["p"], x["q"], x["notes"]) for x in epi_compact
])
cur.execute("CREATE INDEX idx_te_chrom ON te_loci(chrom, start)")
cur.execute("CREATE INDEX idx_te_fam ON te_loci(family)")
cur.execute("CREATE INDEX idx_teorf_lid ON te_orfs(locus_id)")
cur.execute("CREATE INDEX idx_tr_fst ON poly_traits(global_fst)")
cur.execute("CREATE INDEX idx_nc_sym ON ncorfs(sym)")
cur.execute("CREATE INDEX idx_nc_cls ON ncorfs(orf_class)")
cur.execute("CREATE INDEX idx_ncg_sym ON noncoding_genes(sym)")
cur.execute("CREATE INDEX idx_ncg_bt ON noncoding_genes(biotype)")
conn.commit()
conn.close()
print(f"Built {OUT_SQLITE} ({os.path.getsize(OUT_SQLITE)/1e6:.2f} MB)!")
print(f"PanDarkDB v1.1 DATA BUILD COMPLETE: {len(ncorfs)} dark ORFs + {len(te_orfs)} TE ORFs = {len(ncorfs)+len(te_orfs)} total ORFs!")
