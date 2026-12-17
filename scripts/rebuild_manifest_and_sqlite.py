#!/usr/bin/env python3
"""
Rebuild PanDarkDB summary.json, api/pandarkdb.sqlite, and dated docs/data/manifest.json
directly from the live static files in docs/data/ (single source of truth).
"""
import gzip
import hashlib
import json
import os
import re
import sqlite3
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
SQLITE_PATH = os.path.join(ROOT, "api", "pandarkdb.sqlite")
BUILD_DATE = "2026-12-17"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(name):
    p = os.path.join(DATA, name)
    if name.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def compute_release_short_id():
    """Deterministic 8-hex-char release ID covering all data files and UI assets (without circular stamps)."""
    h = hashlib.sha256()
    for fname in sorted(os.listdir(DATA)):
        if fname in ("manifest.json", "summary.json"):
            continue
        fp = os.path.join(DATA, fname)
        if os.path.isfile(fp):
            h.update(f"data/{fname}:{sha256_file(fp)}\n".encode("utf-8"))
    for rel in ("index.html", os.path.join("css", "style.css"), os.path.join("js", "app.js")):
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            with open(fp, "r", encoding="utf-8") as fh:
                txt = fh.read()
            txt = re.sub(r"(\?(?:r=[0-9a-f]{8}|t=[0-9]+))", "?r=__REL__", txt)
            txt = re.sub(r"(const PAN_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", r"\1__REL__\2", txt)
            h.update(f"ui/{rel}:{hashlib.sha256(txt.encode('utf-8')).hexdigest()}\n".encode("utf-8"))
    return h.hexdigest()[:8]


def stamp_ui_assets(short_id, release_id):
    for rel in ("index.html", os.path.join("js", "app.js")):
        fp = os.path.join(DOCS, rel)
        if not os.path.isfile(fp):
            continue
        with open(fp, "r", encoding="utf-8") as fh:
            orig = fh.read()
        updated = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", f"?r={short_id}", orig)
        if rel.endswith("app.js"):
            updated = re.sub(
                r"(const PAN_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])",
                rf"\g<1>{release_id}\2",
                updated,
            )
        if updated != orig:
            with open(fp, "w", encoding="utf-8") as fh:
                fh.write(updated)
def count_fasta(path):
    n = 0
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                n += 1
    return n


def rebuild_sqlite(ncorfs, te_loci, te_orfs, poly_traits, noncoding, epigenome):
    if os.path.exists(SQLITE_PATH):
        os.remove(SQLITE_PATH)
    conn = sqlite3.connect(SQLITE_PATH)
    cur = conn.cursor()

    cur.executescript("""
    CREATE TABLE ncorfs (
        id TEXT NOT NULL, track TEXT NOT NULL, orf_class TEXT, sym TEXT, ensg TEXT, chrom TEXT,
        start INTEGER, end INTEGER, strand TEXT, aa_len INTEGER, ref_aa INTEGER, start_codon TEXT,
        intact_pct REAL, refprot_pct REAL, afr REAL, amr REAL, eas REAL, eur REAL, sas REAL,
        max_gap REAL, sv INTEGER, edits TEXT, cancer TEXT, gtex REAL, seq TEXT,
        PRIMARY KEY (id, track)
    );
    CREATE TABLE te_loci (
        locus_id TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
        element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, ref_state TEXT,
        n_haps INTEGER, presence_freq REAL, n_provirus INTEGER, n_solo_ltr INTEGER,
        n_pfam_features INTEGER, features TEXT, top_af REAL, top_fst REAL, top_r2 REAL,
        any_gwas INTEGER, any_qtl INTEGER
    );
    CREATE TABLE te_orfs (
        record_uid TEXT PRIMARY KEY,
        locus_id TEXT, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
        element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, feature TEXT, domain TEXT,
        ref_aa INTEGER, modal_aa INTEGER, max_aa INTEGER, n_intact INTEGER, total_haps INTEGER,
        intact_freq REAL, denom_source TEXT, denom_flag TEXT, nh_753_ref INTEGER, denom_note TEXT,
        n_restored INTEGER, n_lost INTEGER, is_poly INTEGER,
        af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL, global_fst REAL
    );
    CREATE TABLE poly_traits (
        trait_id TEXT PRIMARY KEY, locus_id TEXT, category TEXT, chrom TEXT, start INTEGER, end INTEGER,
        element_class TEXT, family TEXT, subfamily TEXT, feature TEXT, allele_def TEXT,
        af_all REAL, af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
        global_fst REAL, pop_spec TEXT, tag_snp TEXT, tag_r2 REAL, tag_tier TEXT,
        n_gwas INTEGER, top_gwas TEXT, n_qtl INTEGER, top_qtl TEXT
    );
    CREATE TABLE noncoding_genes (
        ensg TEXT PRIMARY KEY, sym TEXT, biotype TEXT, has_ribo INTEGER, chrom TEXT,
        start INTEGER, end INTEGER, strand TEXT, bp INTEGER, gtex_som_med REAL,
        gtex_max_tis TEXT, gtex_testis REAL, tcga_norm_p90 REAL, best_cancer TEXT,
        best_pct REAL, top_cancers TEXT
    );
    CREATE TABLE epigenome (
        modality TEXT, trait_id TEXT, element_class TEXT, family TEXT, subfamily TEXT,
        chrom TEXT, pos INTEGER, af_all REAL, effect_size REAL, pval TEXT, qval TEXT, notes TEXT
    );
    """)

    cur.executemany(
        "INSERT INTO ncorfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("id"), x.get("track") or "", x.get("cls"), x.get("sym"), x.get("ensg"),
                x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("aa"), x.get("ref_aa"),
                x.get("sc"), x.get("intact"), x.get("refprot"), x.get("afr"), x.get("amr"),
                x.get("eas"), x.get("eur"), x.get("sas"), x.get("gap"), x.get("sv"),
                x.get("edits"), x.get("cancer"), x.get("gtex"), x.get("seq"),
            )
            for x in ncorfs
        ],
    )
    cur.executemany(
        "INSERT INTO te_loci VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("id"), x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("cls"),
                x.get("fam"), x.get("sub"), x.get("gn"), x.get("rs"), x.get("nh"), x.get("pf"),
                x.get("prv"), x.get("sltr"), x.get("nf"), x.get("ft"), x.get("af"), x.get("fst"),
                x.get("r2"), x.get("gw"), x.get("qtl"),
            )
            for x in te_loci
        ],
    )
    cur.executemany(
        "INSERT INTO te_orfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("uid") or f"teorf:{x.get('lid')}:{x.get('ft')}:{x.get('c')}:{x.get('s')}-{x.get('e')}:{x.get('st') or '.'}",
                x.get("lid"), x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("cls"),
                x.get("fam"), x.get("sub"), x.get("gn"), x.get("ft"), x.get("dom"),
                x.get("ref_aa"), x.get("mod_aa"), x.get("max_aa"), x.get("n_int"), x.get("nh"),
                x.get("freq"), x.get("nh_src"), x.get("nh_flag"), x.get("nh_753"), x.get("nh_note"),
                x.get("n_res"), x.get("n_lost"), x.get("poly"), x.get("afr"), x.get("amr"),
                x.get("eas"), x.get("eur"), x.get("sas"), x.get("fst"),
            )
            for x in te_orfs
        ],
    )
    cur.executemany(
        "INSERT INTO poly_traits VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("tid"), x.get("lid"), x.get("cat"), x.get("c"), x.get("s"), x.get("e"),
                x.get("cls"), x.get("fam"), x.get("sub"), x.get("ft"), x.get("def"),
                x.get("af"), x.get("afr"), x.get("amr"), x.get("eas"), x.get("eur"), x.get("sas"),
                x.get("fst"), x.get("pspec"), x.get("tag"), x.get("r2"), x.get("ttier"),
                x.get("ngw"), x.get("tgw"), x.get("nqtl"), x.get("tqtl"),
            )
            for x in poly_traits
        ],
    )
    cur.executemany(
        "INSERT INTO noncoding_genes VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("ensg"), x.get("sym"), x.get("bt"), x.get("ribo"), x.get("c"),
                x.get("s"), x.get("e"), x.get("st"), x.get("bp"), x.get("gtex"),
                x.get("gtis"), x.get("tes"), x.get("tnorm"), x.get("bc"), x.get("bpct"),
                x.get("top"),
            )
            for x in noncoding
        ],
    )
    cur.executemany(
        "INSERT INTO epigenome VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("mod"), x.get("tid"), x.get("cls"), x.get("fam"), x.get("sub"),
                x.get("c"), x.get("pos"), x.get("af"), x.get("eff"), x.get("p"),
                x.get("q"), x.get("notes"),
            )
            for x in epigenome
        ],
    )

    cur.executescript("""
    CREATE INDEX idx_te_chrom ON te_loci(chrom, start);
    CREATE INDEX idx_te_fam ON te_loci(family);
    CREATE INDEX idx_teorf_lid ON te_orfs(locus_id);
    CREATE INDEX idx_tr_fst ON poly_traits(global_fst);
    CREATE INDEX idx_nc_id ON ncorfs(id);
    CREATE INDEX idx_nc_sym ON ncorfs(sym);
    CREATE INDEX idx_nc_cls ON ncorfs(orf_class);
    CREATE INDEX idx_ncg_sym ON noncoding_genes(sym);
    CREATE INDEX idx_ncg_bt ON noncoding_genes(biotype);
    """)
    conn.commit()
    conn.close()


def main():
    donors = load_json("donors_377.json")
    hml2 = load_json("hml2_322.json")
    te_loci = load_json("te_loci.json.gz")
    te_orfs = load_json("te_orfs_16013.json.gz")
    rescued = load_json("rescued_orfs.json.gz")
    poly_traits = load_json("poly_traits.json.gz")
    l1 = load_json("line1_catalog.json.gz")
    sololtr_raw = load_json("sololtr_217.json")
    gwas = load_json("gwas_qtl_441.json")
    epigenome = load_json("epigenome_76.json")
    ncorfs = load_json("ncorfs.json.gz")
    noncoding = load_json("noncoding_1992.json.gz")
    mei = load_json("mei_alu_sva.json.gz")
    mirna = load_json("mirnas_1918.json.gz")
    lncrna = load_json("lncrna_te_exons.json.gz")
    pseudogenes = load_json("pseudogenes_te.json.gz")
    fasta_cat = load_json("fasta_catalog.json")
    fiberseq = load_json("fiberseq_fire.json.gz")
    hap_div = load_json("hap_diversity.json.gz")
    hml2_depth = load_json("hml2_depth_cnv.json")
    segdup_depth = load_json("segdup_depth_cnv.json.gz")
    hml2_gtex = load_json("hml2_gtex_burn2022.json.gz")
    cytobands = load_json("cytobands_hg38.json")
    old_summary = load_json("summary.json")

    # Deduplication accounting matching docs/js/app.js
    hml2_ids = {x["id"] for x in hml2}
    te_overlap_hml2 = sum(1 for x in te_loci if x["id"] in hml2_ids)
    te_unique = len(te_loci) - te_overlap_hml2

    lnc_ensg = {(x.get("ensg") or "").split(".")[0] for x in lncrna}
    pg_ensg = {(x.get("ensg") or "").split(".")[0] for x in pseudogenes}
    ncg_overlap_lnc_or_pg = sum(
        1 for x in noncoding if ((x.get("ensg") or "").split(".")[0] in lnc_ensg or (x.get("ensg") or "").split(".")[0] in pg_ensg)
    )
    ncg_unique = len(noncoding) - ncg_overlap_lnc_or_pg

    browser_loci_total = (
        len(hml2) + te_unique + len(mei) + len(mirna) + len(lncrna) + len(pseudogenes) + len(ncorfs) + ncg_unique + len(epigenome)
    )

    # HML-2 CNV breakdown
    hml2_with_cnv = [x for x in hml2 if x.get("cnv")]
    hml2_phys = [x for x in hml2_with_cnv if x["cnv"].get("scope") == "physical_locus"]
    hml2_unloc = [x for x in hml2_with_cnv if x["cnv"].get("scope") != "physical_locus"]
    hml2_phys_dual = sum(1 for x in hml2_phys if (x["cnv"].get("prv") or 0) > 0 and (x["cnv"].get("sltr") or 0) > 0)
    hml2_multicopy = sum(1 for x in hml2_with_cnv if (x["cnv"].get("mc") or 0) > 0 or (x["cnv"].get("max_cp") or 0) > 1)
    hml2_folded_sl = sum(1 for x in hml2 if x.get("sl"))
    te_folded_sl = sum(1 for x in te_loci if x.get("sl"))

    # Donors breakdown
    sp_counts = Counter(d.get("sp") or "NA" for d in donors)
    donors_unassigned = sp_counts.get("NA", 0) + sp_counts.get("UNK", 0) + sp_counts.get("", 0)
    donors_assigned = len(donors) - donors_unassigned

    # MEI Alu+SVA count
    alu_sva_cnt = sum(1 for x in mei if (x.get("cls") or "").upper() in ("ALU", "SVA") or (x.get("sub") or "").upper().startswith(("ALU", "SVA")))

    # ncorfs breakdown
    ncorf_tracks = Counter(x.get("track") for x in ncorfs)
    ncorf_distinct_ids = len({x["id"] for x in ncorfs})
    ncorf_dup_ids = len(ncorfs) - ncorf_distinct_ids

    # TE classes / families / traits
    te_cls_counts = dict(sorted(Counter(x.get("cls") for x in te_loci).items()))
    te_fam_counts = dict(Counter(x.get("fam") for x in te_loci).most_common(12))
    trait_cat_counts = dict(sorted(Counter(x.get("cat") for x in poly_traits).items()))
    tag_tier_counts = dict(sorted(Counter(x.get("ttier") for x in poly_traits).items()))
    l1_rc_cnt = sum(1 for x in l1 if x.get("tier") == "FULL_DUAL_INTACT_RC")

    # Rebuild SQLite with composite PK on ncorfs(id, track)
    rebuild_sqlite(ncorfs, te_loci, te_orfs, poly_traits, noncoding, epigenome)

    # Verify SQLite row counts immediately
    conn = sqlite3.connect(SQLITE_PATH)
    sqlite_counts = {
        tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome")
    }
    conn.close()

    release_short_id = compute_release_short_id()
    release_id = f"{BUILD_DATE}-{release_short_id}"
    stamp_ui_assets(release_short_id, release_id)
    te_orfs_withheld = sum(1 for x in te_orfs if x.get("nh") is None)
    te_orfs_src_counts = dict(sorted(Counter(x.get("nh_src") or "unknown" for x in te_orfs).items()))

    # Rebuild summary.json (no fake semantic portal version; use build_date + content release_id)
    new_summary = {
        "build_date": BUILD_DATE,
        "release_id": release_id,
        "release_short_id": release_short_id,
        "status": "Pre-alpha research build",
        "cohorts": {
            "domain_survey_377": {
                "donors": len(donors),
                "superpopulation_assigned": donors_assigned,
                "superpopulation_unassigned": donors_unassigned,
                "superpopulation_counts": dict(sorted(sp_counts.items())),
                "max_autosomal_haplotypes": 754,
                "max_chrX_haplotypes": 560,
                "max_chrY_haplotypes": 189,
                "source": "HPRC Release 2-3 phased assemblies (Pan-HERV & retroelement pangenome survey)",
            },
            "hml2_structural_292": {
                "donors": 292,
                "autosomal_haplotypes": 584,
                "summaries_total": len(hml2_with_cnv),
                "localized_structural_summaries": len(hml2_phys),
                "physical_loci_dual_provirus_and_sololtr": hml2_phys_dual,
                "unlocalized_buckets_excluded": len(hml2_unloc),
                "unlocalized_bucket_ids": sorted(x.get("loc") or x["id"] for x in hml2_unloc),
                "source": "Artifact-filtered HPRC HML-2 structural & canonical translation-route series (exact donor-ID overlap with the 377-donor and 231-donor series is not asserted here without a published per-donor intersection)",
            },
            "hprc_r2_graph_231": {
                "diploid_assemblies": 231,
                "haplotypes": 462,
                "haplotypes_with_chm13": 463,
                "max_chrX_haplotypes": 346,
                "max_chrY_haplotypes": 116,
                "source": "HPRC Release 2 minigraph-cactus graph & GENCODE Phase-I Ribo-seq ORF genotyping",
            },
        },
        "counts": {
            "browser_catalog_records": browser_loci_total,
            "hml2_records": len(hml2),
            "hml2_with_structural_summary": len(hml2_with_cnv),
            "hml2_localized_structural_summaries": len(hml2_phys),
            "hml2_physical_dual_prv_sltr": hml2_phys_dual,
            "hml2_unlocalized_buckets": len(hml2_unloc),
            "hml2_multicopy_loci": hml2_multicopy,
            "te_loci": len(te_loci),
            "te_loci_overlapping_hml2_deduped": te_overlap_hml2,
            "te_loci_unique_in_browser": te_unique,
            "pfam_te_orfs_optional": len(te_orfs),
            "pfam_te_orfs_withheld_denom": te_orfs_withheld,
            "pfam_te_orfs_denom_sources": te_orfs_src_counts,
            "rescued_te_orfs": len(rescued),
            "poly_traits": len(poly_traits),
            "line1_coding": len(l1),
            "line1_rc": l1_rc_cnt,
            "sololtr_folded_total": len(sololtr_raw),
            "sololtr_folded_into_hml2": hml2_folded_sl,
            "sololtr_folded_into_te_loci": te_folded_sl,
            "mei_alu_sva_total": len(mei),
            "mei_alu_and_sva": alu_sva_cnt,
            "mirnas": len(mirna),
            "lncrnas": len(lncrna),
            "pseudogenes": len(pseudogenes),
            "noncoding_transcripts": len(noncoding),
            "noncoding_overlap_lnc_or_pg_deduped": ncg_overlap_lnc_or_pg,
            "noncoding_unique_in_browser": ncg_unique,
            "ncorf_records": len(ncorfs),
            "ncorf_distinct_ids": ncorf_distinct_ids,
            "ncorf_shared_id_across_tracks": ncorf_dup_ids,
            "gwas_qtl_links": len(gwas),
            "epigenome_leads": len(epigenome),
            "fasta_sequences": len(fasta_cat),
            "hml2_depth_cnv_loci": len(hml2_depth),
            "segdup_depth_cnv_loci": len(segdup_depth.get("loci", {})),
            "fiberseq_fire_loci": len(fiberseq.get("loci", {})),
        },
        "ncorf_tracks": dict(sorted(ncorf_tracks.items())),
        "sqlite_table_counts": sqlite_counts,
        "te_classes": te_cls_counts,
        "top_families": te_fam_counts,
        "tag_tiers": tag_tier_counts,
        "trait_categories": trait_cat_counts,
    }
    if "noncoding_biotypes" in old_summary:
        new_summary["noncoding_biotypes"] = dict(sorted(Counter(x.get("bt") for x in noncoding).items()))
    if "gencode_orf_types" in old_summary:
        new_summary["gencode_orf_types"] = old_summary["gencode_orf_types"]
    if "mechanistic_leads" in old_summary:
        new_summary["mechanistic_leads"] = old_summary["mechanistic_leads"]

    summary_path = os.path.join(DATA, "summary.json")
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(new_summary, f, indent=2)
        f.write("\n")

    # Build file manifest with exact counts, record units, releases, and SHA-256
    file_specs = {
        "hml2_322.json": ("HML-2 catalog record", "HML-2 pangenome catalog (GRCh38 / T2T-CHM13; 28 solo-LTRs folded in; filename retains legacy 322)", len(hml2)),
        "te_loci.json.gz": ("TE structural locus (pre-dedup)", "UCSC GRCh38 rmsk + retro.hg38.v1 + HPRC Rel. 2-3 (185 solo-LTRs folded in; 186 IDs overlap hml2_322.json)", len(te_loci)),
        "te_orfs_16013.json.gz": ("Pfam-verified TE ATG-ORF (optional layer)", "Pan-HERV HPRC Rel. 2-3 (377 donors / up to 754 haps; min 100 aa strict-ATG + Pfam; filename retains legacy 16013)", len(te_orfs)),
        "rescued_orfs.json.gz": ("GRCh38-disrupted rescued TE ORF", "Pan-HERV HPRC Rel. 2-3 reference-baseline rescue summary (len >= 1.15x ref AND >= 30 aa longer)", len(rescued)),
        "poly_traits.json.gz": ("polymorphic retroelement trait", "Pan-HERV HPRC Rel. 2-3 + 1KGP 30x LD tagging", len(poly_traits)),
        "line1_catalog.json.gz": ("LINE-1 locus", "Pan-HERV HPRC Rel. 2-3 LINE-1 catalog (1,341 dual-intact RC)", len(l1)),
        "sololtr_217.json": ("folded solo-LTR archive record", "Folded into hml2_322.json (28) and te_loci.json.gz (185); kept for backward compatibility (filename retains legacy 217)", len(sololtr_raw)),
        "mei_alu_sva.json.gz": ("polymorphic MEI (Alu/SVA/L1)", "HGSVC3 phased callset + ENCODE v3 cCRE / TFBS", len(mei)),
        "mirnas_1918.json.gz": ("human miRNA locus", "GENCODE / miRBase GRCh38 with RepeatMasker TE overlap & ENCODE v3", len(mirna)),
        "lncrna_te_exons.json.gz": ("lncRNA gene", "GENCODE v46 GRCh38 with TE-exon overlap & ENCODE v3", len(lncrna)),
        "pseudogenes_te.json.gz": ("pseudogene", "GENCODE v46 + v26 GRCh38 with TE-exon overlap & ENCODE v3", len(pseudogenes)),
        "ncorfs.json.gz": ("non-canonical ORF track record", "GENCODE Phase-I Ribo-seq (7,264) + nuORFdb (75) + Aim (a) (28) + RT-inducible (24); 7,380 distinct IDs (11 shared across 2 tracks)", len(ncorfs)),
        "noncoding_1992.json.gz": ("non-coding dark transcript", "GENCODE non-coding RNA summary (1,963 overlap lncRNA/pseudogene tables and are deduped in browser)", len(noncoding)),
        "epigenome_76.json": ("epigenome / chromatin lead", "HPRC PacBio 5mC, Fiber-seq FIRE, Hi-C, Kinnex long-read RNA", len(epigenome)),
        "gwas_qtl_441.json": ("GWAS / MAGE eQTL/sQTL link", "GWAS Catalog / MAGE eQTL & sQTL tagged via 1KGP 30x LD", len(gwas)),
        "donors_377.json": ("phased HPRC donor", "HPRC Release 2-3 (368 superpopulation-assigned + 9 unassigned)", len(donors)),
        "hap_diversity.json.gz": ("haplotype-level diversity summary", "HPRC Rel. 2-3 haplotype matrices for conditional stratification", len(hap_div.get("hml2", {})) + len(hap_div.get("poly", {}))),
        "fiberseq_fire.json.gz": ("locus Fiber-seq FIRE summary", "HPRC Rel. 2 Fiber-seq FIRE (39 primary LCL donors / 78 haplotypes)", len(fiberseq.get("loci", {}))),
        "hml2_depth_cnv.json": ("HML-2 depth-CNV locus", "Curated HML-2 read-depth CNV", len(hml2_depth)),
        "segdup_depth_cnv.json.gz": ("segdup locus depth-CNV summary", "1KGP (n=3,202) + HGSVC3 HiFiCNV (n=39) + HPRC Winnowmap HiFi (n=16)", len(segdup_depth.get("loci", {}))),
        "hml2_gtex_burn2022.json.gz": ("HML-2 GTEx v8 locus expression profile", "Burn et al. 2022 PLOS Biol (Telescope median TPM, n=13,812, 53 tissues)", len(hml2_gtex.get("median_tpm", {}))),
        "fasta_catalog.json": ("proteomics FASTA entry (JSON)", "HPRC non-ref & polymorphic dark-ORF proteomics FASTA", len(fasta_cat)),
        "pandark_hprc_proteomics.fasta": ("proteomics FASTA sequence", "HPRC non-ref & polymorphic dark-ORF proteomics FASTA", count_fasta(os.path.join(DATA, "pandark_hprc_proteomics.fasta"))),
        "cytobands_hg38.json": ("GRCh38 cytoband interval", "UCSC GRCh38 cytoBand", len(cytobands)),
        "summary.json": ("summary document", f"PanDarkDB build {BUILD_DATE} (generated from live docs/data/)", 1),
    }

    files_manifest = {}
    for fname in sorted(os.listdir(DATA)):
        if fname == "manifest.json":
            continue
        fp = os.path.join(DATA, fname)
        if not os.path.isfile(fp):
            continue
        unit, src, cnt = file_specs.get(fname, ("record", "PanDarkDB data bundle", None))
        files_manifest[fname] = {
            "record_unit": unit,
            "count": cnt,
            "source_and_release": src,
            "bytes": os.path.getsize(fp),
            "sha256": sha256_file(fp),
        }

    asset_sha256 = {}
    for rel in ("index.html", "css/style.css", "js/app.js"):
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            asset_sha256[rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}

    manifest = {
        "resource": "PanDarkDB",
        "build_date": BUILD_DATE,
        "release_id": release_id,
        "release_short_id": release_short_id,
        "status": "Pre-alpha research build",
        "license": {"code": "MIT", "curated_data": "CC-BY 4.0"},
        "cohorts": new_summary["cohorts"],
        "counts": new_summary["counts"],
        "deduplication_note": (
            f"Default browser catalog displays {browser_loci_total:,} catalog records (identifier-deduplicated across files, "
            f"NOT a count of distinct genomic loci or rows in a single SQLite table, because a transcript, an overlapping TE, "
            f"an ORF, and a regulatory annotation can share a physical interval): "
            f"{len(hml2)} HML-2 records ({len(hml2_with_cnv)} with structural summaries: {len(hml2_phys)} localized + {len(hml2_unloc)} unlocalized buckets) "
            f"+ {te_unique:,} TE loci ({len(te_loci):,} total minus {te_overlap_hml2} IDs overlapping hml2_322.json) "
            f"+ {len(mei):,} MEIs + {len(mirna):,} miRNAs + {len(lncrna):,} lncRNAs + {len(pseudogenes):,} pseudogenes "
            f"+ {len(ncorfs):,} ncORF records ({ncorf_distinct_ids:,} distinct IDs; {ncorf_dup_ids} appear in two tracks) "
            f"+ {ncg_unique} other ncRNAs ({len(noncoding):,} total minus {ncg_overlap_lnc_or_pg:,} overlapping lncRNA/pseudogene tables) "
            f"+ {len(epigenome)} epigenome leads. The optional {len(te_orfs):,} per-ORF TE rows (te_orfs_16013.json.gz) are separate. "
            f"All {len(sololtr_raw)} records in sololtr_217.json are folded into hml2_322.json ({hml2_folded_sl}) and te_loci.json.gz ({te_folded_sl})."
        ),
        "orf_calling_rules": {
            "domain_survey_377": (
                "Strict-ATG (met_to_stop) ORFs >= 100 aa matching a Pfam-A domain (HMMER) in each phased haplotype "
                "(pan_herv/orf/clean_release.py, split 754-haplotype frame). n_int counts haplotypes carrying at least one passing Pfam-verified ORF "
                "(not necessarily full canonical viral length). Callable denominators (nh) are re-aggregated in the exact same split 754-haplotype frame "
                "(data_sources/04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz; 752 haplotypes from pan_herv_orf_records_GRCh38.tsv with fail-closed "
                "presence_call excluding collapsed hg002v1#1, plus split hg002v1#mat and hg002v1#pat extraction manifests and clean_pfam_orfs). "
                "All 15,052 rows have exact single-frame denominators (0 withheld; nh_753_ref retains the legacy 753-haplotype catalog count where it differs). "
                "n_res (restoration call) counts haplotypes where eff_ref = max(ref_core_aa, ref_pad_aa) "
                "is 0, OR orf_aa_len >= 1.15 * eff_ref AND (orf_aa_len - eff_ref) >= 30 aa. "
                "For HML-2 1q22 gag, eff_ref = 434 aa, so restoration requires >= 500 aa (295 of 751 Pfam-ORF haplotypes; 751 of 754 scored)."
            ),
            "hml2_structural_292": (
                "Canonical full-length reading-frame and ribosomal-frameshift routes evaluated strictly across proviral alleles "
                "in the artifact-filtered 292-donor (584 autosomal haplotype) HML-2 series (e.g. 223 of 581 proviral alleles for 1q22 canonical gag)."
            ),
        },
        "sqlite": {
            "path": "api/pandarkdb.sqlite",
            "bytes": os.path.getsize(SQLITE_PATH),
            "sha256": sha256_file(SQLITE_PATH),
            "table_counts": sqlite_counts,
            "ncorfs_primary_key": ["id", "track"],
            "te_orfs_primary_key": ["record_uid"],
        },
        "source_tables": {
            "te_orf_754hap_singleframe_counts": {
                "path": "data_sources/04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz",
                "bytes": os.path.getsize(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")),
                "sha256": sha256_file(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")),
                "rows": 16013,
            },
        } if os.path.isfile(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")) else {},
        "assets": asset_sha256,
        "files": files_manifest,
    }

    with open(os.path.join(DATA, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")

    print(f"PanDarkDB manifest, summary.json, and SQLite rebuilt (release_id={release_id}):")
    print(f"  browser_deduplicated_loci: {browser_loci_total:,}")
    print(f"  hml2: {len(hml2)} (cnv={len(hml2_with_cnv)}, phys={len(hml2_phys)}, dual={hml2_phys_dual}, unloc={len(hml2_unloc)}, mc={hml2_multicopy})")
    print(f"  te_loci: {len(te_loci)} (overlap_hml2={te_overlap_hml2}, unique={te_unique})")
    print(f"  sololtr folded: {len(sololtr_raw)} (hml2={hml2_folded_sl}, te={te_folded_sl})")
    print(f"  donors: {len(donors)} (assigned={donors_assigned}, unassigned={donors_unassigned})")
    print(f"  sqlite_counts: {sqlite_counts}")
    print(f"  mei Alu+SVA: {alu_sva_cnt} / {len(mei)}")


if __name__ == "__main__":
    main()
