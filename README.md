# PanDarkDB

**Human Pangenome Variation of Dark-Genome Elements and Transposons**

- **Live site:** https://dmworstell.github.io/PanDarkDB/
- **Sister epitope finder:** https://dmworstell.github.io/DarkEpi/
- **Current release build:** `2026-12-18` (pre-alpha research build; see [`docs/data/manifest.json`](docs/data/manifest.json) for record units, exact counts, cohort definitions, and SHA-256 checksums).

## What PanDarkDB Measures

Reference annotation, insertion presence, proviral structure, and intact coding sequence are distinct measures and are reported with explicit cohort denominators rather than pooled.

### Three HPRC Cohort Series

| Series | Donors / Assemblies | Haplotypes | Scope & Overlap |
| --- | --- | --- | --- |
| **Broader TE & domain survey** | **377 donors** (`368` superpopulation-assigned: AFR `127`, EAS `76`, SAS `61`, EUR `54`, AMR `50`; **`9` unassigned**) | Up to `754` autosomal (`561` chrX, `190` chrY; sex-gated) | HPRC Release 2-3 phased assemblies (`690` R3 + `64` R2; HG002 normalized). Non-HML-2 strict-ATG (`met_to_stop`) ORFs `>= 100 aa` matching a Pfam-A domain via HMMER, tiered into `INTACT_FULL`, `PARTIAL_ORF`, and `DOMAIN_FRAGMENT`. All `261` legacy automated HML-2 Pfam rows and `13` pure cross-sex artifact rows were removed to `rebuild_20261217_audit_removed_orfs.json.gz`. |
| **HML-2 754-hap KCON authority** | **377 donors** (`232` overlap the 293-donor manuscript frame) | Up to `754` autosomal (`561` chrX, `190` chrY) | Sole authoritative HML-2 caller (`orf_analysis_rec8467.py`, corrected Rec exon-2 `8410..8467`, paired with DNA-verified structure classification against `type2_KCON.fa`: full-length `prv >= 6 kb` internal, `delp` / `rem` split for `2–6 kb`). Covers `117` loci (`97` CHM13 canonical + `5` GRCh38-native canonical + `15` non-ref HML-2 candidates). |
| **Artifact-filtered HML-2 structural series** | **292 donors** (`293`-donor frame = `232` overlapping HPRC-377 + `61` HGSVC3-only) | `584` autosomal | Artifact-filtered HML-2 structural state (`pre`, `sltr`, `prv`, `delp`, `rem`, `unk`, copy number) and canonical full-length translation routes across proviral alleles, retained for exact manuscript parity. Covers `103` structural summaries: **`99` localized structural summaries** (`21` with both proviral and solo-LTR calls) plus **`4` unlocalized record buckets** excluded from the 99-record denominator (`8p23.1`, `Yq11.23`, `acro_type1`, `acro_type2`). |
| **HPRC Release 2 graph & ncORF series** | **231 diploid assemblies** | `462` (`463` incl. CHM13; up to `346` chrX, `116` chrY) | HPRC Release 2 minigraph-cactus wave VCF full-span structural variation and GENCODE Phase-I Ribo-seq ORF genotyping. |

Paired examples in the 292-donor structural series:
- **HML-2 1q22 (`K102`, `ERVK-7`):** `581` provirus and `3` solo-LTR of `584` autosomal haplotypes; canonical `gag` ORF on `223` of `581` proviral alleles (`38.4%`) in the 292-donor series, and `286` of `751` (`38.1%`) under the authoritative 754-haplotype KCON `Rec 8467` caller (`751` provirus + `3` solo-LTR).
- **HML-2 8q11.23 (`HML-2_8q11.23_new`):** `1` provirus and `583` solo-LTR of `584` autosomal haplotypes.

### Fiber-seq Single-Molecule Chromatin (HPRC Release 2 FIRE)

Called across `39` primary HPRC LCL donors (`78` haplotypes; `fire_coverage >= 4`, `>= 20%` open fibers). Pooled fiber percentage (for example `28.5%` at `1q22`) is displayed separately from called haplotype count (`20 of 78 haplotypes`) and donor count (`16 of 39 donors`), because pooled fiber fraction is a distinct quantity from `20 / 78 = 25.6%`.

## Catalog Counts & Deduplication (Build 2026-12-18)

The default browser view displays **77,031 catalog records** (matching `docs/data/manifest.json` and `docs/data/summary.json`, including `98` standalone classified tandem/segdup HERV arrays, with eight tables mirrored in `api/pandarkdb.sqlite`). While identifiers overlapping across files are counted once, a transcript, an overlapping TE, an ORF, and a regulatory annotation can share a physical interval; this total is therefore neither a count of distinct genomic loci nor the row count of a single SQLite table:

- **`hml2_322.json`:** **315** HML-2 records (`103` with 292-donor structural summaries: `99` localized, `4` unlocalized buckets; `38` multi-copy; `28` folded solo-LTRs; `104` loci embedded with `r754` KCON `Rec 8467` summaries covering `105` of `117` KCON source IDs because `HML-2_19p12d` [embedded, `trimmed_rerun`] and `DISCOV_HERV_K_chr19_22274441_22274442` share one row, plus `12` explicitly accounted-for unlinked IDs in `data_sources/audit_pass2_20261218_receipt.json` and `manifest.json`; ghost CHM13-coord `HML-2_8q24.3c` removed; legacy filename retained for existing links).
- **`hml2_rebuild_754hap.json.gz`:** **117** loci scored across `754` HPRC Rel. 2-3 haplotypes by `orf_analysis_rec8467.py` + DNA-verified structure classification (including `45` `unk > 0` audit and `232`-donor overlap parity).
- **`rm424_all_hml2_1259.json.gz`:** **1,259** GRCh38 primary HML-2 loci (`LTR5_Hs`/`LTR5A`/`LTR5B`/`HERVK-int`) from RepeatMasker `4.2.4` / patched `CONS-Dfam_4.0`, genotyped against HPRC v2.0 MC wave VCF, WashU MEI, and `hml2_scan` (`754` haps).
- **`nonref_herv_473.json.gz`:** **473** deduplicated non-reference retroelement clusters (`59` HML-2, `45` other HERV/LTR, `369` net-new Rel. 3 LINE-1; labeled by `cls`).
- **`docs/data/shards/`:** Genome-wide RepeatMasker `4.2.4` / patched `CONS-Dfam_4.0` chromosome shards (`558,279` stitched HERV/LTRs [`523,082` primary] and `5,777,551` total TE rows; `52` `.json.gz` files + `te_vocab.json`, `99 MB` total, largest file `6.5 MB`).
- **`te_loci.json.gz`:** **9,358** TE structural loci pre-deduplication (`2,379` `retro.hg38.v1` + `284` UCSC GRCh38 `rmsk` validated; `185` folded solo-LTRs; ghost `HML-2_8q24.3c` removed). **185** identifiers also appear in `hml2_322.json` and are counted once in the browser (`9,173` unique additions).
- **`te_orfs_16013.json.gz`:** **13,904** optional non-HML-2 per-ORF Pfam-verified TE records (`0` withheld denominators; `0` HML-2 rows; separate opt-in layer, not included in the `77,031` default catalog record count; legacy filename retained).
- **`poly_traits.json.gz`:** **2,432** polymorphic retroelement traits with 1KGP 30x LD tagging.
- **`line1_catalog.json.gz`:** **4,913** coding LINE-1 loci (`1,341` dual-intact retrotransposition-competent).
- **`mei_alu_sva.json.gz`:** **14,790** HGSVC3 polymorphic mobile-element insertions/deletions.
- **`mirnas_1918.json.gz`:** **1,918** human miRNA loci.
- **`lncrna_te_exons.json.gz`:** **28,668** GENCODE v50 lncRNA genes with TE-exon overlaps (intersected against RepeatMasker `4.2.4`).
- **`pseudogenes_te.json.gz`:** **14,466** GENCODE v50 pseudogenes with TE-exon overlaps.
- **`ncorfs.json.gz`:** **7,391** non-canonical ORF track records (`7,380` distinct IDs; `11` IDs appear in two tracks and are preserved using a composite primary key `PRIMARY KEY (id, track)` in SQLite).
- **`noncoding_1992.json.gz`:** **1,992** non-coding dark transcripts (`1,856` overlap `lncrna_te_exons` or `pseudogenes_te` and are counted once in the browser; `136` unique additions).
- **`tandem_754hap_locus_summary.json.gz`:** **228** evaluated tandem/segdup HERV candidate loci (`168` classified arrays: `70` attached to existing HML-2/TE catalog records and `98` standalone browser entries; `4` T2T-CHM13-only `TH_001`–`TH_004` kept separate from hg38 exports).
- **`docs/data/expr/`:** GENCODE v50 + RepeatMasker `4.2.4` `recount3` coverage TPM atlas (`1,177,387` indexed features across `111` groups: `54` GTEx v8 + `33` TCGA tumor + `24` TCGA matched normal; `28,858` samples), `1,259` full 111-group HML-2 matrices, `417,814` exonized TE–transcript links (`232,327` resolved TE IDs in `exonized_te_meta.json.gz`, `27,921` TE IDs with row-level exact TSS matches), and cancer splicing junctions/cassettes (`65,221` retro, `50,564` non-TE `n>=5`, `14,669` cassettes; note `gc49_ann`, `gc49_tx_names`, `gc49_tx_ids`, `in_gc49`, and `out_gc49` are legacy compatibility field names populated from GENCODE v50 `merged_v50`, verified against `merged_v50` counts `8,817` / `50,564` / `2,414` / `2,219`).
- **`public_kidney_medulla_herv_tpm.json.gz`:** Secondary 12-sample public kidney medulla vs. cortex dual-EM comparison (`STAR 2.7.11b + telescope_fast`, `PRJNA638927` 3+3 and `PRJNA878298` 3+3; `35,847` reference HERV/LTRs + `51` non-reference HERVs; built on legacy `GENCODE v49` secondary annotation, accessible under `Expression & Exons → Methods & QC`).
- **`epigenome_76.json`:** **76** epigenome/chromatin leads (PacBio 5mC, Fiber-seq FIRE, Hi-C, Kinnex long-read RNA).
- **`gwas_qtl_441.json`:** **441** GWAS/MAGE eQTL and sQTL links.
- **`sololtr_217.json`:** **213** archived polymorphic solo-LTR records, all folded into `hml2_322.json` (`28`) and `te_loci.json.gz` (`185`); retained for backward compatibility.
- **Orthogonal sequencing-depth copy number:** `hml2_depth_cnv.json` (`40` HML-2 loci) and `segdup_depth_cnv.json.gz` (`874` GRCh38-placed segdup loci across 1KGP `n = 3,202`, HGSVC3 HiFiCNV `n = 39`, and HPRC Winnowmap PacBio HiFi `n = 16`).

## Local REST API

```bash
python3 api/server.py --port 8010
curl "http://127.0.0.1:8010/api/health"    # queries live SQLite COUNT(*) vs manifest.json
curl "http://127.0.0.1:8010/api/manifest"  # dated release manifest and SHA-256 checksums
curl "http://127.0.0.1:8010/api/noncoding?biotype=lincRNA&limit=20"
curl "http://127.0.0.1:8010/api/ncorfs?q=ERVV-2"
curl "http://127.0.0.1:8010/api/te_orfs?poly=1&limit=20"
```

`/api/health` queries live `COUNT(*)` from every table in `api/pandarkdb.sqlite` and checks parity against `docs/data/manifest.json` (`ncorfs=7,391`, `te_loci=9,358`, `te_orfs=13,904`, `poly_traits=2,432`, `noncoding_genes=1,992`, `epigenome=76`, `hml2_all_grch38=1,259`, `nonref_herv=473`). Additional read-only paginated endpoints (`limit` up to `10,000`, `offset`) expose `/api/hml2_all`, `/api/nonref_herv`, `/api/shards/herv`, `/api/shards/te`, `/api/expr/groups`, `/api/expr/search`, `/api/expr/locus`, `/api/expr/junctions`, `/api/expr/exonized` (searchable by gene, transcript, or TE name), `/api/tandem_herv` (`poly_only=1` matches the `105` classified `*_POLYMORPHIC` arrays; `unit_var_only=1` includes all `106` loci with `min_n_units != max_n_units`, adding `COMPLEX_OR_OTHER_SV` 0–1 locus `TH_124_MER4_HERV4_chr3_50304k`), `/api/kidney_medulla`, and `/api/files/<relpath>`.

## Reproducible Release Build & Tests

```bash
python3 scripts/rebuild_manifest_and_sqlite.py
node --check docs/js/app.js
python3 -m unittest discover -s tests -v
```

## License & Data Permissions

Code: MIT. Curated PanDarkDB summary tables: CC-BY 4.0. Upstream public datasets (HPRC Releases 2-3, HGSVC3, 1KGP 30x, RepeatMasker `4.2.4` / patched `CONS-Dfam_4.0`, UCSC GRCh38 cytoBand, `retro.hg38.v1`, GENCODE v50 [active] and v49 [secondary kidney dual-EM], ENCODE v3, GTEx v8 and TCGA open-access `recount3` summary TPM, Burn et al. 2022 *PLOS Biology*, Fiber-seq FIRE compendium, GWAS Catalog, MAGE) remain subject to their respective upstream terms. Coffin Lab, Tufts University.
