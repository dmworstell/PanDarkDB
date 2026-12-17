# PanDarkDB

**Human Pangenome Variation of Dark-Genome Elements and Transposons**

- **Live site:** https://dmworstell.github.io/PanDarkDB/
- **Sister epitope finder:** https://dmworstell.github.io/DarkEpi/
- **Current release build:** `2026-12-17` (pre-alpha research build; see [`docs/data/manifest.json`](docs/data/manifest.json) for record units, exact counts, cohort definitions, and SHA-256 checksums).

## What PanDarkDB Measures

Reference annotation, insertion presence, proviral structure, and intact coding sequence are distinct measures and are reported with explicit cohort denominators rather than pooled.

### Three HPRC Cohort Series

| Series | Donors / Assemblies | Haplotypes | Scope & Overlap |
| --- | --- | --- | --- |
| **Broader TE & domain survey** | **377 donors** (`368` superpopulation-assigned: AFR `127`, EAS `76`, SAS `61`, EUR `54`, AMR `50`; **`9` unassigned**) | Up to `754` autosomal (`560` chrX, `189` chrY) | HPRC Release 2-3 phased assemblies. Strict-ATG (`met_to_stop`) ORFs `>= 100 aa` matching a Pfam-A domain via HMMER (`n_int` = haplotypes with a passing Pfam-verified ORF, not necessarily full canonical length; `n_res` = haplotypes where `eff_ref = max(ref_core_aa, ref_pad_aa) == 0` or `orf_aa_len >= 1.15 * eff_ref` and `orf_aa_len - eff_ref >= 30 aa`). |
| **Artifact-filtered HML-2 structural series** | **292 donors** (HPRC artifact-filtered panel; donor-level overlap with the 377-donor panel is not asserted here without a published per-donor intersection) | `584` autosomal | Artifact-filtered HML-2 structural state (`pre`, `sltr`, `prv`, `delp`, `rem`, `unk`, copy number) and canonical full-length translation routes across proviral alleles. Covers `103` structural summaries: **`99` localized structural summaries** (`21` with both proviral and solo-LTR calls) plus **`4` unlocalized record buckets** excluded from the 99-record denominator (`8p23.1`, `Yq11.23`, `acro_type1`, `acro_type2`). |
| **HPRC Release 2 graph & ncORF series** | **231 diploid assemblies** | `462` (`463` incl. CHM13; up to `346` chrX, `116` chrY) | HPRC Release 2 minigraph-cactus wave VCF full-span structural variation and GENCODE Phase-I Ribo-seq ORF genotyping. |

Paired examples in the 292-donor structural series:
- **HML-2 1q22 (`K102`, `ERVK-7`):** `581` provirus and `3` solo-LTR of `584` autosomal haplotypes; canonical `gag` ORF on `223` of `581` proviral alleles. In the separate 377-donor domain survey (single-frame 754-haplotype denominators including split `hg002v1` mat/pat): `751` of `754` scored haplotypes carry a passing Pfam-verified `gag` ATG-ORF (`ref_core_max_aa = 434 aa`), and `295` of `751` meet the restoration length rule (`>= 500 aa`).
- **HML-2 8q11.23 (`HML-2_8q11.23_new`):** `1` provirus and `583` solo-LTR of `584` autosomal haplotypes.

### Fiber-seq Single-Molecule Chromatin (HPRC Release 2 FIRE)

Called across `39` primary HPRC LCL donors (`78` haplotypes; `fire_coverage >= 4`, `>= 20%` open fibers). Pooled fiber percentage (for example `28.5%` at `1q22`) is displayed separately from called haplotype count (`20 of 78 haplotypes`) and donor count (`16 of 39 donors`), because pooled fiber fraction is a distinct quantity from `20 / 78 = 25.6%`.

## Catalog Counts & Deduplication (Build 2026-12-17)

The default browser view displays **65,669 catalog records** (matching `docs/data/manifest.json` and `docs/data/summary.json`, with six tables mirrored in `api/pandarkdb.sqlite`). While identifiers overlapping across files are counted once, a transcript, an overlapping TE, an ORF, and a regulatory annotation can share a physical interval; this total is therefore neither a count of distinct genomic loci nor the row count of a single SQLite table:

- **`hml2_322.json`:** **316** HML-2 records (`103` with structural summaries: `99` localized structural summaries, `4` unlocalized buckets; `38` multi-copy; includes `28` folded solo-LTRs; legacy filename retained for existing links).
- **`te_loci.json.gz`:** **9,359** TE structural loci pre-deduplication (`2,379` `retro.hg38.v1` + `284` UCSC GRCh38 `rmsk` validated; includes `185` folded solo-LTRs). **186** identifiers also appear in `hml2_322.json` and are counted once in the browser (`9,173` unique additions).
- **`te_orfs_16013.json.gz`:** **15,052** optional per-ORF Pfam-verified TE records (separate opt-in layer, not included in the `65,669` default catalog record count; legacy filename retained).
- **`poly_traits.json.gz`:** **2,432** polymorphic retroelement traits with 1KGP 30x LD tagging.
- **`line1_catalog.json.gz`:** **4,913** coding LINE-1 loci (`1,341` dual-intact retrotransposition-competent).
- **`mei_alu_sva.json.gz`:** **14,790** HGSVC3 polymorphic mobile-element insertions/deletions.
- **`mirnas_1918.json.gz`:** **1,918** human miRNA loci.
- **`lncrna_te_exons.json.gz`:** **17,277** GENCODE v46 lncRNA genes with TE-exon overlaps.
- **`pseudogenes_te.json.gz`:** **14,699** GENCODE v46/v26 pseudogenes with TE-exon overlaps.
- **`ncorfs.json.gz`:** **7,391** non-canonical ORF track records (`7,380` distinct IDs; `11` IDs appear in two tracks and are preserved using a composite primary key `PRIMARY KEY (id, track)` in SQLite).
- **`noncoding_1992.json.gz`:** **1,992** non-coding dark transcripts (`1,963` overlap `lncrna_te_exons` or `pseudogenes_te` and are counted once in the browser; `29` unique additions).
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

`/api/health` queries live `COUNT(*)` from every table in `api/pandarkdb.sqlite` and checks parity against `docs/data/manifest.json` (`ncorfs=7,391`, `te_loci=9,359`, `te_orfs=15,052`, `poly_traits=2,432`, `noncoding_genes=1,992`, `epigenome=76`).

## Reproducible Release Build & Tests

```bash
python3 scripts/rebuild_manifest_and_sqlite.py
node --check docs/js/app.js
python3 -m unittest discover -s tests -v
```

## License & Data Permissions

Code: MIT. Curated PanDarkDB summary tables: CC-BY 4.0. Upstream public datasets (HPRC Releases 2-3, HGSVC3, 1KGP 30x, UCSC GRCh38 RepeatMasker/cytoBand, `retro.hg38.v1`, GENCODE v26/v46, ENCODE v3, GTEx v8 open-access summary TPM, Burn et al. 2022 *PLOS Biology*, Fiber-seq FIRE compendium, GWAS Catalog, MAGE) remain subject to their respective upstream terms. Coffin Lab, Tufts University.
