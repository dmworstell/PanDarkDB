# PanDarkDB

**Human Pangenome Database of Non-Canonical ORFs, Retroelements, and Transposable Element Structural Variation**

- **Live Web App (GitHub Pages):** https://dmworstell.github.io/PanDarkDB/ *(zero login, open access)*
- **Sister Translational Epitope Server:** [DarkEpi](https://dmworstell.github.io/DarkEpi/) ([`dmworstell/DarkEpi`](https://github.com/dmworstell/DarkEpi))

## Overview

Standard linear human reference genomes (GRCh38) omit polymorphic transposable elements (TEs), provirus-vs-solo-LTR recombinations, active LINE-1 loci, and non-reference dark-genome open reading frames (ORFs). **PanDarkDB** unifies haplotype-resolved structural and coding variation across **377 donors (754 phased HPRC Release 2 + 3 haplotypes)** and **462 HPRC Release 2 dark-genome ncORF haplotypes**:

| Track | Scope | Key Content |
| :--- | :--- | :--- |
| **Master TE & Retroelement Loci** | `9,988` GRCh38 loci (`754` haps) | `5,237` LINE-1, `4,250` HERVs (`322` updated HML-2), `448` other retrotransposons, `42` domesticated `Metaviridae`, `11` other LTR |
| **Pfam-Verified TE ATG-ORFs** | `16,013` features (`8.73M` records) | **`6,165` GRCh38-disrupted or reference-absent ORFs rescued** in donor haplotypes |
| **Polymorphic TE & ORF PopGen** | `2,489` traits (`5` superpopulations) | AFR/AMR/EAS/EUR/SAS AFs, global & pairwise Hudson `F_ST`, exact autosomal HWE, `1KGP 30×` tag-SNP `r²` (`1,775` GOLD, `389` UNTAGGED long-read-only), `441` GWAS/MAGE QTL links |
| **Active LINE-1 & Solo-LTRs** | `4,913` L1 (`1,341` RC) + `217` solo-LTRs | Dual-intact `ORF1p + ORF2p` replication-competent L1s; purified solo-LTRs with PacBio 5mC methylation polarity & ENCODE cCREs |
| **Dark-Genome ncORFs & Aim (a)** | `390` ORFs (`462` haps) | GENCODE Phase-I Ribo-seq, `nuORFdb` pan-cancer, Aim (a1) HPRC non-reference restorations/fusions (`RP4-718J7.4` `-7 bp` `120 aa`, `RP4-566L20.1` `102 aa`), Aim (a2) polymorphic `Alu` insertion ORFs (`XXbac-BPG254F23.7`), and radiation-inducible `ERVV-2` / GBM dark matter |
| **Custom Proteomics FASTA Builder** | Browser + REST API | One-click download of Swiss-Prot-audited HPRC-augmented proteomics FASTAs (Comet / MSFragger / MaxQuant ready) |

## Local Development & REST API

```bash
# 1. Serve the static web app locally
python3 -m http.server 8001 --directory docs

# 2. Run the optional SQLite REST API
python3 api/server.py --port 8010
curl "http://127.0.0.1:8010/api/ncorfs?q=RP4-718J7.4"
curl "http://127.0.0.1:8010/api/traits?min_fst=0.25&tag_tier=UNTAGGED"
```

## Repository Structure

- `docs/` — GitHub Pages static web application (`index.html`, `css/`, `js/`, `data/*.json`, `data/*.json.gz`, `data/pandark_hprc_proteomics.fasta`)
- `api/` — Zero-dependency SQLite-backed REST API (`server.py` + `pandarkdb.sqlite` build script)
- `scripts/build_pandarkdb.py` — Reproducible data builder from Pan-HERV v1.0 and HPRC Release 2 ncORF tables
- `pipeline/expand_all_ncorfs_and_tes.sbatch` — SLURM array template for genome-wide SV/TE + GENCODE/nuORFdb expansion on HPC

## License

Code is released under the MIT License; curated reference data tables are released under CC-BY 4.0.
