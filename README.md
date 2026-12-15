# PanDarkDB

**Human Pangenome Variation of Dark-Genome Elements and Transposons**

Live site: https://dmworstell.github.io/PanDarkDB/
Sister epitope finder: https://dmworstell.github.io/DarkEpi/

## What PanDarkDB Does (GRCh38 · Alpha Prototype)

- **Lookup & Batch Check:** Search a single element or paste a list of HERVs, LINE-1s, solo-LTRs, non-canonical ORFs, dark-genome loci, or `chr:start-end` / BED intervals to immediately see whether each element varies across human populations, how it varies (structural polymorphism, ancestry divergence, ORF restoration/loss, regulatory/epigenome shift), and whether short-read SNPs tag it.
- **Unified Element Catalog (Coding + Non-Coding):**
  - **9,988 retroelement & TE structural loci** + **322 HML-2 reference elements** across **754 HPRC Release 2+3 haplotypes (377 donors)** (`5,237` LINE-1, `4,250` HERV, `501` other retrotransposons/LTRs; `2,489` polymorphic traits with 1KGP 30× LD tagging).
  - **Non-coding & regulatory elements:** **217 purified polymorphic solo-LTRs**, **76 epigenome/chromatin leads** (PacBio 5mC methylation, Fiber-seq FIRE chromatin accessibility, Hi-C TAD insulation, Kinnex long-read RNA), **441 GWAS/MAGE eQTL & sQTL links**, and **1,992 non-coding dark-genome loci** (`lincRNA`, `antisense`, `pseudogenes`, `TEC`).
  - **Coding dark ORFs:** All **7,264 GENCODE Phase-I Ribo-seq ORFs** genotyped across HPRC Release 2 (`462` autosome / `346` chrX / `116` chrY haplotypes), **28 HPRC non-reference & polymorphic TE insertion ORFs**, **75 pan-cancer nuORFdb ORFs**, **24 radiation-induced ORFs**, and all **16,013 Pfam-verified TE ATG-ORFs** (`6,165` rescued relative to GRCh38).
- **Cluster Expansion Ready:** `pipeline/expand_noncoding_lncrna_and_alu_sva.sbatch` is ready to run on Tufts Pax SLURM for genome-wide RepeatMasker `Alu`/`SVA`/non-coding MEI SVs and all ~19,000 GENCODE lncRNAs.

## Local REST API

```bash
python3 api/server.py --port 8010
curl "http://127.0.0.1:8010/api/noncoding?biotype=lincRNA&limit=20"
curl "http://127.0.0.1:8010/api/ncorfs?q=ERVV-2"
curl "http://127.0.0.1:8010/api/te_orfs?poly=1&limit=20"
```

## Custom Logo

Drop a custom SVG or PNG mark at `docs/img/logo.svg` and uncomment the `<img>` line inside `.wordmark` in `docs/index.html`.

## License

Code: MIT · Data: CC-BY 4.0 · Coffin Lab, Tufts University.
