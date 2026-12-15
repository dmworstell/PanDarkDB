# PanDarkDB

**Human Pangenome Variation of Non-Canonical and Transposable Element ORFs**

Live site: https://dmworstell.github.io/PanDarkDB/
Sister epitope server: https://dmworstell.github.io/DarkEpi/

## Scope (v1.1 · GRCh38)

- **All 7,264 GENCODE Phase-I Ribo-seq ORFs** (`uORF`, `lncRNA`, `intORF`, `uoORF`, `dORF`, `processed_transcript`, `doORF`) genotyped across HPRC Release 2 phased haplotypes (462 autosomal, 346 chrX, 116 chrY) with per-superpopulation intactness (`AFR`, `AMR`, `EAS`, `EUR`, `SAS`), LoF breakdown, SV overlap, GTEx v8 somatic ceilings, and protein sequences.
- **28 HPRC non-reference & polymorphic TE insertion ORFs** (26 restored/extended/fused ORFs absent from GRCh38 + 2 polymorphic Alu insertion ORFs), **75 pan-cancer nuORFdb ORFs**, and **24 radiation-inducible GBM-RT ORFs**.
- **All 16,013 Pfam-verified TE ATG-ORFs** and **9,988 GRCh38 retroelement loci** across **754 HPRC Release 2+3 haplotypes (377 donors)**, including **6,165 GRCh38-disrupted rescued ORFs**, **2,489 polymorphic TE/ORF traits** with 1KGP 30× LD tagging, **4,913 coding LINE-1 loci** (`1,341` dual-intact), **217 purified solo-LTRs**, **322 HML-2 loci**, and **441 GWAS/MAGE QTL links**.

## Local REST API

```bash
python3 api/server.py --port 8010
curl "http://127.0.0.1:8010/api/ncorfs?orf_class=lncRNA&limit=20"
curl "http://127.0.0.1:8010/api/te_orfs?poly=1&limit=20"
curl "http://127.0.0.1:8010/api/traits?min_fst=0.25&tag_tier=UNTAGGED"
```

## Custom Logo

Drop a custom SVG or PNG mark at `docs/img/logo.svg` and uncomment the `<img>` line inside `.wordmark` in `docs/index.html`.

## License

Code: MIT · Data: CC-BY 4.0 · Coffin Lab, Tufts University.
