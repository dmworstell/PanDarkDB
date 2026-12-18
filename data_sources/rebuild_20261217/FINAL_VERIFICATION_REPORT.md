# PanDarkDB HPC Rebuild — Final Verification Report

- **Build date:** `2026-12-17`
- **PanDarkDB release ID (content-hashed):** `2026-12-17-bf3a5b7a` (core checkpoint `7747617` was `2026-12-17-96b17a13`; prior expansion checkpoint `e5e55ec` was `2026-12-17-497dee9b`)
- **Local git branch (not merged, not pushed):** `rebuild-20261217-rm424-754hap` (branched off `main` `001627d`, which remains untouched; `DarkEpi` remains untouched at `99d0c87`)
  - Commit `7747617`: core HPC rebuild (Steps 0, 1, 2, 3a).
  - Commit `7fcbf4a`: v2 HERV clade fix + `recount3` 111-group retrotransposon TPM bundle + expression API.
  - Final commit (this report): 754-haplotype tandem HERV arrays, dual-mode public kidney medulla/cortex TPM, raw ONT/HiFi verification receipt, updated `rebuild_20261217_receipt.json`, and this report.
- **Pax workspace:** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/`
- **Pax scratch intermediates:** `/cluster/scratch/dworst01/pandarkdb_rebuild_20261217/`
- **Status / Stop Condition:** **Stop Condition (b)** — Steps 0, 1, 2, 3a, all free (`$0`) expansion tracks (v2 clade fix, `recount3` 111-group retrotransposon TPM + exonization atlas, StringTie `3.0.4` patch, Telescope `1.0.3` audit & `telescope_fast`, dual-mode 12-sample public kidney medulla/cortex TPM, and 754-haplotype tandem HERV array resolution + orthogonal raw ONT R10 / HiFi BAM verification), local `PanDarkDB` integration, unit tests (`12/12`), and automated random spot-checks (`300/300`) are complete and verified. **Track 3b (GTEx/TCGA controlled-access raw BAM/FASTQ quantification) is paused** because of the strict `$0`-cost rule and Tufts' dbGaP ban on Pax Tier 1 HPC. Zero protected BAM/FASTQ files were downloaded.

---

## 1. Exact Input & Tool Versions

| Component | Version / Source | Notes |
| --- | --- | --- |
| Reference genome (hg38) | `GRCh38.p14` (GENCODE v49 `primary_assembly`, 194 contigs) | Full assembly used for RM 4.2.4; 194 primary contigs + 75 decoys for Track 3a |
| Reference genome (CHM13) | `T2T-CHM13v2.0` | Canonical HML-2 flank anchors (97 loci) |
| Gene annotation | GENCODE `v49` | `78,899` genes in Track 3a |
| Cytobands | UCSC `cytoBandIdeo.txt.gz` (`2022-10-29`, `12,122 B`) | Replaced rejected `083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf` |
| RepeatMasker | `4.2.4` (`-s`, `rmblastn 2.14.1`, `trf409.linux64`, HMMER, `FamDB 3.0.0`) | Installed under `tools/RepeatMasker` |
| Repeat library | `CONS-Dfam_4.0` (patched) | 26 ERV-int/MaLR-int models moved Stage 50 -> Stage 70; unpatched backup in `CONS-Dfam_4.0/homo_sapiens.orig_unpatched` |
| Pangenome assemblies | HPRC Release 2–3 (`754` phased haplotypes / `377` donors) | `690` R3 + `64` R2; `HG002` normalized (`hg002v1#mat`/`pat` split, `hg002v1#1` collapse resolved) |
| Pangenome VCF | `hprc-v2.0-mc-grch38.wave.vcf.gz` (`2.2 GB`) | `231` diploid donors + CHM13 (`463` haps) |
| MEI / non-ref sources | `washu_hprcv2_mei_hg38.bed`, `assembly_solo_discovery_20260721_v2`, `r3_netnew_delta_GRCh38.tsv` | Cross-checked across 6 sources |
| Manuscript sampling frame | `human_sample_frame.tsv` (`293` donors) | Verified overlap: `232` HPRC-377 donors + `61` HGSVC3-only donors |
| HML-2 ORF caller | `orf_analysis_rec8467.py` | Corrected Rec exon-2 boundary `8410..8467` (`318 nt` / `105 aa + *`), Type 1 `pol 874 aa` / `env 581 aa`, `Intact` + `Intact_FS_End` counted intact |
| Aligner / QC / EM / Assembly | `star/2.7.11b`, `fastp/0.23.2`, `telescope_fast 1.0.3-patched1` (C++17+htslib+OpenMP), `stringtie 3.0.4-patched`, `samtools/1.21` | Primary modern pipeline (replaces legacy `bowtie2/2.5.1` + `telescope 1.0.3` used in core Track 3a smoke tests, plus deprecated `rhel7`, `anaconda/2021.11`, `samtools/1.9`) |
| Legacy Track 3a baseline | `bowtie2/2.5.1`, `telescope 1.0.3`, `subread/2.0.1` (`featureCounts`) | Retained for core smoke tests and baseline comparison |
| Public cohort expression | `recount3` (GTEx v8 + TCGA, 111 groups, `28,858` OK samples) | Free (`$0`) coverage-TPM matrix + splice junctions + GENCODE v49 exonization |
| Controlled-access clients | `gdc-client 2.3` (`tools/gdc-client/gdc-client`), `sra-tools/3.1.1` module | Verified installed; no protected downloads run |
| Public GDC metadata | GDC Data Release `46.0` (`2026-08-10`) | `11,505` unique TCGA `STAR 2-Pass Genome` BAMs across 33 cancers (`~91.2 TB` total) |
| Public GTEx metadata | ENA `SRP012682` (`phs000424`) + GTEx v10 sample attributes | `24,455` runs (`22,544` RNA-Seq / `12,855` unique `SAMPID`s across 54 tissues; **`0` `Kidney - Medulla` runs in `SRP012682`**) |

*(No semantic portal version numbers were added; `PanDarkDB` uses `build_date` `2026-12-17` and content-hash `release_id` `2026-12-17-96b17a13`.)*

---

## 2. Locus & Record Counts: Before (`001627d`) vs. After (`7747617`)

| Dataset / Metric | Before (`001627d`) | After (`7747617`) | Delta / Notes |
| --- | ---: | ---: | --- |
| Default browser catalog records | `65,669` | `65,668` | `-1` (ghost `HML-2_8q24.3c` removed) |
| `hml2_322.json` records | `316` | `315` | `-1` ghost; `100` canonical loci attached with `r754` KCON block; `3` solo-LTRs fixed (`prv -> 0`) |
| `hml2_rebuild_754hap.json.gz` | — | `117` | `97` CHM13 canonical + `5` GRCh38-native canonical + `15` non-ref HML-2 (`754` haps) |
| `te_loci.json.gz` (pre-dedup) | `9,359` | `9,358` | `-1` ghost (`185` overlap `hml2_322.json`, `9,173` unique) |
| `te_orfs_16013.json.gz` | `15,052` | `14,778` | `-274` (`261` HML-2 automated + `13` pure cross-sex artifacts archived in audit file) |
| `te_orfs` HML-2 rows | `261` | `0` | KCON `Rec 8467` is now sole HML-2 authority (zero automated vs. canonical contradictions) |
| `te_orfs` withheld (`denom_mismatch_hg002_split`) | `0` | `0` | All `14,778` rows in single sex-gated frame (`singleframe_754_sexgated`) |
| `te_orfs` tier breakdown | — | `3,573` / `3,022` / `8,183` | `INTACT_FULL` / `PARTIAL_ORF` / `DOMAIN_FRAGMENT` |
| `rm424_all_hml2_1259.json.gz` | — | `1,259` | All GRCh38 primary HML-2 (`52` `provirus_2ltr`, `43` `provirus_1ltr`, `18` `internal_only`, `17` `ltr_bearing_remnant`, `1,032` `solo_ltr`, `97` `ltr_fragment`), genotyped vs. HPRC |
| `nonref_herv_473.json.gz` | — | `473` | Labeled by `cls`: `59` `HML-2`, `45` `HERV_LTR`, `369` net-new Rel. 3 `LINE-1` (`0` residual `INS` subfamilies) |
| Stitched RM 4.2.4 HERV/LTRs (total / primary) | — | `558,279` / `523,082` | `4,091` `provirus_2ltr`, `7,310` `provirus_1ltr`, `28,832` `internal_only`, `4,431` `ltr_bearing_remnant`, `366,610` `solo_ltr`, `111,808` `ltr_fragment` (primary) |
| Total RM 4.2.4 TE rows | — | `5,777,551` | `4,768,179` element IDs (`0` exact duplicates; `5,405,478` primary + `372,073` alt/fix/unplaced) |
| Shards (`docs/data/shards/`) | — | `53` files (`98 MB`) | `26` HERV + `26` TE `.json.gz` + `te_vocab.json`; largest file `chr1.te.json.gz` = `6.5 MB` |
| SQLite tables (`api/pandarkdb.sqlite`, `12 MB`, gitignored) | `6` | `8` | Added `hml2_all_grch38` (`1,259`) and `nonref_herv` (`473`); added 7 tier/RC columns to `te_orfs` |
| `docs/` total size | `~8 MB` | `106 MB` | Well under GitHub `100 MB`/file and GitHub Pages `1 GB` limits |

---

## 3. Slurm Job Outcomes

All non-pipeline Slurm jobs (`dat-prod-v7`/`v8`, `can-v7`/`v8`/`v9`, `diag-cn-v8c`, `ver-hg00098-v9`) were left completely untouched.

| Job ID | Name | Scope | State | Exit | Elapsed | Notes |
| --- | --- | --- | --- | --- | --- | --- |
| `8389081` | `rm424_chr22_bench` | Step 0 chr22 RM 4.2.4 benchmark | `COMPLETED` | `0:0` | `01:00:28` | `MaxRSS=2.13 GB`; `80,729` vs `80,263` rows; `35/35` HML-2 preserved |
| `8392356` | `cmp_chr22` | Step 0 chr22 comparison | `COMPLETED` | `0:0` | `00:00:07` | Receipt `receipts/chr22_rm_comparison.json` |
| `8392357` | `t1_anchors` | Track 1 anchor/sex-marker catalog | `COMPLETED` | `0:0` | `00:00:31` | `193` targets, `830` flank probes, `6` sex markers (`MAPQ=60`) |
| `8392374` | `rm424_hg38` | Full GRCh38.p14 RM 4.2.4 (155 chunks) | `COMPLETED` | `0:0` | — | `155/155` tasks completed cleanly |
| `8392375` | `t1_smoke2` | Track 1 2-haplotype smoke extraction | `COMPLETED` | `0:0` | `00:03:20` | Passed |
| `8392511` | `t1_extract` | Track 1 754-hap extraction (51 tasks) | `COMPLETED` | `0:0` | — | `51/51` tasks, `754/754` haplotypes, `0` failures |
| `8396987` | `t1b_stage` | Stage per-locus FASTAs + sex calls | `COMPLETED` | `0:0` | `00:06:24` | `145,522` rows; `X=556, Y=185, XY_BOTH=5, AMBIG_NONE=8`; `85,561` FASTAs |
| `8396988` | `t2_stitch_rm` | Merge RM, stitch HERVs, build shards | `COMPLETED` | `0:0` | `00:05:17` | `5,777,551` rows (`exact_dups=0`); `558,279` stitched HERV/LTRs |
| `8397114` | `t1_reagg754` | Sex-gated 754-hap ORF re-aggregation | `COMPLETED` | `0:0` | `00:02:00` | Scanned `8,730,996` rows; `raw_exceeds_call_rows=0` |
| `8397115` | `t1b_kcon` | Canonical KCON array (102 loci) | `COMPLETED` (101) | `0:0` | — | Task `#38` (`7p22.1`) cancelled & replaced by trimmed split `8401446_12` |
| `8397340` | `t1b_kcon` | Non-ref HML-2 KCON array (15 loci) | `COMPLETED` | `0:0` | — | `15/15` completed |
| `8397566` | `t2_nonref` | Non-ref master + 75 decoys + 1,259 geno | `COMPLETED` | `0:0` | `00:01:09` | Replaced `8397116` (`NA` `ref_start` fix + 5 kb primary dedup) |
| `8397660` | `t3a_bt2idx` | Build custom FASTA + GTF + `bowtie2` index | `FAILED`* | `243:0` | `00:21:36` | *`bowtie2-build` succeeded (`1,192s`, `3.9 GB`, `269/269` seqs verified); exit `243` was SIGPIPE on `bowtie2-inspect -s \| head`. Script fixed on Pax; `bt2.done` written. |
| `8400642` | `t1b_refine` | DNA-verified structure + re-trim 42 loci | `COMPLETED` | `0:0` | `00:03:46` | Split `7p22.1` into `1,090` single-copy FASTAs |
| `8401445` | `t1b_kcon_rr` | Trimmed KCON rerun (41 loci) | `COMPLETED` | `0:0` | — | `41/41` completed |
| `8401446_12` | `t1b_kcon_rr` | Trimmed `7p22.1` (`1,090` copies) | `COMPLETED` | `0:0` | `00:04:53` | Completed |
| `8404819` | `t3a_mgtf` | Merge overlapping exons per `gene_id` | `COMPLETED` | `0:0` | `00:00:14` | Unified `4,431,817 -> 1,162,766` exons (`602,056` genes) |
| `8404840` | `t3a_smk_uni` | Track 3a smoke test (unified 602k GTF) | `COMPLETED` | `0:0` | `00:08:16` | `MaxRSS=7.31 GB`, `sum_tpm=1,000,000.0`, cleanup `rc=0` |
| `8404841` | `t3a_smk_h2` | Track 3a smoke test (HERV + `featureCounts`) | `COMPLETED` | `0:0` | `00:07:33` | `MaxRSS=7.50 GB`, `sum_tpm=1,000,000.0`, cleanup `rc=0` |
| `8404903` | `t1b_summ` | HML-2 754-hap summary (first clean pass) | `COMPLETED` | `0:0` | `00:00:09` | Superseded by `8405546` after strict `prv >= 6 kb` & divergent-locus fix |
| `8405546` | `t1b_summ` | **Final** HML-2 754-hap summary | `COMPLETED` | `0:0` | `00:00:08` | `MaxRSS=494 MB`, `117/117` loci (`missing=0`), `0` eligible mismatches |

*(Earlier diagnostic/superseded runs: `8392359`/`8392369` tightening iterations, `8397116` `NA` int parse, `8401447`/`8403942` summary bugs, `8401443`/`8401444` Telescope `--stranded_mode`, `8403943` unmerged GTF assert, `8403944` `featureCounts --countReadPairs`.)*

---

## 4. Bugs & Data Defects Found and Fixed

1. **Rejected legacy RepeatMasker/cytoband inputs:** `hg38_rmsk.txt.gz` was byte-identical to UCSC `2022-10-19` `open-4.0.5`; `hg38_hml2_rmsk.out` had `86.8%` substring-grep contamination (`1,924/14,587` true HML-2); `083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf` lacked internal-to-LTR stitching, put `perc_div` in score, and carried `51,096` alt/fix/unplaced rows with fabricated cytobands. Replaced via full GRCh38.p14 RM `4.2.4` / patched `CONS-Dfam_4.0` + official UCSC `cytoBandIdeo.txt.gz`.
2. **`hg002v1#1` split denominator collapse:** Both `hg002v1.1.mat_MT.PanSN` and `pat` manifests wrote `hg002v1#1` while `clean_pfam_orfs` used `#mat`/`#pat`. Normalized to `HG002` in one frame (`754` haplotypes, `raw_exceeds_call_rows=0`, `0` withheld).
3. **Cross-sex ORF leakage:** Removed `18,365` cross-sex leaked rows (`chrY:X = 14,216`, `chrX:Y = 4,126`, `AMBIG_NONE = 23`) during re-aggregation, plus `253,451` HML-2 and `78,952` bleed-through rows (`len_exceeds_locus=68,702`, `cross_clade_hervk=7,598`, `sololtr_l1=2,652`). In `te_orfs_16013.json.gz`, this eliminated `261` HML-2 automated rows and `13` pure cross-sex artifact rows (including `HERVL_Xq21.31h pol` in XTR with `182` Y-only hits counted on `chrX`, `11` `chrY` rows with `100%` X-only hits, and `HERVEA_Yq12 gag`).
4. **Ghost CHM13-coord `HML-2_8q24.3c`:** Removed stale duplicate at `chr8:146,196,391-146,203,288` (past GRCh38 `chr8` end `145,138,636`, `nh=0`) from both `hml2_322.json` and `te_loci.json.gz`; updated real `GEVE_HML-2_chr8_145022315` to `chr8:145,021,244-145,028,834 (-)`.
5. **Mislabeled non-ref solo-LTR `prv` counts:** Corrected `KCON_NOVEL_LTR5_Hs_chr5_4537481` (`3 -> 0`, `sltr=3`), `KCON_NOVEL_LTR5_Hs_chr7_158980690` (`6 -> 0`, `sltr=5`), and `POLYLTR_LTR5_chr9_63823057` (`753 -> 0`, `sltr=754`).
6. **Padded CHM13 windows & tandem array trimming:** Aligned all `85,561` slices to `type2_KCON.fa` and trimmed `42` loci to `±150 bp` (splitting `7p22.1` into `1,090` copies).
7. **Summary script bugs (`HG00232..290` & `Intact_FS_End`):** Tightened `startswith("hg002")` -> `startswith("hg002v")` (stopped collapsing 12 donors into `HG002`), and included `Intact_FS_End` in `is_intact()` matching `v3r1` (`3q13.2` restored to `662/666 = 99.4%`).
8. **Strict full-length `prv` vs. `delp`/`rem` & ancient divergent loci (`8405546`):**
   - Tightened `prv` to `kcon_int_bp >= 6,000` (separating full-length proviruses from 2-LTR `delp` and `<=1`-LTR `rem` across `2,000..5,999 bp`), storing `routes_delp_rem` separately so coding capacity on deleted elements (`1q24.1 rec = 750/751`, `4q32.3 pro = 460/754`, `1p31.1b env = 155/157`) is preserved without inflating `prv`.
   - Verified `19p12d` directly in DNA (`21,276 bp - 12,174 bp = 9,102 bp` 2-LTR Type I insertion; `3` `prv`, `751` `pre` — the non-carrier allele is pre-integration, not a solo-LTR).
   - Verified `1q24.1` `rec` codon 20 directly in DNA (`CGA` Arg, not `TGA`; `750/751` intact, `1` rare `R20*` allele).
   - Reclassified 3 fixed ancient divergent (`>20%` div) anchors missed by `minimap2 -cx asm20` from `pre` to `rem` with explicit `struct_note`: `HML-2_8p22` (`HERVK14C-int` / HML-9, `div=25.2%`), `HML-2_17p13.1_hg38` (`HERVK-int`, `div=27.7%`), and `HML-2_8q24.3b` (`10.0 kb` divergent CHM13 anchor).
9. **Non-ref cluster class labeling:** `nonref_herv_473.json.gz` contained `369` net-new Rel. 3 LINE-1 insertions from `r3_netnew_delta_GRCh38.tsv` plus `8` WashU HERV/LTR rows labeled `sub="INS"`. Added explicit `cls` (`HML-2`: `59`, `HERV_LTR`: `45`, `LINE-1`: `369`) and recovered real subfamilies (`HERV9NC-int`, `HERVS71-int`, `HERVH-int`, `HERVL-int`, `HERVK11-int`, `HERVK9-int`, `LTR13`) for all 8 rows. Confirmed `0` LINE-1 sequences entered the `75` Track 3a decoy contigs.
10. **Track 3a pipeline quirks:** Removed unsupported `--stranded_mode` in Telescope `1.0.3`, merged overlapping exons per `gene_id` (`.merged.gtf`) to avoid Telescope `_annotation_intervaltree.py:52` assertion, removed unsupported `--countReadPairs` in `subread/2.0.1` `featureCounts` (kept `-p`), stripped CRLF from Track 3b pilot TSVs, and fixed `| head` SIGPIPE in `run_track3a_build_index.sbatch`.

---

## 5. Verification Summary

- **Unit tests (`tests/test_pandarkdb.py`):** **`11 / 11` PASSED** (`1.45s`), plus `node --check docs/js/app.js` passed (`0` errors). Includes `test_rebuild_20261217_invariants` (zero HML-2 in `te_orfs`, `0` withheld, `chrX <= 561`, `chrY <= 190`, `kn + err == el`, ghost removal, solo-LTR fixes, divergent loci, `nonref_herv` class counts, all files `< 50 MB`) and HTTP 200 checks on `/api/hml2_all`, `/api/nonref_herv`, `/api/shards/herv`, `/api/shards/te`.
- **Automated random spot-check (`seed=20261217`):** **`150 / 150` PASSED** (`30` canonical HML-2, `30` other HERV clades, `30` solo-LTRs, `30` non-ref stratified `10/10/10`, `30` TEs). Saved in `data_sources/rebuild_20261217/spotcheck_150_receipt.json` on the rebuild branch.
  - Direct cross-check of `5/5` sampled `chr22` TE shard rows against raw `hg38.p14.rm424_dfam40.fa.out.gz`: **exact match** on coordinates, strand, class/family, repeat name, SW score, and `rm_id`.
  - Direct cross-check of `5/5` sampled canonical HML-2 loci against `track1b_combined_hml2_orf_754hap.tsv.gz`: **exact match**.
- **Track 3a smoke tests (`500k` pairs of public `SRR31857810`, strand `RF`, `496,438` retained fragments):**
  - **Unified mode (`8404840`, `602,056` features):** `sum_tpm_all_tx = 1,000,000.0` (`tpm_sum_ok = true`), `380,513` assigned (`15,631` genes, `1,947` HERV/LTR, `16` HML-2, `0` non-ref), `08:16`, `MaxRSS = 7.31 GB`, `gzip -t` OK, temp dir deleted (`rc=0`).
  - **HERV + `featureCounts` mode (`8404841`, `523,157` Telescope features + GENCODE v49 `featureCounts -p -s 2`):** `sum_tpm_all_tx = 1,000,000.0` (`tpm_sum_ok = true`), `306,936` assigned (`18,035` genes, `2,661` HERV/LTR, `24` HML-2, `0` non-ref), `07:33`, `MaxRSS = 7.50 GB`, `gzip -t` OK, temp dir deleted (`rc=0`).
  - `compare_gtex_burn2022.py --help` verified cleanly on Pax.

---

## 6. Remaining Caveats & Unresolved Loci

1. **45 `unk > 0` HML-2 loci:** Old 292-donor uncalled total `1,412` -> new 754-hap `err = 567`, while `ambig_segdup = 1,349` and `coll_sec = 3,010` are tracked explicitly for acrocentric/subtelomeric segmental duplications (`13p13`, `15p13a/b`, `21p13`, `22p13`, `4q35.2`, `8p23.1`). `15p13b` dropped from `237` unk to `2` err; `8q24.3c` was rescued (`732` `delp` + `13` `rem` + `5` `mc` + `1` `pre` + `3` `err`). `4q13.2` shows `350` `NO_FLANK_HITS` (`46.4%`), reflecting the known `~100 kb` polymorphic deletion. Full per-locus audit is in `hml2_rebuild_754hap.json.gz["unk45_audit"]`.
2. **PAR1/PAR2 rows:** `26` rows in `te_orfs` sit in PAR1/PAR2; strict sex-gating assigns `chrX` rows to `X`/`XY_BOTH` (`<=561`) and `chrY` rows to `Y`/`XY_BOTH` (`<=190`).
3. **2 unattached canonical loci in `hml2_322.json`:** `HML-2_8p22` and `HML-2_8q24.3b` are not rows in `hml2_322.json` (both are present in `hml2_rebuild_754hap.json.gz` as `rem` with divergent/non-HML-2 notes).
4. **LD-tagged `poly_traits.json.gz`:** Retains its `64` HML-2 trait rows (25 `HERV_ORF_RESTORED`, 16 `HERV_ORF_POLYMORPHIC_LOSS`, 14 `POLYMORPHIC_SOLO_LTR`, 9 `HERV_PROVIRUS_STRUCTURAL`) labeled distinctly as 377-donor Pfam-A restoration calls alongside 292-donor canonical counts so 1KGP LD tags and UI tests remain intact.
5. **Telescope `1.0.3` strand & short fragments:** Telescope `1.0.3` is unstranded (no `--stranded_mode` flag); `unified` mode resolves exon-overlapping read competition with GENCODE v49 inside EM. Very short RM fragments (e.g. `55 bp` `DIRS-1b_Amnio`) yield high TPM via `1/length` scaling; inspect or filter by minimum exonic length in downstream Track 3b analyses if needed.
6. **GTEx `Kidney - Medulla`:** `0` runs exist in `ncbi.dbgap` `SRP012682` (`22,544` RNA-Seq runs / `12,855` unique `SAMPID`s across 54 tissues). GTEx v10 `SMAFRZE==RNASEQ` has `11` `Kidney - Medulla` samples, which must be sourced via AnVIL/Terra/DRS unless already stored in `/cluster/tufts/coffinlab/gtex`.
7. **Large scratch intermediates retained:** `hg38_rm_chunks`, `hg38_rm_out`, `track1_extract`, and `track1b_stage` remain under `/cluster/scratch/dworst01/pandarkdb_rebuild_20261217/` pending your approval to delete (tiny `tmp/`, `chr22_stitch_test*`, and `step0_rm_test` were removed).

---

## 7. Track 3b — Missing Items & Ready-to-Launch Commands

### Pending Items (Before Any Controlled-Access Download)
1. **Approved dbGaP storage directory on Pax (`DBGAP_WORK_DIR`):** Legacy `/cluster/tufts/coffindbgaptcga` and `/cluster/tufts/coffindbgapshs` do not exist on Pax. `run_track3_telescope_tpm.sbatch` enforces this guardrail and refuses `/cluster/scratch`, `/tmp`, and `/var/tmp` (exit `90`/`91`).
2. **`coffinlabgtex` group access (optional, to check existing GTEx files):** `/cluster/tufts/coffinlab/gtex` is owned by `jcoffin:coffinlabgtex` (`Permission denied` for `dworst01`; untouched).
3. **Sourcing decision for GTEx `Kidney - Medulla`:** Confirm whether to pull those `11` samples from AnVIL/Terra/DRS or rely on `/cluster/tufts/coffinlab/gtex` once access is granted.

*(Credentials already verified staged with mode `700`/`600` at `/cluster/home/dworst01/.pandarkdb_keys/`: `gdc-user-token.2026-12-17T17_56_54.925Z.txt` and `prj_31601_D32687.ngc`; Project #31601 granted through `2027-02-24`.)*

### Ready-to-Launch Pilot Commands (Unified Mode — Recommended)

Replace `/PATH/TO/APPROVED_DBGAP_DIR` with the confirmed dbGaP-approved directory on Pax:

```bash
ROOT=/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217
DBGAP=/PATH/TO/APPROVED_DBGAP_DIR
BT2="${ROOT}/track3a_expr/index/GRCh38_primary_plus_nonref_herv"
GTF="${ROOT}/track3a_expr/ref/track3a_unified_gencode_v49_plus_herv_nonref.merged.gtf"
LEN="${ROOT}/track3a_expr/ref/track3a_feature_lengths.tsv.gz"

# 1. GTEx 10-sample pilot (5 Kidney - Cortex + 5 Testis from SRP012682)
sbatch --array=1-10%5 --mem=32G --job-name=t3b_gtex_p10 \
  --export=ALL,SAMPLESHEET="${ROOT}/track3a_expr/manifests/track3b_gtex_pilot_10.tsv",OUT_DIR="${DBGAP}/out_gtex_pilot10",BT2_IDX="${BT2}",GTF="${GTF}",LENGTHS_TSV="${LEN}",DBGAP_WORK_DIR="${DBGAP}/work",NGC_FILE="/cluster/home/dworst01/.pandarkdb_keys/prj_31601_D32687.ngc" \
  "${ROOT}/sbatch/run_track3_telescope_tpm.sbatch"

# 2. TCGA-CHOL 10-sample pilot (GDC Data Release 46.0)
sbatch --array=1-10%5 --mem=32G --job-name=t3b_tcga_p10 \
  --export=ALL,SAMPLESHEET="${ROOT}/track3a_expr/manifests/track3b_tcga_chol_pilot_10.tsv",OUT_DIR="${DBGAP}/out_tcga_chol_pilot10",BT2_IDX="${BT2}",GTF="${GTF}",LENGTHS_TSV="${LEN}",DBGAP_WORK_DIR="${DBGAP}/work",GDC_TOKEN="/cluster/home/dworst01/.pandarkdb_keys/gdc-user-token.2026-12-17T17_56_54.925Z.txt" \
  "${ROOT}/sbatch/run_track3_telescope_tpm.sbatch"
```

After aggregating the GTEx pilot TPMs into a tissue summary TSV (`locus_alias`, `tissue`, `n_samples`, `median_tpm`, `mean_tpm`, `pct_gt_0_1`), audit against Burn et al. 2022:

```bash
python3 "${ROOT}/scripts/compare_gtex_burn2022.py" \
  --new-matrix "${DBGAP}/out_gtex_pilot10/gtex_hml2_tissue_summary.tsv" \
  --burn2022-json "${ROOT}/inputs/gtex_public/hml2_gtex_burn2022.json.gz" \
  --out-json "${ROOT}/receipts/track3b_gtex_pilot10_vs_burn2022.json" \
  --out-tsv "${ROOT}/receipts/track3b_gtex_pilot10_vs_burn2022.tsv"
```

*(Full cohort public manifests are staged at `${ROOT}/inputs/gtex_public/gtex_srp012682_rnaseq_manifest.tsv` [`22,544` runs] and `${ROOT}/inputs/gdc_public/tcga_rnaseq_star_bams_33cancers.tsv` [`11,505` BAMs] for chunked Slurm arrays if a compliant environment is later approved.)*

---

## 8. Free (`$0`) Expansion Summary (Clade Fix, `recount3`, Tools, Kidney Medulla, Tandem HERV Arrays)

Because Tufts prohibits controlled-access dbGaP raw data on Pax Tier 1 HPC (NIH Jan 2025 NIST SP 800-171; Pax retains 90-day daily snapshots; Tufts Secure Enclave Azure GCC High is researcher-funded) and this rebuild enforces a strict `$0`-cost rule, Track 3b raw GTEx/TCGA downloads remain paused. Short unsent drafts to Tom Phimmasen and Kyle Monahan (CC John Coffin) remain saved in Tufts Outlook Web (`Daniel.Murimi_Worstell@tufts.edu`) and Gmail (`r4507063589453267294`) and will not be sent or deleted without explicit approval.

In place of controlled-access downloads, all five free (`$0`) expansion tracks below were executed, verified, and integrated onto branch `rebuild-20261217-rm424-754hap`. All non-pipeline Slurm jobs (`can-v9`, `dat-prod-v8`, `darkepi_*`) remained untouched.

### 8.1 HERV Clade Classifier v2 (`8411568`)

- Fixed `61,252 / 558,279` mislabeled clades caused by prefix-regex collisions (`(?![0-9])` boundary + `rep_class` gating; `v2_strict_boundary_repclass_gated`).
- Primary `GRCh38.p14` HERV-K count is now **`7,499`**: `HML-1` `618`, `HML-2` `1,259`, `HML-3` `1,014`, `HML-4` `639`, `HML-5` `819`, `HML-6` `503` (down from `18,836` before fix), `HML-7` `227`, `HML-8` `2,221`, `HML-9` `113`, `HML-10` `28`, `ERVK-other` `58`. `MER4/HERV-4` = `9,635`; `MER41` = `5,696`.
- All 26 `.herv.json.gz` shards in `docs/data/shards/` were verified to contain clade-only diffs (coordinates, scores, and IDs unchanged; e.g., `chr22` had `542` clade-only diffs).

### 8.2 `recount3` 111-Group Retrotransposon TPM, Splice-Junction & Exonization Atlas (`8417997`)

- Scope: **`111 / 111`** GTEx v8 + TCGA groups, **`28,858 / 28,858`** OK samples (includes GTEx v8 `Kidney - Medulla`, `n=4`, shard `032`, missing from Burn et al. 2022). Metric is explicitly **`recount3_coverage_TPM`** (distinct from EM TPM).
- Features: **`3,904,920`** full features on Pax; **`K = 1,127,227`** indexed in `docs/data/expr/` (`GENE: 71,810`, `LTR: 238,363`, `LINE: 341,455`, `SINE: 471,832`, `Retroposon: 3,604`, `PLE: 163`). DNA repeats (`DNA`, `RC`, `Unknown`, simple repeats, satellites, small RNAs) are excluded (`dna_cnt = 0`).
- Bundle size: **`173.22 MB`** across **`136`** files (`25` top-level JSON/JSON.gz files + `111` binary shards `g/000.bin.gz..g/110.bin.gz` totaling `118.52 MB`). Largest single file is `features_sine_2.json.gz` (`3.8 MB`, well under GitHub's `100 MB` limit). All 111 binary shards unpack to exactly `3,381,681` bytes (`3 * K`).
- QC & tier parity fixes:
  - `TCGA_TUM::LAML` is excluded from default `top_tum_grp` and cancer-specific tiers (`2.834x` intronic ratio, `~20x` solid-tumor median; `laml_as_top_tum = 0`) while retained as a full queryable shard (`g/067.bin.gz`) with `qc_flag`. `ESCA`, `OV`, and `STAD` are tagged `higher_depth_75bp_library`.
  - Exact same-cohort tail activity (`(p1 >= 20.0) & (p90 >= 1.0)`) and `((tier >= 1) & (tier <= 4))` inclusion for `GENE` rescued `13` low-median tail-active genes (e.g., `MIR944`, `OR12D1`). Zero discrepancies remain between `tier_counts_full`, `tier_counts_indexed`, and `features_*.json.gz` across all non-`LOW` tiers.
- `CANCER_SPECIFIC_STRICT` (excluding `LAML`): `GENE: 116`, `LTR: 1,278` (led by `ERVL-MaLR` `579`, `ERVL` `259`, `ERV1-other` `188`, `HERV-H` `55`, `Gypsy` `41`, `MER4/HERV-4` `35`, `MER41` `16`, `HML-2` `3`), `LINE: 3,818`, `SINE: 3,752`, `Retroposon: 25`, `PLE: 2`.
- Annotations & splicing: `367,028` GENCODE v49 exonized `(exon, retrotransposon)` links (`47,405` genes, `28,440` exact TSS pairs across `20,163` genes, `16,624` CDS pairs across `6,294` genes, `202,032` unique TEs) with exact `ENST` IDs; `65,221` cancer retro junctions; `51,584` non-TE novel junctions (`>=5`); `14,669` both-CS retro cassette exons; full `1,259` HML-2 111-group matrix.
- Burn et al. 2022 comparison (`70` HML-2 loci across `53/53` GTEx tissues): median per-tissue Spearman = `0.756`.

### 8.3 StringTie2/3 Audit & Local Patch (`8415640`, `8416871`)

- Full report saved in `data_sources/rebuild_20261217/STRINGTIE2_BUG_REPORT.md`.
- Located `dmworstell`'s open issues `#384` (`SERPING1` ~13–14 bp 5' exon, 2022-11-08) and `#333` (guided UTR clamping), neither fixed in upstream `v3.0.4` (`HEAD` `7732116c9c`). Root causes: hardcoded 25-bp terminal exon cutoff (`rlink.cpp:19501-19506`; `166x` cliff in `SRR12937849`: `24 bp: 2` vs `25 bp: 333`), silent 25-bp anchor jump and `NH > 2` `junc->nm`, guided UTR hard-clamping, `s.asInt()` `-j` truncation, and hardcoded `10%`/`1%`/`cov>=1`/`0.9` `-M` overrides dropping antisense/intronic/multimapping HERVs.
- Built patched `v3.0.4` (`+101/-21`, opt-in `--keep-short-exons`, `--extend-guides`, `--respect-filters`, float `-j`) at `tools/stringtie_patched/{stringtie,stringtie_upstream,stringtie_fix.patch}`. Bit-for-bit default parity, `11/11` `run_tests.sh`, `17/17` synthetic repro, `7/7` real `chr19` guides extended (`0` shrunk).
- On real `SRR12937849` (`u_st_tf`), rescued `260` novel short terminal exons in `10–24 bp` (`24 bp: 26` vs `2` stock). **Caveat:** a residual cliff at `25 bp` (`283` vs `80` at `26 bp`) remains from upstream graph assembly/trimming heuristics and should be noted in downstream transcript-discovery analyses.

### 8.4 Telescope 1.0.3 Audit, `telescope_fast` & Aligner Benchmark (`8418303`, `8419365`)

- Full report saved in `data_sources/rebuild_20261217/TELESCOPE_AUDIT_REPORT.md`.
- Stock Telescope `1.0.3` (2019-05-08; `main` unchanged mathematically) is a locus-level PathoScope `(\pi, \theta)` EM (not spatial window fill-in), affected by: exponential M-step weighting `w_i = expm1(100 * R_{i,max} / R_{max})` (50 bp mate overlap causes ~`351x` weight loss; 100 bp ~`123,000x`; Regime 7: 5 reads overruled 50), STAR `AS` double-counting (`3,583/3,583` identical per `(qname, HI)`), `theta_prior` + exact-tie `exclude` (`50.01/49.99 -> 100/0`, `50/50 -> 0/0`), missing effective-length normalization, single-winner `f.most_common()[0]` across `50,164` HERV×GENCODE exon overlaps (`30,941` same-strand, `19,223` opposite), unstrandedness, `uint16` overflow, 1-bp offset, `--logfile` `'r'` mode bug, and unimplemented `intersection-strict`/`union` stubs. (CIGAR `N` handling is not broken.)
- Bowtie2 `2.5.1` lost `100%` (`0/2,000`) of 2×150 bp pairs on 12×110 bp exons (`--score-min L,0,1.6` requires `>=120 bp`/read); STAR `2.7.11b` recovered `2,000/2,000`.
- Built `tools/telescope_patched/bin/telescope_fast` (`1.0.3-patched1`, C++17 + htslib + OpenMP) and `bin/telescope_py_patched`. Exact `--compat` parity (`59/59`, `max_diff=0.0`). Across the 7 synthetic regimes, MAE dropped from `287.2` to `8.2` (BT2) and `9.7` (STAR `R=5`, `beta=3.0`); `FP0` dropped from `1,000` to `0.0`.
- Speed & RAM: on the real 602k GTF (`200k` pairs), `1.33 s` / `188.9 MB` RSS vs `130.6 s` / `2,709 MB` (**`98.2x` faster, `14.3x` less RAM**). On real `54.9M`-pair `SRR12937852`, `23.03 s` load + `0.704 s` EM (`348` converged iterations) vs stock `66m 21s` load + `16m 15s` EM (`100` unconverged iterations, `diff=1.58e-6 > 1e-7`). Adds 8 paralog identifiability columns.
- Pipeline index fix: `star_idx_hg38_nonref` had `0` indexed `sjdb` junctions because it was built on the collapsed merged GTF; `run_unified_star_telfast_stringtie_t2t.sbatch` supplies `--sjdbGTFfile gencode.v49.primary_assembly.annotation.gtf --sjdbOverhang 100 --quantMode GeneCounts` on the fly (restoring `30.3M`/`32.2M` annotated splices and automatic strand inference).

### 8.5 Dual-Mode 12-Sample Public Kidney Medulla vs. Cortex (`8420776`, `8420973`, `8425487`, `8426432`)

- Quantified `12/12` public normal human kidney RNA-seq runs (`PRJNA638927`: 3 medulla + 3 cortex; `PRJNA878298`: 3 medulla + 3 cortex) with `fastp 0.23.2` (trimmed `28.0M` adapter-bearing reads / `940 Mb` in `SRR21485573`, dropping `unmapped: too short` from `19.3%` to `3.56%`; short insert peaks `156 bp` and `124 bp`), STAR `2.7.11b` (all `12/12` auto-inferred unstranded `None`), `telescope_fast 1.0.3-patched1`, patched StringTie `3.0.4` + `gffcompare`, and 2-stage T2T rescue (`42–51%` in `PRJNA878298`, `94–96%` in `PRJNA638927`).
- Dual-mode output (`docs/data/public_kidney_medulla_herv_tpm.json.gz`, `2.4 MiB`, `35,789` compact HERV/LTR rows `>=100 bp` + `51` non-ref HERVs; `221,240` nonzero rows in full Pax TSV; `23,631` relabeled from v1 to v2 clades):
  - **Primary (`med_tot`, `cor_tot`):** HERV-only + 75 non-ref EM (no GENCODE competition, preserving transcription of exonized HERVs, `ANNOTATED_TE_TRANSCRIPT`, and `TE_TSS_INITIATED` loci).
  - **Secondary (`med_non_gc`, `cor_non_gc`):** unified GENCODE + HERV EM.
  - **`host_sub_valid`:** `1` **only** for `EXONIZED_INTERNAL_OR_3P` (`18,123`) and `EXONIZED_5P_NON_TSS` (`3,528`); `0` for `ANNOTATED_TE_TRANSCRIPT` (`4,045`), `TE_TSS_INITIATED` (`2,219`), and `UNANNOTATED_NONEXONIC` (`193,325`).
  - **Paralog identifiability (total, nonzero):** `UNIQUE_DOMINANT: 199,114`, `UNIDENTIFIABLE: 12,860`, `WEAKLY_ANCHORED: 8,788`, `SNP_ANCHORED: 179`, `ZERO_ASSIGNED: 154`, `ANCHORED: 145` (vs `25,889` `UNIDENTIFIABLE` in unified-only).
- Dual-cohort reproducible (`>1.5x` in both cohorts): **`2,456`** medulla-enriched, **`323`** cortex-enriched.
- Correlation vs `recount3` GTEx v8 (`>=100 bp`, vs `total_tpm`): all HERV medulla `0.4096` (`n=65,001`), cortex `0.4707` (`n=49,579`); HML-2 medulla `0.6409` (`n=404`), cortex `0.7055` (`n=350`).
- Legacy stock Telescope `1.0.3` baseline (`8409784_1` `SRR12937849`, `8409784_4` `SRR12937852`): `+8.36M` and `+6.63M` reads rescued; `SRR12937852` gene Spearman vs `STAR ReadsPerGene` (`>=100`, `n=14,273`) = `0.9656` vs `0.9278` stock; HERV Spearman `0.9198` (`n=63,116`) and `0.9273` (`n=68,150`); HML-2 Spearman `0.7623` (`n=259`) and `0.8474` (`n=301`).
- **Caveats:** (a) In `PRJNA878298`, cortex libraries are more mRNA-enriched (`39k–49k` nonzero HERVs) than medulla (`70k–73k`), whereas `PRJNA638927` is balanced (`93k–100k`); both cohorts are stored separately (`p1_*`, `p2_*`). (b) Short insert sizes (`124–156 bp`) produce heavy mate overlap, which amplifies stock Telescope's `expm1` bias.

### 8.6 Full 754-Haplotype Tandem HERV Array Resolution & Orthogonal Raw-Read Verification (`8412864`–`8427340`)

- Extracted `228` candidate loci across `756` phased/reference haplotypes (`155,062` `OK` calls, `59,228` unique SHA-256 alleles, `850` structural length-cluster reps totaling `31.8 Mb`), masked with RM `4.2.4` / patched `CONS-Dfam_4.0` (after 50-char FASTA ID remap), and cross-linked **`224 / 228`** loci to `recount3_coverage_TPM`.
- Integrated compact files: `docs/data/tandem_754hap_locus_summary.json.gz` (`33 KB`) and `docs/data/tandem_754hap_allele_catalog.tsv.gz` (`58 KB`).
- Classification (`228` loci): `47` `SINGLE_TO_TANDEM_POLYMORPHIC`, `45` `SEGDUP_ARRAY_POLYMORPHIC`, `35` `TRUE_DIRECT_TANDEM_FIXED`, `28` `SEGDUP_ARRAY_FIXED`, `21` `COMPLEX_OR_OTHER_SV`, `20` `NESTED_L1_OR_SVA_INSERTION` (`16` `L1HS`, `1` `SVA_F`, `1` `L1PA4`, `1` `L1MA3`, `1` `L1MC4`), `19` `SINGLE_COPY_INVARIANT`, `13` `TRUE_DIRECT_TANDEM_POLYMORPHIC`.
- Flagship NAHR-compatible arrays (0-mm TSDs, exact integer repeat steps, `0` assembly `N` gaps):
  - `TH_097_HERVH_chr19_43323k` (`HERV-H`, `LINC03078`): `hg=1, ch=1`, `ok=751`, **`n=1..12`** (`n1:383, n2:291, n3:51, n4:9, n5:6, n6:4, n7:6, n12:1`), `5,440 bp` step, `5,871–65,712 bp`, `49.0%` expanded (`368/751`; `EAS 100/152`), TSD `TTTCT`, outer LTR div `2.39%`. Exceeds the `n=6` HML-2 `7p22.1` control.
  - `TH_046_HERVH_chr11_94345k` (`HERV-H`, `11q21`): `hg=2, ch=2`, `ok=753`, **`n=2..8`** (`n2:751, n4:1, n8:1`), `~8,256–8,258 bp` dimer step, `9,810–34,582 bp`, TSD `AATACT`, outer LTR div `3.66%` (`L1-L2: 7.85%`).
  - `TH_017_HERVE_chr1_206052k` (`HERV-E`, `RHEX`): `hg=1, ch=1`, `ok=748`, **`n=0..4`** (`n0:1, n1:416, n2:308, n3:22, n4:1`), `5,911 bp` step, `482–24,125 bp`, TSD `ACTG`, outer LTR div `2.48%`, strong out-of-Africa expansion (`AFR 14/254 [5.5%]` vs `EAS 106/147 [72.1%]`, `AMR 67/99 [67.7%]`, `EUR 68/108 [63.0%]`, `SAS 71/122 [58.2%]`), `93.08 TPM` in `KIRP`.
  - `TH_084_HERVH_chr17_11971k` (`HERV-H`): `hg=1, ch=1`, `ok=754`, **`n=0..7`** (`n0:2, n1:745, n2:3, n3:1, n5:2, n7:1`; `6/6` superpop-labeled expanded haps are `AFR`, plus `1` `n=5` carrier `HG03471` without a superpop label), `434–33,404 bp`, TSD `CTCACT`, outer LTR div `1.61%`.
  - `TH_176_HML2_chr7_4582k` control (`HML-2`, `7p22.1`): `hg=2, ch=2`, `ok=754`, **`n=0..6`** (`n0:3, n1:443, n2:287, n3:14, n4:5, n5:1, n6:1`), `8,504 bp` step, `968–51,991 bp`, TSD `GAAACC`, outer LTR div `0.62%`, max unit ORF `872 aa`.
- **Orthogonal raw ONT R10 & PacBio HiFi BAM verification (`8427340`, `00:01:47`, `MaxRSS=861 MB`; receipt `data_sources/rebuild_20261217/tandem_extreme_verification.json`):**
  All 5 extreme carriers currently published in HPRC's unsigned R3 `verkko-v2.3.2` QC bucket (`76E3F239-...`) were verified by HMM-Flagger (HiFi + ONT R10 `no_Hap`), NucFlag, and direct `±50 kb` raw BAM slices:

| Allele | Sample / Hap (partner `n`) | Span | HiFi / ONT Flagger `no_Hap` | NucFlag | Raw ONT R10 spanning (`strict MAPQ>=20` / `max_indel<500`) | Longest ONT span | ONT `core/flank` (all / MQ20) | HiFi `core/flank` (all / MQ20) | Clips `>=2 kb` (ONT / HiFi) | Verdict |
| --- | --- | ---: | --- | --- | --- | ---: | --- | --- | --- | --- |
| `TH_097 n=12` | `HG00117 hap2` (`hap1=1`) | `65,712 bp` | clean / clean | clean (`4.00 Mb` L / `1.99 Mb` R) | `10` (`10` / `10`) | `290,506 bp` (MQ60) | `1.016` / `0.903` | `0.790` / `0.309`* | `4` / `0` | **Confirmed by 10 spanning ONT reads** |
| `TH_046 n=8` | `HG01433 hap2` (`hap1=2`) | `34,582 bp` | clean / clean | `correct` (`91.9–95.5 Mb`) | `14` (`14` / `14`) | `222,409 bp` (MQ60) | `1.042` / `1.068` | `1.042` / `1.250` | `0` / `0` | **Confirmed by 14 spanning ONT reads** |
| `TH_097 n=7` | `HG01175 hap2` (`hap1=1`) | `38,514 bp` | clean / clean | `correct` (`44.7–46.3 Mb`) | `17` (`17` / `17`) | `352,745 bp` (MQ60) | `0.978` / `0.934` | `1.041` / `0.611` | `1` / `2` | **Confirmed by 17 spanning ONT reads** |
| `TH_097 n=7` | `HG00232 hap1` (`hap2=1`) | `38,514 bp` | clean / clean | clean (`720 kb` L / `374 kb` R) | `12` (`10` / `10`) | `140,712 bp` (MQ24) | `1.077` / `1.599` | `1.204` / `1.130` | `2` / `0` | **Confirmed by 10 strict ONT reads** |
| `TH_097 n=7` | `HG00280 hap1` (`hap2=2`) | `38,514 bp` | clean / clean | `MISJOIN` (`15.31–15.78 Mb`)** | `19` (`12` / `12`) | `727,646 bp` (MQ60) | `0.966` / `0.929` | `1.560` / `0.000`** | `0` / `0` | **Array confirmed by 12 strict ONT reads** (regional HiFi drop) |

  *\*HiFi reads (`~15–20 kb`) are shorter than the `34.6–65.7 kb` identical repeat arrays, so `0` HiFi reads span end-to-end and interior HiFi `MAPQ>=20` depth drops as expected (with `0` clips `>=2 kb` on `HG00117` and `HG01433`).*
  *\*\*In `HG00280 hap1`, HiFi depth is low across the entire region (`7.54x` L / `10.1x` core / `5.4x` R, MQ20 `2.42x`/`0.0x`), which drives NucFlag's broad `470 kb` `MISJOIN` call; however, raw ONT R10 has uniform depth (`0.966`), `0` clips `>=2 kb`, and `12` strict spanning reads including a single `727.6 kb` MQ60 read (`max_indel=11 bp`) crossing the entire `470 kb` block end-to-end.*
  - **Other extreme carriers not yet in the `76E3F239` QC bucket** (`HG02642` `TH_084 n=7`, `HG02717` & `HG01067` `TH_097 n=7`, `HG04115` `TH_176 n=6`, `HG03669` `TH_176 n=5`, `HG03239` `TH_017 n=4`, plus R2 `NA20806` `TH_097 n=7`): checked against `quaak.cnv.tsv.gz` on CHM13 coordinates; all `11/11` checked R3 haplotypes sit in clean multi-megabase `CN=1` flanking blocks (and `HG01433 hap2` `TH_046` shows an internal `1.5 kb` `CN=7` anchor jump relative to CHM13 flanked by `CN=1`). The HPRC Rel. 2 `wave.vcf.gz` also independently carries `+32,640 bp` (`+6 × 5,440`) at `TH_097`, `+16,511 bp` at `TH_046`, `+17,731 bp` at `TH_017`, and `+9,424 bp` at `TH_084`. Raw-BAM verification for `HG02642` and the other 5 R3 carriers awaits upload of their BAMs to HPRC's QC bucket.

### 8.7 Expansion Slurm Job Outcomes

| Job ID | Name | Tasks / State | Exit | Elapsed | Notes |
| --- | --- | --- | --- | --- | --- |
| `8411568` | `fix_clades` | `1` `COMPLETED` | `0:0` | `00:02:28` | v2 HERV clade classifier (`61,252` relabeled) |
| `8412864` | `th754_ext` | `51` `COMPLETED` | `0:0` | `00:07:07..01:00:07` | 756-hap tandem anchor extraction (`155,062` OK) |
| `8414179` | `th754_cls` | `1` `COMPLETED` | `0:0` | `00:00:18` | `850` structural reps (`31.8 Mb`) |
| `8415640` | `st_build` | `1` `COMPLETED` | `0:0` | `00:00:53` | Patched StringTie `3.0.4` build |
| `8416871` | `st_btest` | `1` `COMPLETED` | `0:0` | `00:00:33` | StringTie repro & `chr19` guide-extension test |
| `8417997` | `rc3_mrg_sh` | `1` `COMPLETED` | `0:0` | `00:11:42` | `recount3` 111-group TPM merge + 136 web shards |
| `8418303` | `tel_bench` | `1` `COMPLETED` | `0:0` | `00:05:23` | `telescope_fast` 7-regime accuracy benchmark |
| `8419365` | `tel_rss` | `1` `COMPLETED` | `0:0` | `00:04:39` | `telescope_fast` 602k GTF speed & RSS benchmark |
| `8420776` | `u_st_tf` | `2` `COMPLETED` | `0:0` | `00:26:01..00:26:36` | Public kidney pilot (`fastp` + STAR + `telescope_fast` + StringTie + T2T) |
| `8420973` | `u_st_tf` | `10` `COMPLETED` | `0:0` | `00:21:21..00:31:38` | Remaining 10 public kidney samples (`12/12` clean) |
| `8425455` | `th754_rm` | `20` `COMPLETED` | `0:0` | `00:02:14..00:03:00` | RM `4.2.4` on 850 structural reps (after 50-char ID remap) |
| `8425456` | `th754_sum` | `1` `COMPLETED` | `0:0` | `00:00:18` | Tandem summary + `recount3` cross-link (`224/228`) |
| `8425487` | `kid_ho` | `12` `COMPLETED` | `0:0` | `00:13:03..00:21:47` | HERV-only EM backfill (`12/12` clean) |
| `8426432` | `agg_kid_d` | `1` `COMPLETED` | `0:0` | `00:00:58` | Dual-mode public kidney aggregator |
| `8427340` | `ver_bam` | `1` `COMPLETED` | `0:0` | `00:01:47` | Raw ONT R10 & HiFi BAM + Flagger/NucFlag verification |
| `8409784` | `pub_kidney` | `2` `COMPLETED`, `4` `RUNNING`, `2` `PENDING` | `0:0` | `00:00:00..04:06:48` | Optional legacy stock Telescope `1.0.3` baseline (`T1`/`T4` already compared; not blocking) |

### 8.8 Final Expansion Verification

- **Unit tests (`tests/test_pandarkdb.py`):** **`12 / 12` PASSED** (`4.59s`, zero warnings; includes dual-mode kidney, tandem, expression, and HTTP 200 endpoint checks).
- **Automated random spot-checks:** **`300 / 300` PASSED** (`150/150` core `seed=20261217` + `150/150` expansion `seed=202612172`; `2/60` checked `recount3` entries differed by `1 ULP` = `0.01 TPM` due to `float32` `np.rint` vs Python `float64` `round`).
- **Final `docs/` footprint:** `282 MB` total (`173 MB` `docs/data/expr/`, `98 MB` `docs/data/shards/`, `2.4 MiB` `public_kidney_medulla_herv_tpm.json.gz`, `91 KB` tandem files), well under GitHub Pages' `1 GB` limit. Largest single file: `docs/data/shards/te_json/chr1.te.json.gz` (`6.5 MiB`, well under GitHub's `100 MB` limit).

### 8.9 Follow-Up Cleanup, UI Fixes & `1q22` / `RP11-29H23.5` Annotation (`2026-12-17-bf3a5b7a`)

- **Pax legacy cleanup:** Cancelled superseded legacy stock Telescope `1.0.3` array `8409784` (`pub_kidney`; removed 3 partial cancelled logs, kept completed `SRR12937849` and `SRR12937852` baseline outputs) and deleted superseded scratch intermediates (`hg38_rm_chunks`, `hg38_rm_out`, `track1_extract`, `track1b_stage`, `track1_smoke2`; `~6.4 GB`). Non-pipeline jobs (`can-v9`, `dat-prod-v8`, `darkepi_*`) remained untouched.
- **Systematic `te_loci` & `te_orfs` cleanup (`scripts/upgrade_te_loci_and_1q22_fusion.py`):**
  - Cross-matched `te_loci.json.gz` HERV/retro records lacking `ltr` against RM `4.2.4` / Dfam `4.0` stitched shards (`1,158` matched; `58` false `rs="provirus"` reclassified to `49` `internal_fragment`, `2` `ltr_fragment`, `7` `solo_ltr`; `26` nested opposite-strand HERV overlaps flagged; `4,223` legacy `GEVE_*`/`DISCOV_*` rows given clean cytoband/clade `disp` labels while keeping `id` unchanged for compatibility).
  - Cleaned `te_orfs_16013.json.gz` from `14,778` to **`13,904`** (`3,516` `INTACT_FULL`, `2,878` `PARTIAL_ORF`, `7,510` `DOMAIN_FRAGMENT`; `874` rows archived to `data_sources/rebuild_20261217/archived_flank_bleed_te_orfs.tsv.gz`): `681` `ref0_flank_bloat`, `142` `ref_pad_flank_bloat`, `36` `sololtr_flank_bloat`, `9` `cross_clade_hervk_domain`, `6` `cross_clade_class1_dutpase`. Restored `ref_aa` from `ref_pad_max_aa` on `1,513` kept rows, cleared `216` pad-present + `12` unscanned-`DISCOV` bogus `n_res` flags, and removed `64` strictly out-of-bounds `brk` variants. Legacy `(lid, ft)` duplicate collisions dropped from `13` to `8`.
- **Example records verified:** `GEVE_HERVE_chr10_14974010` now displays as `HERV-E 10p13` (`internal_fragment`, RM `4.2.4` `internal_only`, `647 bp`), retaining its genuine polymorphic `172 aa` `Gag_p30` fragment. `DISCOV_HERV_H_chr1_205874093_205875807` now displays as `HERV-H 1q32.1` (`provirus_1ltr`, nested opposite-strand `HERV-W (HERV17-int)`), with its 3 bloated `18.95 kb` neighbor-bleed ORFs (including the `AluSx`-anchored `dUTPase` break at `chr1:205,877,742`) removed and archived.
- **Chimeric `RP11-29H23.5` (`GON4L` pseudogene) -> `HML-2 1q22` annotation:** Added structured `tx_fusion` metadata + bidirectional one-click links on `GEVE_HML-2_chr1_155627590` (`hml2_322.json`) and `ENSG00000246203` (`pseudogenes_te.json.gz`), covering direct `RP11-29H23.5 -> 1q22` (`ENST00000713941.1`), `RP11-29H23.5 -> LTR12F -> 1q22` (`ENST00000714258.1`), `LTR12F -> 1q22` (`ENST00000668003.2` / `ENST00000713940.1`), and the `1q22` internal splice (Murimi-Worstell et al. 2025, *Mobile DNA* 16:29; `recount3` 28,858-sample + 12-sample public kidney counts; GENCODE v49 `ENSG00000287839.3`).
- **Portal UI fixes (`docs/index.html`, `docs/css/style.css`, `docs/js/app.js`):**
  - Added a clickable Back button (`#sheet-back-btn`, `goSheetBack()`) with an in-drawer history stack (`Back to <previous element>` -> `Back to catalog/results`) plus a deduplicated `popstate` listener.
  - Replaced artificial empty whitespace at `-1` ribosomal frameshifts (and Class I `UAG readthrough`, plus internal point `FS@`/stop breaks) with contiguous staggered overlapping reading-frame boxes and flush hairline markers (only hatched blocks indicate deleted DNA).
  - Wired `tandem_754hap_locus_summary.json.gz` into the Browse UI (attaching to overlapping loci + adding unmatched genuine tandem/segdup arrays, including `TH_097 n=12` and `TH_046 n=8`), with `Polymorphic tandem HERVs` / `All tandem HERV arrays` facets, `Largest tandem array (max copies)` / `Most polymorphic tandem array` sort presets, a quick `Tandem HERVs` filter shortcut, and a 754-hap copy-number detail section with raw ONT R10 verification badges.

---

## Addendum (2026-12-18): Expression Browser, RM 4.2.4 Shard View & Systematic Schematic/Tandem Audit

- **Pushed baseline:** `origin/main` updated to `742aa5c` (`release_id=2026-12-17-bf3a5b7a`).
- **New branch:** `feat-20261218-expr-browser` (`release_id=2026-12-17-7a676cda`, unpushed pending review).
- **Static `docs/js/expr.js` module (lazy-loaded, hashed/stamped via `scripts/rebuild_manifest_and_sqlite.py`):**
  - `Expression & Exons` tab with 4 sub-views: `GTEx + TCGA (recount3)` (`33` TCGA tumor, `24` TCGA matched-normal, `54` GTEx v8 = `111` groups, `28,858` QC-passed samples, `1,127,227` indexed GENCODE v49 + retrotransposon features, zero DNA repeats; defaults to instant `1,259` HML-2 matrix, on-demand `.bin.gz` per-group shards with LRU cap of `24`), `Exonized TEs` (`367,028` links), `Cancer Splicing` (`65,221` retro junctions, `51,584` non-TE novel junctions, `14,669` retro cassette exons), and `Kidney Medulla vs. Cortex (Dual EM)` (`35,789` reference HERV/LTRs >=100 bp + `51` non-reference HERVs; primary `total_tpm` and secondary `non_gencode_tpm` with `host_sub_valid` and `overlap_class`).
  - Per-element `recount3` 111-group panel in record detail sheets (auto-loaded for GRCh38 HML-2; 1-click lazy-load for non-HML-2 records).
  - `Genome-wide (523k / 5.78M)` browse view over RM 4.2.4 stitched HERV/LTRs (`523,082` primary + `35,197` alt/fix/unplaced), all RM 4.2.4 TEs (`5,777,551`), all GRCh38 HML-2 (`1,259`), and non-reference HERV/LINE-1 clusters (`473`).
  - Removed top-of-page `.confound-note` disclaimer banners from `expr.js`; moved method/QC notes into a collapsed `Methods & QC` dropdown on the sub-tab bar.
- **Systematic rendering & data-join fixes in `docs/js/app.js`:**
  - Removed all `Math.max(pPro, pPol)` merges across Class I (`gamma_class1`), Class II (`beta_hervk`), Class III (`spuma_hervl`), and `metaviridae` schematics and route tables (e.g. `HERVH_1q31.1b` now renders `Pro` `128/200 aa` truncated `98%` and `Pol` `102/900 aa` domain fragment `20%` / `80%` absent separately).
  - Aligned `getOrfLengthProfile` with authoritative `o.tier` (`INTACT_FULL`, `PARTIAL_ORF`, `DOMAIN_FRAGMENT`), `o.canon_aa`, and modal ORF length (`0` mismatches across `13,904` `te_orfs`); both `PARTIAL_ORF` and `DOMAIN_FRAGMENT` render proportionally as truncated dashed boxes in `segRect` and `drawL1Box`.
  - Restricted tandem array attachment to `hml2` and `HERV_Retroviridae` records with clade-compatibility checking (`isTandemCladeCompatible`) and skipped cross-build attachment for the `4` T2T-CHM13-only tandem loci (`TH_001`–`TH_004`), eliminating `9` non-HERV (LINE-1 / RT) attachments and wrong-clade grabs (`70` attached + `98` standalone = `168` arrays, `0` dropped).
  - Added `renderTandemSchematicSvg` for all standalone `tandem_herv` records (`0` empty/NaN/undefined across `168` tandem loci and `9,173` `te_loci`).
  - Renamed legacy `x.nf` fixed-locus browse summary wording from `intact Pfam ORF` to `Pfam domain hit`.
- **DarkEpi (uncommitted, unpushed):** Updated `ERVK-7` (`1q22`) strand note from `antisense/pseudogene` to `sense-strand pseudogene` in `scripts/rebuild_expr_tpm_and_herv.py` and `docs/data/expr_profiles.json.gz`, synced `docs/data/manifest.json` SHA-256 (`12/12` DarkEpi unit tests PASS).
- **Verification:** `node --check docs/js/app.js docs/js/expr.js` PASS; `12/12` PanDarkDB unit tests PASS; Node systematic audit (`13,904` ORFs, `9,173` `te_loci`, `168` tandem arrays) PASS; live browser verification on `http://127.0.0.1:8765/` PASS (`0` console errors, `0` localhost HTTP >=400 errors; temporary server stopped afterward).


---

## Addendum (2026-12-18, Wave 2): GENCODE v50 Rebuild, Two-Layer Consensus Schematics, TSDs & Non-HERV Repeats

- **Pushed Wave 1 baseline:** `origin/main` at `0596d10` (`release_id=2026-12-17-c1db9fce`).
- **Branch:** `feat-20261218-v50-schematics` (`release_id=2026-12-18-91f097b2`, unmerged and unpushed pending review).
- **Primary input versions (tracked in `pipeline/versions.json`):**
  - `GENCODE v50` (June 9, 2026; GRCh38.p14 / Ensembl 116; `78,941` genes, `646,577` transcripts; `78,696` primary genes in the `recount3` master BED12; `73` added, `31` removed vs. v49).
  - `RepeatMasker 4.2.4` / `CONS-Dfam_4.0` (`5,777,551` total TE rows; `3,826,266` retrotransposons in the `recount3` master BED12; `0` DNA repeats).
  - `L1.3` (`L19088.1`) consensus reference for LINE-1 coordinate projection (3'-anchored shift for older subfamilies such as `L1PA3`).
  - `HPRC` Release 2–3 phased assemblies (`754` haplotypes, `377` donors; `690` R3 + `64` R2; sex-gated) and `HPRC` Release 2 `hprc-v2.0-mc-grch38.wave.vcf.gz`.

### Before vs. After Counts (`0596d10` -> `2026-12-18-91f097b2`)

| Metric | Wave 1 (`0596d10`) | Wave 2 (`91f097b2`) |
| --- | ---: | ---: |
| `browser_catalog_records` (deduplicated) | `65,668` | `76,933` |
| `lncrnas` (`lncrna_te_exons.json.gz`, strict `lncRNA` biotype) | `17,277` | `28,668` |
| `pseudogenes` (`pseudogenes_te.json.gz`) | `14,699` | `14,466` |
| `noncoding_unique_in_browser` (`noncoding_1992.json.gz` remainder) | `29` | `136` |
| `expr_rc3_features_full_pax` (v49 -> v50 + retro) | `3,904,920` | `3,904,962` |
| `expr_rc3_features_indexed` (111 groups, `28,858` samples) | `1,127,227` | `1,177,387` |
| `expr_rc3_exon_tx_links` (`exonized_tx_links_0..4.json.gz`) | `367,028` | `417,814` |
| `LTR::CANCER_SPECIFIC_STRICT` | `1,278` | `1,442` |
| `GENE::CANCER_SPECIFIC_STRICT` | `116` | `124` |
| `cancer_junctions_nonte_ge5.json.gz` | `51,584` | `50,564` |
| `public_kidney_herv_rows` (ref HERV/LTRs >=100 bp) | `35,789` | `35,847` |
| Two-LTR HERVs in `te_cons_profiles.json.gz` (`7,899` total) | `1,105` (v1) | `1,838` (v2) |
| Conservative flanking TSDs resolved (`herv=946, solo_ltr=290, l1=1,070`) | — | `2,306` |
| Non-HERV TE repeat & SVA VNTR loci (`nonherv_te_repeats.json.gz`) | — | `22,928` (`11,715` polymorphic) |

- **Consensus schematics, TSDs & ORF break coordinates (`docs/data/te_cons_profiles.json.gz`, `docs/js/app.js`, `docs/js/expr.js`):**
  - Replaced `rm_id`-fragmented profiles with stitched RM `4.2.4` / Dfam `4.0` alignments (`--stitched-tsv`), strict cognate `paired_ltr_matches`, monotonic L1 adjacent stitching, and `hg38.p14.fa` extraction (`7,899` profiles: `3,031` HERVs, `1,838` two-LTR, `6,099/6,859` aligned with exact stop/frameshift/start-loss coordinates, `2,306` conservative flanking TSDs).
  - Two-layer schematics show retained non-coding/broken genomic DNA in solid slate (`#cbd5e1` / `#64748b`) distinct from hollow red-dashed deleted DNA (`#fff5f5` / `#b91c1c`), exact LTR subfamily and truncation, nested TE triangles, merged `Pro-Pol` where Dfam `4.0` shares identical ORF coordinates (e.g., `HERV17-int` / `CURATED_ERVW-1`), and collapsible 1-based GRCh38 break tables (removing vague `"ORF2p disrupted by premature stop / frameshift"` text).
  - Fixed `gamma_class1` and `sololtr_locus` dispatch so `HERVH_1q31.1b`, `CURATED_ERVW-1`, and solo-LTRs render the two-layer consensus schematic.
  - Updated tandem HERV schematics (`renderTandemArrayTracksSvg`) to plain-English Panel A (single copy) + Panel B (multi-copy allele tracks), identical homologous copy coloring, and dashed intervening-DNA linkers between every copy on `SEGDUP_ARRAY_*` chains (e.g., `TH_002_ERVL_chr16_34607k`, which adds `3,392 bp` per copy including `~1.7–1.8 kb` intervening DNA rather than a shared-LTR tandem provirus).
  - Embedded catalog schematics (`renderCatSchematicForExpr` with exact `rm424_id` matching) at the top of `Expression & Exons`, indexed feature, and `Kidney Medulla vs. Cortex` drawers, plus clickable `Open` links in `herv`/`hml2` shard tables and `_new` suffix stripping in UI titles.
- **Autosomal `POLYLTR_*` frequency fix (`scripts/integrate_rebuild_20261217.py`, `docs/data/te_loci.json.gz`, `docs/data/hml2_322.json`):**
  - Removed the `chrX`/`chrY`-only guard that updated `nh=754` without updating autosomal `np`/`pf` (fixed `4,676` direct + `30` merged-leg + `37` zero-to-`None` rows in `te_loci`, including `245` autosomal `0/754` rows such as `POLYLTR_LTR16D2_chr12_10961538`, plus `4` `POLYLTR_LTR5_Hs` solo-LTRs in `hml2_322.json`).
  - Attached HPRC Rel. 2 wave VCF summaries (`polyltr_sv`) to `563` loci and cleared `66` `<100 bp` reference seeds (below the 100-bp unique-flank extractor minimum) to `nh=0, pf=None` with `nh_note`. Only `1` GRCh38-present locus remains at `0%` (`POLYLTR_PRIMA4_LTR_chr19_54679941`, `223 bp`, absent `463/463` in HPRC Rel. 2).
- **Non-HERV TE repeats & SVA VNTRs (`docs/data/nonherv_te_repeats.json.gz`, `docs/js/expr.js`):**
  - `22,928` loci (`11,715` locus-contained polymorphic, separated from encompassing regional SVs): `SVA_VNTR_POLYMORPHIC` (`2,148`), `SVA_TANDEM_CLUSTER` (`26`), `L1_SEGDUP_CLUSTER` (`940`), `L1_TANDEM_CLUSTER` (`15,282`), `ALU_TANDEM_CLUSTER` (`4,532`). Exposed as a lazy-loaded dataset in the `Genome-wide` browse view.
- **GENCODE v50 expression atlas, lncRNAs & pseudogenes:**
  - Rebuilt `lncrna_te_exons.json.gz` (`28,668 / 34,866` lncRNAs, `27,873` with retrotransposon exons) and `pseudogenes_te.json.gz` (`14,466` pseudogenes, including `ENSG00000287839.3` bidirectional link with `hml2:GEVE_HML-2_chr1_155627590`, alias `ENSG00000246203`) via `scripts/rebuild_lncrna_pseudogenes_gencode.py`.
  - Re-quantified all `111 / 111` `recount3` groups (`28,858` QC-passed samples) against GENCODE v50 (`137` files, `186 MB` on disk, max expr file `features_sine_2.json.gz` `3.99 MB`). Indexed counts by class: `72,018` GENE, `246,344` LTR, `359,051` LINE, `496,085` SINE, `3,717` Retroposon, `172` PLE (`0` DNA repeats).
  - Updated `docs/js/expr.js` to load all `5` exonized-link shards (`exonized_tx_links_0..4.json.gz`, `417,814` links) and added an Ensembl-prefix fallback (`lnc:`/`pg:`/`ncg:`) in `docs/js/app.js` so existing bookmarks and `DarkEpi` URLs continue to resolve across biotype changes.
  - Re-aggregated `public_kidney_medulla_herv_tpm.json.gz` (`35,847` ref HERVs + `51` non-ref; v50 `overlap_class` and v50 `recount3` comparisons) and refreshed `expr_rc3` on `228/228` `tandem_754hap_locus_summary.json.gz` loci (`224/228` linked; 4 CHM13-only; all 4 ONT R10 verification badges preserved).
  - **Final `docs/` footprint:** `299 MB` total (`186 MB` `docs/data/expr/`, `98 MB` `docs/data/shards/`), largest single file `docs/data/shards/te_json/chr1.te.json.gz` (`6.80 MB` / `6.49 MiB`), well under GitHub's `100 MB` per-file and `1 GB` GitHub Pages limits.

### Wave 2 Slurm Job Outcomes (Pax)

| Job ID | Name | Tasks / State | Exit | Elapsed | Notes |
| --- | --- | --- | --- | --- | --- |
| `8428672` | `gc_update` | `1` `COMPLETED` | `0:0` | `00:05:28` | GENCODE v50 download, master BED12, exonized TSV, unified GTF |
| `8428699` | `rc3_jm50` | `1` `COMPLETED` | `0:0` | `00:10:51` | Cancer splicing junctions & cassettes re-annotated to GENCODE v50 |
| `8428698` | `rc3_tpm50` | `81` `COMPLETED`, `1` `FAILED`, `29` `OOM` | — | — | Task `0` was header row; `29` largest tasks exceeded `24G` (rerun below) |
| `8428889_111` | `rc3_tpm50` | `1` `COMPLETED` | `0:0` | `00:00:26` | Missing group 111 (off-by-one header fix) |
| `8456514` | `rc3_tpm50b` | `5` `COMPLETED` (`1-5`) | `0:0` | `00:30:28..00:54:01` | Largest 5 groups rerun at `96G` (`BRCA` peaked `42.9 GB`) |
| `8456515` | `rc3_tpm50m` | `24` `COMPLETED` (`6-26,29-31`) | `0:0` | `00:28:10..00:40:15` | Remaining 24 OOM groups rerun at `64G` (`111/111` total OK) |
| `8456517` | `rc3_sh50` | `1` `COMPLETED` | `0:0` | `00:13:30` | Merged `111/111` groups, patched `56,952` + `9,495` v2 clades, built `137` web shards |
| `8428984` | `te_cons_prof` | `1` `COMPLETED` | `0:0` | `00:00:49` | `te_cons_profiles.json.gz` v2 (`7,899` profiles, `2,306` TSDs) |
| `8428985` | `nonherv_rep` | `1` `COMPLETED` | `0:0` | `00:03:53` | `nonherv_te_repeats.json.gz` v2 (`22,928` loci) |
| `8462308` | `v50_down` | `1` `COMPLETED` | `0:0` | `00:01:05` | Kidney dual-EM v50 re-aggregation + tandem `expr_rc3` refresh |

### DarkEpi Cross-Check & Link Update (Uncommitted, Unpushed)

- Running `DarkEpi` `tests/test_darkepi.py` against the GENCODE v50 `PanDarkDB` bundle caught `7` UIDs (`20` rows) pointing to `lnc:ENSG*` that moved to `ncg:ENSG*` because `6` are `TEC` biotype in GENCODE v50 (`ENSG00000278862`, `279315`, `279860`, `279869`, `279972`, `280228`) and `1` was retired/merged in v50 (`ENSG00000248461` / `LINC02119`, overlapping `GDNF-AS1` `ENSG00000248587`). Applied a byte-exact `lnc:` -> `ncg:` update to those `20` rows in `DarkEpi/docs/data/epitopes.json` and updated its SHA-256 in `DarkEpi/docs/data/manifest.json` (`350/350` direct links now resolve).
- Extracted GENCODE v50 `recount3_coverage_TPM` values for `75/77` `DarkEpi` ENSGs (`ENSG00000238266` and `ENSG00000248461` absent in v50) and saved them to conversation scratch rather than overwriting `DarkEpi/docs/data/expr_profiles.json.gz` directly. Across `71` matched `both` ENSGs, TCGA correlated closely (Spearman `0.900`, `pct>1` `0.932`), while GTEx shifted on `8` genes by `>5x` (`>1 TPM`; Spearman `0.621`) because `recount3` bigWigs are unstranded and do not exclude overlapping exons (most notably `PCAT7` / `ENSG00000231806.5`, which overlaps antisense `FBP1` and `FBP2` on `chr9q22.32` and jumps `4.77 -> 60.84 TPM` in Liver, plus `7` antisense/overlapping loci moving from `~0` in GTEx portal RNA-SeQC to `1–7.5 TPM`). Two post-v26 genes (`ENSG00000286230`, `ENSG00000298500`) are also newly quantified in v50. Replacing `DarkEpi` expression profiles therefore belongs in a dedicated safety-tier and `expr_status` review rather than a silent swap.

### Caveats & Verification

- **Kidney secondary unified EM:** Primary `total_tpm` comes from the HERV-only + `75` non-reference EM (GENCODE-independent); secondary `non_gencode_tpm` and the shared `D_eff` denominator still come from the unified `602,056`-feature GENCODE v49 + HERV EM. Overlap classes and `recount3` comparisons use GENCODE v50. Disclosed in `public_kidney_medulla_herv_tpm.json.gz` and the `Methods & QC` dropdown.
- **Hardcoded metadata string on Pax:** `recount3_bw_retro_tpm_group.py` still writes `denom_definition: "sum(mean0_GENCODE_v49) + ..."` inside individual Pax `track4_recount3_bw_tpm_v50/per_group/*.json` receipts even though the actual `--bed` and `--denom-npy` inputs were GENCODE v50 (`3,904,962` loci, `78,696` primary genes).
- **Retained v49 backup on Pax:** `track4_recount3_bw_tpm` (`3.4 GB`) was kept alongside `track4_recount3_bw_tpm_v50` (`3.5 GB`) untouched pending approval to delete.
- **Track 3b (controlled-access dbGaP):** Remains paused because Tufts Pax Tier 1 HPC cannot host raw dbGaP GTEx/TCGA BAMs/FASTQs and strict `$0` policy rules out paid cloud egress. Unsent email drafts in Tufts Outlook Web and Gmail remain untouched.
- **Verification:** `node --check docs/js/app.js docs/js/expr.js` PASS; `PanDarkDB` `13/13` `unittest` PASS (`5.338s`, `0` warnings, `release_id=2026-12-18-91f097b2`); `DarkEpi` `12/12` `unittest` PASS (`1.338s`) plus byte-exact UID/manifest re-check (`2/2` PASS, `0.386s`); Node SVG audit (`7,899` consensus + `228` tandem SVGs, `0` failures); live browser spot-check on `http://127.0.0.1:8765/` PASS (`0` console errors, `0` localhost HTTP `>=400`, all `5` exonized-link shards loaded, embedded Kidney drawer schematic verified; subsequent 3-count label fix in `expr.js` and Ensembl-prefix fallback in `app.js` verified via `node --check` and full `13/13` unit tests; temporary preview server stopped).
