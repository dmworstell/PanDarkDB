# Step 0 — Input Audit & Verification Receipt

- **Date:** 2026-12-17
- **Workspace:** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/`
- **Machine-readable companion:** `receipts/step0_input_verification.json` and `receipts/chr22_rm_comparison.json`

## 1. Existing RepeatMasker & Cytoband Inputs (Audited & Replaced)

| File | Verified Version / Provenance | Size / Rows | Audit Finding | Decision |
| --- | --- | --- | --- | --- |
| `lncrna_project/.../hg38.p14.fa.out` | RepeatMasker `4.1.5` (`-s`), `rmblastn 2.14.0+`, `CONS-Dfam_withRBRM_3.7` (Aug 2023, `-norna`) | 5,743,140 lines | Dated library (3.7 vs 4.0); excludes rRNA/snRNA/tRNA | **Replace** with RM `4.2.4` + patched `CONS-Dfam_4.0` |
| `lncrna_project/.../hg38.p14.fa_LTR_ONLY.out` | Derived from Aug 2023 RM `4.1.5` | 787,394 lines | Dated library | **Replace** from new RM `4.2.4` run |
| `pan_herv_project/inputs/hg38_rmsk.txt.gz` | Legacy `open-4.0.5` | 155,633,856 bytes | Byte-identical to UCSC `rmsk.txt.gz` (`Last-Modified: 2022-10-19`) | **Do not reuse** for catalog rebuild |
| `pan_herv_project/inputs/hg38_hml2_rmsk.out` | Substring-grep extract | 14,587 lines | **86.8% non-HML-2 contamination** (`LTR50=2,517`, `LTR54=1,156`, `LTR52=1,153`, `LTR56=1,077`, `LTR54B=918`, `HERVK9-int=727`, etc.); only 1,924 true HML-2 rows (`LTR5_Hs=400`, `LTR5A=415`, `LTR5B=489`, `LTR5=306`, `HERVK-int=314`) | **Reject** |
| `083123_hg38_p14_HERVs_HS_LS_CytoBand.gtf` | Pre-AI `Convert_out_to_gtf.sh` output | 787,393 exons / 554,342 `gene_id`s | Groups solely by RM `$15` ID without internal-to-LTR provirus stitching; writes `perc_div` (`$2`) into GTF score column 6; includes alt/fix/unplaced contigs (51,096 rows) with fabricated fake cytoband prefixes (e.g. `10_GL383545v1_alt_...`) | **Reject & replace** |
| UCSC `cytoBandIdeo.txt.gz` | Official UCSC (`2022-10-29`) | 12,122 bytes (862 primary bands, 687 alt/fix rows) | Clean, saved to `inputs/ucsc/cytoBandIdeo.txt.gz` | **Use** |

## 2. RepeatMasker `4.2.4` + `CONS-Dfam_4.0` Verification (`chr22` Benchmark)

- Installed RepeatMasker `4.2.4` (`rmblastn 2.14.1`, `trf409.linux64`, HMMER, `FamDB 3.0.0`) under `tools/RepeatMasker`.
- **Upstream Dfam 4.0 `SearchStages` patch:** Moved 26 ERV-int/MaLR-int consensus models from Stage 50 (`shortlib`, 1,075 -> 1,049) to Stage 70 (`retrolib`, 101 -> 127) and rebuilt BLAST databases (unpatched backup retained at `CONS-Dfam_4.0/homo_sapiens.orig_unpatched`).
- **Benchmark job `8389081` (`rm424_chr22_bench`, `chr22.fa` 50.8 Mb, `-e rmblast -s -species "homo sapiens" -pa 2 -gff`):** `COMPLETED`, elapsed `01:00:28`, `MaxRSS=2.13 GB`, `ExitCode 0:0`.
- **Comparison job `8392356` (`cmp_chr22`):** `COMPLETED`, `00:00:07`, `ExitCode 0:0`:
  - Total rows on `chr22`: `80,729` (`4.2.4`) vs `80,263` (`4.1.5`).
  - `LTR` rows: `8,135` (`2,491,754 bp`) -> `8,350` (`2,521,297 bp`).
  - HML-2 preservation: `35/35` rows preserved (`LTR5_Hs=12`, `HERVK-int=8`, `LTR5A=6`, `LTR5B=5`, `LTR5=4`); `22q11.21` (`18938674..18947848`) and `22q11.23` (`23536062..23548428`) intact with zero shredding.
  - Updated HERV-H LTR taxonomy (Carter et al. 2022): `LTR7` (`13->0`), `LTR7B` (`11->2`), `LTR7Y` (`8->1`) cleanly resolved into `LTR7B2/B3/BC/d1/d2/D3/u2/up1/up3/YY` (total `32->32`).
  - Added models: `DIRS-1a/1b/1c_Amnio` (`+135`), `ERVL16A/C/E2-int`, `MLT1N2-int`, `ERVL67B-int`, `ERVL40-int` (replacing `HERVL40-int`), `ERVL108-int`, and `PLE` (`5`). Standard eukaryotic ancestral rRNA hits (`SSU-rRNA_Cel=2`, `LSU-rRNA_Cel=1`) reflect running without `-norna` (3/80,729 rows).
- **Full genome run (`8392374`, `rm424_hg38`):** 155 chunks (`25 Mb` core + `100 kb` interior padding covering all 711 `hg38.p14` sequences, `3,299,210,039 bp`). Merged by `(seg_id, rm_id)` group midpoint with `exact_dups == 0`.

## 3. HPRC Rel. 2/3 & HGSVC3 Pangenome Inputs

- **`manifests/hprc_754_resolved_urls.tsv`:** `754` phased haplotype assemblies (`690` Rel. 3 + `64` Rel. 2), `0` duplicates, **`377` unique donors** once `hg002v1.1.mat_MT.PanSN` and `hg002v1.1.pat.PanSN` are normalized to `HG002`.
- **`hg002v1#1` split bug verified:** Across all 754 `pan_herv_project/extraction/GRCh38/per_assembly_manifests/*.tsv`, only 753 distinct `id_full` values existed because both `hg002v1.1.mat_MT.PanSN` and `hg002v1.1.pat.PanSN` emitted `hg002v1#1`, whereas `pan_herv_clean_pfam_orfs_GRCh38.tsv.gz` used `hg002v1#mat` and `hg002v1#pat`. This caused all 1,110 withheld `denom_mismatch_hg002_split` rows in PanDarkDB.
- **Manuscript sampling frame overlap (`human_sample_frame.tsv`, 293 donors):** `232` donors overlap HPRC-377 (including `HG002`); `61` donors are HGSVC3-only (e.g. `HG00096`, `HG00171`, `HG00268`).
- **`hprc-v2.0-mc-grch38.wave.vcf.gz`:** Symlinked into `inputs/hprc/` with downloaded `.tbi` index (`2.2 MB`); 232 samples (`CHM13` + 231 diploid donors).
- **`assembly_solo_discovery_20260721_v2`:** 79 non-catalog candidate families (19 `AUTHENTICATED_TSD_SINGLE_COPY_IN_EMPTY_ORTHOLOG`; 4 proviruses mapping to `HML-2_19p12b`, `HML-2_19p12d`, `HML-2_Xq21.33`, and `HML-2_19p12_new`), plus 52 HGSVC3 graph-only assembly families.
- **Canonical HML-2 defects found and corrected in rebuild:**
  1. `HML2_project/scripts/hprc/orf_analysis.py` line 2039 still had `"rec_2": (8410, 8466)` (clipping the trailing `A` of `TGA`, 317 nt); patched to `(8410, 8467)` (318 nt, 105 aa + `*`) in `scripts/orf_analysis_rec8467.py`.
  2. `HML-2_8q24.3c` carried stale CHM13 coordinates (`chr8:146196391-146203288`, past GRCh38 `chr8` end `145138636`) in legacy tables; fixed to GRCh38 `chr8:145021244-145028834` (`-`).
  3. `CURATED_ERVK-28` (`chr19:27638482-27646483`) was misannotated in legacy notes as `HML-2 19p12b (HERV-K113)`; it is `19q12`, whereas `HERV-K113` (`19p12b`) is at GRCh38 empty site `chr19:21658733-21658734` (`chr19_GL383575v2_alt:10454-19925`, `-`).
  4. Legacy `pan_herv` CHM13 extraction leaked `Yq11.23a/b` onto 553 `Xq12_OK` haplotypes; corrected via single-copy non-PAR/non-XTR sex-marker gating (`SEX_X_{DMD,AR,XIST}`, `SEX_Y_{SRY,UTY,KDM5D}`, all 6 verified 2,500/2,500 bp `MAPQ=60` unique on GRCh38).

## 4. dbGaP & Public Expression Metadata Audit

- Controlled-access credentials verified present at `/cluster/home/dworst01/.pandarkdb_keys/` (`700` dir, `600` files; dbGaP Project #31601 through 2027-02-24).
- Legacy `/cluster/tufts/coffindbgaptcga` and `/cluster/tufts/coffindbgapshs` mounts are absent on Pax; `/cluster/tufts/coffinlab/gtex` is owned by `jcoffin:coffinlabgtex` (user `dworst01` is not a member; never accessed).
- Public GDC API (Data Release 46.0, 2026-08-10): `11,505` controlled TCGA `STAR 2-Pass Genome` RNA-Seq BAMs across all 33 cancer projects.
- Public GTEx v10 `SampleAttributesDS.txt`: `19,788` `SMAFRZE==RNASEQ` samples across 68 tissues, including `11` `Kidney - Medulla` samples.
- Public ENA/SRA `SRP012682` (`ncbi.dbgap`): `24,455` total runs (`22,544` RNA-Seq, `12,855` unique `SAMPID`s across 54 tissues, `10,924` overlapping GTEx v10 `SMAFRZE==RNASEQ`, `8,864` missing). **`Kidney - Medulla` = `0` runs in `SRP012682`** (only hosted on AnVIL/Terra/DRS for GTEx v8+/v10, explaining 0 Run Selector hits for "Medulla").
