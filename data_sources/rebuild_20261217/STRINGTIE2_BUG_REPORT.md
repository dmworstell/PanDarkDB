# StringTie2/3 Bug Investigation, Root-Cause Audit, and Patch Report

**Date:** 2026-12-17  
**Target pipeline:** PanDarkDB on Tufts Pax (`/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/`)  
**Installed stock binary (unmodified):** `/cluster/tufts/coffinlab/dworst01/condaenv/StringTie_Env/bin/stringtie` (`v2.2.1`, tag `v2.2.1`, commit `c5b18b0807`, released 2022-01-26)  
**Upstream reference built (unpatched):** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/stringtie_patched/stringtie_upstream` (`v3.0.4`, `master` HEAD `7732116c9c817db2ae90add21b77f80ee2fb7c0a`, pushed 2026-12-10; latest tagged release is `v3.0.3`, `3436ad6dfd`, 2025-11-13)  
**Patched binary:** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/stringtie_patched/stringtie` (`v3.0.4` + `stringtie_fix.patch`)  
**Patch file:** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/stringtie_patched/stringtie_fix.patch` (`2 files changed, 101 insertions(+), 21 deletions(-)`)  
**SHA-256 checksums:**
- `stringtie`: `c9e11dc6479c6bf1520d7b35df76e6d0c1a164599e58b450971ee6d0f606e9d8`
- `stringtie_upstream`: `306440fce44ca5c046a6ec0bf891b23fdc6a5861eae491312364c91f6080d92b`
- `stringtie_fix.patch`: `ca96f44c5ec493895f20256af5e2147847d984bfe0f44bc27b9f5363f2e8fcdb`

---

## 1. Executive Summary

Querying the public GitHub REST API across `gpertea/stringtie` (and all of `org:gpertea`) returned **exactly two** issues involving Daniel Worstell (`dmworstell`): **#384** (authored by `dmworstell`) and **#333** (commented on by `dmworstell`). **Both remain open, and neither received any reply from `gpertea` (Geo Pertea).**

Tracing the C++ source code shows that **none** of the underlying defects were fixed between `v2.2.1` (Jan 2022) and `v3.0.4` (`HEAD` `7732116`, Dec 2026). On our synthetic reproduction suite, `v2.2.1` and unpatched `v3.0.4` fail identically on every test case:

1. **Issue #384 (unannotated exon dropped in both guided and unguided mode):** In `print_predcluster` (`rlink.cpp:19501-19506` in `HEAD`; `16670-16675` in `v2.2.1`), every novel short-read isoform overlapping a higher-coverage isoform is dropped if its first or last exon is `< longintronanchor` (**25 bp**, hardcoded in `rlink.h:33`), even when the user passes `-a 5`. Long reads (`tlen < 0`) already relax this to `junctionsupport` (`-a`), whereas short reads (`tlen > 0`) are permanently locked at 25 bp. A second 25-bp cliff sits in `count_good_junctions` (`rlink.cpp:17724`), which silently raises the required splice anchor from `-a` to 25 bp whenever all reads crossing a novel junction carry mismatches (`NM/len > 0.02` or soft-clip near splice) or `NH > 2` (multimappers) and no read has both anchors `> 25 bp`. We confirmed the exact 24 vs. 25 bp cutoff in synthetic BAMs and observed a sharp **166-fold discontinuity** in real human kidney cortex `SRR12937849` assembled by stock `v2.2.1` (`24 bp: 2` vs. `25 bp: 333` vs. `26 bp: 74` among multi-exon transcripts in multi-transcript genes).
2. **Issue #333 (guided `-G` transcripts never extend into read-supported 5'/3' UTRs):** `build_graphs` (`rlink.cpp:14681-14721`) emits artificial `guideedge` splits at guide boundaries (`source2guide`/`guide2sink`), `store_transcript` (`rlink.cpp:10063-10110`) hard-clamps `nodestart = t->start` and `nodeend = t->end`, and `printResults` (`rlink.cpp:22499-22510`) discards the longer ends of any equal-intron-chain novel prediction in favor of the guide's coordinates.
3. **Additional hardcoded CLI overrides and HERV/TE-dropping bugs:** `-j 0.01` is silently truncated to `0` by `s.asInt()` (`stringtie.cpp:1575`); `-c < 1` is ignored by four hardcoded `>= 1` / `< 1` checks; `-f` is ignored by hardcoded 10% (`ERROR_PERC = 0.1`) cutoffs for novel isoforms overlapping guides (including **cross-strand** and **strictly intronic** transcripts in `printResults:22233-22270`), 2-exon isoforms (`rlink.cpp:19834`), and a hardcoded 1% junction-fraction floor (`rlink.cpp:14395`); `-M 1` is silently reduced to `0.9` (`mcov * (1 - ERROR_PERC)`) for unstranded single-exon bundles (`rlink.cpp:15848`), dropping 100%-multimapping solo LTRs/HERVs; and clean `NH > 2` multimappers are tagged as mismatched junctions (`rlink.cpp:999`).

We built a minimal, clean patch on `v3.0.4` (`HEAD` `7732116`) adding three opt-in flags (`--keep-short-exons`, `--extend-guides`, `--respect-filters`) plus fixing `-j` to parse as `float`. With the new flags omitted, the patched binary is **bit-for-bit identical** to upstream `v3.0.4` across guided, unguided, and `-e` runs, passes **all 11/11** upstream `run_tests.sh` tests (human-chr19 short, long, mixed, `-N`, `--nasc`, `--ptf`), and passes `test_merge_policy.sh`. With the opt-in flags enabled, it rescues all **17/17** reproduction and edge-case loci while rejecting below-threshold negative controls and shrinking `0` reference guides on real human-chr19 short-read and long-read BAMs.

---

## 2. GitHub Issues Involving `dmworstell`

API queries executed on 2026-12-17:
- `repo:gpertea/stringtie commenter:dmworstell` -> 1 result (`#333`)
- `repo:gpertea/stringtie author:dmworstell` -> 1 result (`#384`)
- `repo:gpertea/stringtie involves:dmworstell` -> 2 results (`#384`, `#333`)
- `org:gpertea involves:dmworstell` -> 2 results (`#384`, `#333`)

### Issue #384 (authored by `dmworstell`)
- **URL:** `https://github.com/gpertea/stringtie/issues/384`
- **Title:** *Stringtie not identifying unannotated exon (annotated or de novo assembly)*
- **State:** `open` (created `2022-11-08T22:20:15Z`; updated `2023-10-11T18:17:44Z`; 1 comment)
- **Reply from `gpertea`:** **None.**
- **Other commenters:** `rahil19` (2023-10-11) reported two related issues on `v2.2.1` (missing UTRs past CDS-only `-G` guide boundaries, and missing de novo assemblies at the right end of the genome).
- **Exact text from `dmworstell`:**
  > I am running into a similar issue to other users where areas with plenty of RNAseq coverage in IGV are not being properly included in the assembly, even when I make the command parameters hyper-sensitive (realistically, far too sensitive to be useful).
  >
  > Here's an example where an exon that likely should be in the 5' UTR of the SERPING1 gene isn't being included:
  >
  > This is obtained using the following command:
  > `stringtie -o output_stringtie.gtf -G hg38_genes.gtf -v -m 30 -a 5 -t -j 0.01 -c 0.01 -s 1 -M 1 -f 0 -g 0 -u -p 8 filename.bam`
  >
  > This is with stringtie version 2.2.1
  > The reads were mapped to hg38 with Hisat2 version 2.2.1, and specifically the reads mapping across the junction that is aberrantly not included in the stringtie output include a XS tag ("+" in this case).
  >
  > Unfortunately, unguided predictions using stringtie have the same problem:

- **Direct inspection of `dmworstell`'s IGV screenshots** (downloaded from GitHub issue #384):
  - Window: ~32 kb on `chr11` covering `SERPING1` (`+` strand; MANE Select `ENST00000278407.9` exon 1 `57597685-57597722` [38 bp], exon 2 `57598249-57598321` [73 bp], exon 3 `57599879-57600377` [499 bp], exon 8 ending at `57614848`). Visible BAM suffix: `...3MEACXX_US-1494955_TA...A_L005_coordSorted.bam`. On Pax, `lncrna_project/rnaseq/processed_data/mapped_reads/hisat2/{Control_Brain,GBM/bam}` and `lncrna_project/scripts/StringTie_scripts/` are currently empty (earlier BAMs were cleared).
  - Pixel calibration of `issue384_guided.png` (2776 x 800): `SERPING1` exons 1-8 span `x=1469..2750` (1,281 px over 17,163 bp = **13.40 bp/px**). The unannotated upstream 5' exon sits at `x=413` (~`chr11:57.5835 Mb`, ~14.1 kb upstream of `SERPING1` exon 1) and is **1 px wide (~13-14 bp, strictly `< 25 bp`)**, supported by **~12 spliced reads** whose left segments are colored bright green (mismatch/soft-clip indicator) with a small orange coverage tick above them, splicing across ~14 kb into `SERPING1` exon 1 (plus a faint arc to exon 2). In the guided track, `STRG.18534.1` starts upstream of canonical RefSeq exon 1; in the unguided track, `STRG.21322.1` starts at canonical exon 1. Neither includes the upstream exon.

### Issue #333 (commented on by `dmworstell`)
- **URL:** `https://github.com/gpertea/stringtie/issues/333`
- **Title:** *Can stringtie add UTR to guided transcripts?*
- **Author:** `krabapple` (created `2021-07-12T21:06:32Z`)
- **State:** `open` (updated `2026-06-25T01:23:34Z`; 4 comments)
- **Reply from `gpertea`:** **None.**
- **Summary of `krabapple`:** Passed a CDS-only reference GTF via `-G` and observed that StringTie never extended guided transcript boundaries into well-covered 5' or 3' UTRs visible in IGV.
- **Summary of `dmworstell`'s comment** (`issuecomment-1307897900`, `2022-11-08T22:15:13Z`, 5 minutes before opening #384): Posted the same `SERPING1` example, exact command, and both IGV screenshots, asking *"Were you able to solve this problem?"*
- **Other commenters:** `andreaswallberg` (2021-12-25) and `ddifraia` (2024-08-23) asked if it was solved; `CurtisWakeling` (2026-06-25) noted a workaround of running unguided and merging via `gffcompare`, and flagged wanting coverage-based trimming of low-coverage UTR tails to behave properly.

---

## 3. Exact C++ Root Causes & Upstream Status (`v2.2.1` vs `v3.0.4` HEAD)

All defects below are present identically in both `v2.2.1` (`c5b18b0807`) and `v3.0.4` (`HEAD` `7732116c9c`). None were fixed upstream.

| # | Defect | Function | `v2.2.1` line | `v3.0.4` (`HEAD`) line | Modes affected | Ignored CLI flag |
|---|---|---|---|---|---|---|
| **1a** | Novel overlapping short-read prediction dropped if first or last exon `< longintronanchor` (**25 bp**); only long reads (`tlen < 0`) relax to `junctionsupport` (`-a`) | `print_predcluster` | `rlink.cpp:16670-16675` | `rlink.cpp:19501-19506` | Guided & unguided | `-a` |
| **1b** | Anchor silently raised from `-a` to **25 bp** when `nreads - nm < junctionthr && !mm` (all spanning reads flagged `nm` and exon `<= 25 bp`), zeroing `nreads_good` | `count_good_junctions` | `rlink.cpp:15684` | `rlink.cpp:17724` | Guided & unguided | `-a` |
| **1c** | Clean multimapping reads with `NH > 2` increment `junc->nm` (marked as "bad/mismatched"), feeding into #1b and `higherr` filtering | `processRead` | `rlink.cpp:459` | `rlink.cpp:999` | Guided & unguided | `-u`, `-M` |
| **2a** | Guided transcripts always inject `guideedge` splits (`source2guide`/`guide2sink`) at annotated `start`/`end` | `build_graphs` | `rlink.cpp` (equivalent loop) | `rlink.cpp:14681-14721` | Guided (`-G`) | — |
| **2b** | Guided transcripts hard-clamp `nodestart = t->start` and `nodeend = t->end` (skipping nodes before `t->start` and setting `lastex` at `t->end`) | `store_transcript` | `rlink.cpp:9530, 9546` | `rlink.cpp:10063-10110` | Guided (`-G`) | — |
| **2c** | Merging equal-intron-chain predictions (`equal_pred`) lets the guide win unconditionally and overwrites longer novel `start`/`end` with the guide's coordinates | `printResults` | `rlink.cpp:17980` | `rlink.cpp:22499-22510` | Guided (`-G`) | — |
| **3** | `-j` is parsed as `int` (`s.asInt()`), silently truncating `-j 0.01` to `0` (breaking fractional `1/NH` thresholds and letting 0-weight/1-read junctions through) | `processOptions` | `stringtie.cpp:1115` | `stringtie.cpp:168, 1575` | All | `-j` |
| **4a** | Hardcoded `10%` (`ERROR_PERC = 0.1`) coverage floor deletes novel predictions overlapping a guide with `cov < 0.1 * guide_cov` | `print_predcluster` | `rlink.cpp:16666` | `rlink.cpp:19495` | Guided (`-G`) | `-f` |
| **4b** | Hardcoded `10%` suppression of **any** non-guide prediction overlapping a guide's genomic *span* (`start..end`), **without checking strand or exon overlap** (kills antisense and intronic HERVs) | `printResults` | `rlink.cpp:17803-17831` | `rlink.cpp:22233-22270` | Guided (`-G`) | `-f` |
| **5** | Hardcoded `cov >= 1` / `cov < 1` thresholds block low-coverage transcripts (`< 1x`, e.g. sparse or `1/NH`-weighted HERV loci) | `parse_trf`, `find_transcripts`, `print_predcluster` | `rlink.cpp:11298, 11426, 12746, 16947, 16982` | `rlink.cpp:12436, 14135, 19833, 19870` | Guided & unguided | `-c` |
| **6** | Hardcoded `lowcov = 1.5`, `lowisofrac = 0.02`, and 2-exon `cov < 0.1 * usedcov` drop novel 2-exon isoforms overlapping a host gene (even in unguided mode) | `print_predcluster` | `rlink.cpp:16946-16948` | `rlink.cpp:19832-19834` | Guided & unguided | `-c`, `-f` |
| **7** | Unstranded single-exon bundles check `multi/cov <= mcov * (1 - ERROR_PERC)` (`0.9` at default `-M 1`), dropping 100%-multimapping solo LTRs/HERVs (stranded bundles at `16065` check `<= mcov`) | `build_graphs` | `rlink.cpp:14230` | `rlink.cpp:15848` | Guided & unguided (unstranded) | `-M` |
| **8** | Hardcoded `1%` junction-fraction floor (`jd.nreads * 10 < ERROR_PERC * jd.leftsupport` or `rightsupport`) drops rare splice junctions into heavily expressed exons | `good_junc` | `rlink.cpp:13004` | `rlink.cpp:14395` | Guided & unguided | `-f` |

### Key Excerpts

**Defect 1a (`rlink.cpp:19501-19506`, root cause of Issue #384 even under Daniel's exact hyper-sensitive command):**
```cpp
uint anchor=longintronanchor; // rlink.h:33 -> 25 bp
if(pred[n2]->tlen<0 && pred[n2]->cov>readthr) anchor=junctionsupport; // tlen<0 only for -L long reads
if(pred[n2]->exons[0].len()<anchor || pred[n2]->exons.Last().len()<anchor) {
    pred[n2]->flag=false;
}
```
Why `dmworstell`'s command (`-m 30 -a 5 -t -j 0.01 -c 0.01 -s 1 -M 1 -f 0 -g 0 -u`) still failed in both guided and unguided mode:
- `-j 0.01` silently became `junctionthr = 0` via `s.asInt()`, accidentally bypassing Defect 1b (`nreads - nm < 0` is false for `nreads == nm`).
- Because the upstream exon is ~13-14 bp (`< 25 bp`) and `SERPING1`'s canonical isoform had higher `tlen * cov`, Defect 1a still killed the novel prediction unconditionally after transcript inference. (At `-j 1`, Defects 1b and 1c also kill the junction before graph construction whenever all spanning reads have `NM/len > 0.02`, a soft-clip close to the junction, or `NH > 2`.)

**Defect 2b (`rlink.cpp:10074-10110`, root cause of Issue #333):**
```cpp
if(t) {
    ...
    if(firstex) {
        ...
        nodestart=t->start;
    }
    if(t->end<=nodeend || i==path.Count()-2) {
        lastex=true;
        ...
        nodeend=t->end;
    }
}
```

### Additional Upstream Quirks Noted (Left Unpatched by Design)
1. **`mismatch_anchor` coordinate-space bug (`rlink.cpp:311-398`, `v2.2.1:210`):** Initializes `parsedlen = refstart` (passed as bundle genomic coordinate `currentstart` at line 995) and compares against `rdlen + rd->segs[i].len()` (0-based read-relative cumulative length), while the CIGAR insertion loop resets `parsedlen = 0` and subtracts unsigned `rd->segs[i].start` (~10^7). In practice it behaves as a no-op on normal coordinates (and upstream's own comment at line 995 notes it may be removed). Left untouched so we do not reject reads near genuine SNPs.
2. **Flat-coverage `nm >= nreads` rejection (`rlink.cpp:14954, 15051`):** If *every* read supporting a novel junction is marked `nm` and enters continuous flat coverage (`rightcov > 0.9 * leftcov` or `leftcov > 0.9 * rightcov`), the junction is marked `mm = -1`. Clean multimappers (`NH > 2`, `NM = 0`) are protected under `--respect-filters` (via Defect 1c); genuinely high-mismatch junctions remain filtered to prevent splice-alignment artifacts inside exons.
3. **Long introns (`> 100,000 bp`, `rlink.h:32`):** `count_good_junctions` (`rlink.cpp:17724`) still requires a 25-bp anchor for introns `> 100 kb` even under `--keep-short-exons` to avoid spurious mega-intron artifacts.
4. **Long-read (`-L` / `--mix`) and STAR BAM flags (`rlink.cpp:716, 747-753`):**
   - For **short reads**, StringTie keeps `BAM_FSECONDARY` (multimappers, weighted by `1/NH` unless `-u`) and `BAM_FSUPPLEMENTARY` (STAR `--chimOutType WithinBAM`), and does **not** filter on MAPQ.
   - For **long reads (`-L`)**, StringTie skips `BAM_FSECONDARY | BAM_FSUPPLEMENTARY` (`rlink.cpp:716`) and (since `v3.0.2`) discards unannotated `<= 2`-exon reads with aligned terminal polyA/T stretches (`rlink.cpp:747-753`). Note this for future ONT/Iso-Seq HERV assemblies.
5. **Minor upstream quirks:** `stringtie.cpp:622` has `cram-ref=cds=;` (missing semicolon before unused `cds=`), and line 628 lists `j:` twice. In stock StringTie, `-M` is not clamped to `<= 1`, so `-M 1.12` bypasses the `0.9` cap in #7 without patching, though `--respect-filters -M 1` is cleaner.
6. **Minor cosmetic note in patched `--help`:** Line 280 of `stringtie_fix.patch` writes `10%%` inside `USAGE`, which prints literally as `10%%` because `processOptions` calls `fprintf(stdout, "%s", USAGE)`. Does not affect any assembly logic or output files.

### Real-Data Corroboration (`SRR12937849`, Kidney Cortex, Stock `v2.2.1`)
Read-only inspection of `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/track5_star_t2t/proto_out/PRJNA638927__SRR12937849__Kidney_Cortex/` (64.9M read pairs; `stringtie.gtf.gz` assembled de novo with stock `v2.2.1` and default flags; STAR 2.7.11b ran without `--sjdbGTFfile`, so all `SJ.out.tab` rows have `annotated=0`):
- Total transcripts: **59,924** (56,993 multi-exon; 202,982 unique introns).
- Histogram of `min(first_exon_len, last_exon_len)` for multi-exon transcripts in **multi-transcript genes** (15-32 bp):
  `15:1, 16:2, 17:1, 18:3, 19:1, 20:1, 21:2, 22:3, 23:3, 24:2,` **`25:333`**, `26:74, 27:69, 28:42, 29:57, 30:49, 31:53, 32:54` — a **166-fold drop** below 25 bp caused by Defect 1a (the spike at 25 bp also reflects `trimnode`'s 25-bp boundary).
- Canonical STAR splice junctions with `uniq >= 10`: **142,207** total, **6,814 (4.79%)** absent from StringTie2 (41 with max overhang `< 25 bp`).
- Canonical STAR splice junctions with `uniq == 0` and `multimap >= 10`: **3,568** total, **1,563 (43.81%)** absent from StringTie2.
- Retroelement overlap (`novel_tx_retro_summary.json`): 22,096 / 31,384 (70.4%) novel de novo transcripts overlap retroelements, including **1,780 / 2,135** intronic (`i`, 83.4%) and **812 / 965** antisense (`x`, 84.1%) — the exact classes vulnerable to Defect 4b in guided `-G` mode.

---

## 4. Patch Design & Tradeoffs

We patched `gpertea/stringtie` `HEAD` (`7732116c9c`, `v3.0.4`) rather than `v2.2.1` so PanDarkDB also gains 4 years of upstream improvements (htslib 1.21, O(1) exon-hash deduplication in `processRead` PR #511, `OvlTracker`, `-N`/`--nasc` nascent-aware assembly, `--ptf` fixes, and the evidence-aware `--merge` rewrite).

**Design tradeoff (opt-in flags vs. changing defaults):**
- **Three assembly/filter changes are gated behind explicit opt-in flags** (all default `false`), keeping default StringTie output **100% bit-for-bit identical** to upstream `v3.0.4` (so existing pipelines and all 11 upstream regression tests remain untouched, and callers cannot accidentally inflate false-positive short terminal exons or low-abundance fragments on standard runs):
  1. `--keep-short-exons` — fixes Defects 1a & 1b (Issue #384).
  2. `--extend-guides` — fixes Defects 2a, 2b & 2c (Issue #333). Automatically disabled when `-e` or `--merge` is active, and for synthetic nascent guides (`isNascent`). Preserves annotated guide boundaries when reads start slightly inward (never shrinks guides). When trimming is enabled (no `-t`), `printResults` only absorbs an `equal_pred` novel extension tail if `other_cov >= guide_cov * (ERROR_PERC / DROP)` (`0.20`, matching `find_all_trims`'s `localdrop`), preventing 1x noisy tails from over-extending while still allowing full extension with `-t`. Note: skipping `guideedge` means multiple guide isoforms sharing the same first/last exon splice site without internal splice splits will share the outer read-supported UTR boundary.
  3. `--respect-filters` — fixes Defects 1c, 4a, 4b, 5, 6, 7 & 8. Note: `good_junc` #6 uses `min(0.01, isofrac)` so raising `-f 0.05` never unexpectedly tightens the 1% junction-ratio filter, while lowering `-f 0.001` or `-f 0` relaxes or disables it.
- **One CLI parsing fix is always enabled:** `junctionthr` (`-j`) is changed from `int` to `float` (`s.asDouble()`, rejecting `< 0`). This is an unambiguous bug fix and is 100% identical for every integer `-j` (`0, 1, 2, ...`), while properly enforcing fractional values like `-j 0.5` or `-j 0.01`.

### Exact Patch Diff (`stringtie_fix.patch`)

```diff
diff --git a/rlink.cpp b/rlink.cpp
index 6814453..9c713be 100644
--- a/rlink.cpp
+++ b/rlink.cpp
@@ -19,6 +19,9 @@ extern GFastMutex printCovMutex;
 extern bool trim;
 extern bool eonly;
 extern bool nomulti;
+extern bool keep_short_exons;
+extern bool extend_guides;
+extern bool respect_filters;
 extern bool viral;
 extern bool mixedMode;
 extern bool isnascent;
@@ -34,7 +37,7 @@ extern float mcov;
 extern int mintranscriptlen; // minimum number for a transcript to be printed
 extern uint junctionsupport; // anchor length for junction to be considered well supported <- consider shorter??
 extern uint sserror;
-extern int junctionthr; // number of reads needed to support a particular junction
+extern float junctionthr; // number of reads needed to support a particular junction
 extern float readthr;     // read coverage per bundle bp to accept it; otherwise considered noise
 extern float singlethr;     // read coverage per bundle bp to accept it; otherwise considered noise
 extern uint bundledist;  // reads at what distance should be considered part of separate bundles
@@ -996,7 +999,7 @@ void processRead(int currentstart, int currentend, BundleData& bdata,
 		}
 
 		for(int i=0;i<readlist[n]->juncs.Count();i++) { // if read is PacBio I might want to increase the mismatch fraction, although the nm only gets used for longintrons
-			if(mismatch || nh>2) readlist[n]->juncs[i]->nm+=rdcount;
+			if(mismatch || (!respect_filters && nh>2)) readlist[n]->juncs[i]->nm+=rdcount;
 			if(readlist[n]->segs[i].len()>longintronanchor && readlist[n]->segs[i+1].len()>longintronanchor)
 				readlist[n]->juncs[i]->mm+=rdcount;
 			//if(nh>2) readlist[n]->juncs[i]->mm+=rdcount;
@@ -10059,8 +10062,9 @@ double store_transcript(GList<CPrediction>& pred,GVec<int>& path,GVec<float>& no
 
 		CGraphnode *node=no2gnode[path[i]];
 
+	    bool keep_guide_utr=(extend_guides && !eonly && !mergeMode && t && !isNascent(t));
 	    // moved this one before the usedcov computation since that one wasn't used
-		if(t && (node->end<t->start || lastex)) { // I am skipping the nodes that do not overlap the guide so that I don't add them up to coverage
+		if(t && (lastex || (!keep_guide_utr && node->end<t->start))) { // I am skipping the nodes that do not overlap the guide so that I don't add them up to coverage
 			prevnode=node; continue;
 		}
 
@@ -10071,7 +10075,7 @@ double store_transcript(GList<CPrediction>& pred,GVec<int>& path,GVec<float>& no
 		uint nodestart=node->start;
 		uint nodeend=node->end;
 
-		if(t) { // I am adjusting the start/end of the exon but shouldn't I also adjust the coverage? -> I added two ifs below
+		if(t && !keep_guide_utr) { // I am adjusting the start/end of the exon but shouldn't I also adjust the coverage? -> I added two ifs below
                         double firstprop=0;
                         double lastprop=0;
 			if(firstex) {
@@ -10108,6 +10112,13 @@ double store_transcript(GList<CPrediction>& pred,GVec<int>& path,GVec<float>& no
 				nodeflux[i]*=(1-firstprop-lastprop);
 			}
 		}
+		else if(keep_guide_utr) { // --extend-guides: preserve guide bounds, allow outward read-supported UTRs
+			if(firstex && nodestart>t->start) nodestart=t->start;
+			if(i==path.Count()-2) {
+				lastex=true;
+				if(nodeend<t->end) nodeend=t->end;
+			}
+		}
 
 		nodecov[path[i]]*=(1-nodeflux[i]);
 		if(nodecov[path[i]]<0) nodecov[path[i]]=0; // don't allow this to be less than 0
@@ -12433,7 +12444,8 @@ void parse_trf(int maxi,int gno,int edgeno, GIntHash<int> &gpos,GPVec<CGraphnode
 	 //fprintf(stderr," maxi=%d nodecov=%f\n",maxi,nodecov[maxi]);
 
 	 //if(nodecov[maxi]>=readthr && (!specific || cont)) { // if I still have nodes that are above coverage threshold
-	 if(nodecov[maxi]>=1) { // if I still have nodes to use
+	 float min_node_cov=(respect_filters && readthr<1.0f) ? readthr : 1.0f;
+	 if(nodecov[maxi]>=min_node_cov) { // if I still have nodes to use
 
 		 /*
 		 { // DEBUG ONLY
@@ -14132,7 +14144,8 @@ int find_transcripts(int gno,int edgeno, GIntHash<int> &gpos,GPVec<CGraphnode>&
 		*/
 
 
-		if(nodecov[maxi]>=1) { // sensitive mode only; otherwise >=readthr
+		float min_node_cov=(respect_filters && readthr<1.0f) ? readthr : 1.0f;
+		if(nodecov[maxi]>=min_node_cov) { // sensitive mode only; otherwise >=readthr
 
 			GBitVec usednode(gno+edgeno);
 			parse_trf(maxi,gno,edgeno,gpos,no2gnode,transfrag,geneno,first,strand,pred,nodecov,istranscript,usednode,0,pathpat,bdata);
@@ -14392,7 +14405,11 @@ bool good_junc(CJunction& jd,int refstart, GVec<float>* bpcov) {
 
 	/*** 6. don't keep it if it's not above 1% of all junctions -> might be spliceosome error ***/
 	//if(jd.nreads<1/ERROR_PERC && (jd.nreads*10<ERROR_PERC*jd.leftsupport || jd.nreads*10<ERROR_PERC*jd.rightsupport)) {
-	if(jd.nreads*10<ERROR_PERC*jd.leftsupport || jd.nreads*10<ERROR_PERC*jd.rightsupport) {
+	double min_jfrac=(respect_filters && isofrac<ERROR_PERC*0.1) ? (double)isofrac : -1.0;
+	bool low_jfrac=(min_jfrac>=0.0)
+		? (jd.nreads<min_jfrac*jd.leftsupport || jd.nreads<min_jfrac*jd.rightsupport)
+		: (jd.nreads*10<ERROR_PERC*jd.leftsupport || jd.nreads*10<ERROR_PERC*jd.rightsupport);
+	if(low_jfrac) {
 		//fprintf(stderr,"nreads=%f leftsuport=%f rightsupport=%f\n",jd.nreads,jd.leftsupport,jd.rightsupport);
 		jd.strand=0;
 		return false;
@@ -14681,6 +14698,7 @@ int build_graphs(BundleData* bdata) {
 			if(covered) { // all introns are covered by long or short reads
 				//tdata->in_bundle=2;
 				setGuideStatus(guides[g], GBST_ALL_INTR_COV);
+				if(extend_guides && !eonly && !mergeMode && !isNascent(guides[g])) continue;
 				int s=-1; // unknown strand
 				if(guides[g]->strand=='+') s=1; // guide on positive strand
 				else if(guides[g]->strand=='-') s=0; // guide on negative strand
@@ -15845,7 +15863,8 @@ int build_graphs(BundleData* bdata) {
 		// now guides[g]->end>=bnode[1][bundle[1][b]->startnode]->start
 		if(g<guides.Count() && guides[g]->start<=bnode[1][bundle[1][b]->startnode]->end) guide_ovlp=true;
 
-		if(bundle[1][b]->cov && ((bundle[1][b]->multi/bundle[1][b]->cov)<=mcov*(1-ERROR_PERC) || guide_ovlp || rawreads)) { // && (guides.Count() || adaptive || bundle[1][b]->len >= mintranscriptlen)) { // there might be small transfrags that are worth showing, but here I am ignoring them
+		float unstr_mcov=respect_filters ? mcov : mcov*(1-ERROR_PERC);
+		if(bundle[1][b]->cov && ((bundle[1][b]->multi/bundle[1][b]->cov)<=unstr_mcov || guide_ovlp || rawreads)) { // && (guides.Count() || adaptive || bundle[1][b]->len >= mintranscriptlen)) { // there might be small transfrags that are worth showing, but here I am ignoring them
     		// bundle might contain multiple fragments of a transcript but since we don't know the complete structure -> print only the pieces that are well represented
     		CBundlenode *currbnode=bnode[1][bundle[1][b]->startnode];
     		int t=1;
@@ -17721,7 +17740,7 @@ void count_good_junctions(BundleData* bdata) {
 			//if(!rd.juncs[i-1]->strand) { rd.juncs[i-1]->strand = rd.strand; }
 			uint anchor=junctionsupport;
 			//if(rd.juncs[i-1]->len()>longintron || rd.juncs[i-1]->nreads-rd.juncs[i-1]->mm<junctionthr || rd.juncs[i-1]->nreads-rd.juncs[i-1]->nm<junctionthr) {
-			if(rd.juncs[i-1]->len()>longintron || (!longreads && rd.juncs[i-1]->nreads-rd.juncs[i-1]->nm<junctionthr && !rd.juncs[i-1]->mm)) {
+			if(rd.juncs[i-1]->len()>longintron || (!longreads && !keep_short_exons && rd.juncs[i-1]->nreads-rd.juncs[i-1]->nm<junctionthr && !rd.juncs[i-1]->mm)) {
 				//if(rd.juncs[i-1]->len()>verylongintron) { if(anchor<verylongintronanchor) anchor=verylongintronanchor; } // I want to use a longer anchor for long introns to believe them
 				//else
 					if(anchor<longintronanchor) anchor=longintronanchor;
@@ -19492,14 +19511,16 @@ int print_predcluster(GList<CPrediction>& pred,int geneno,GStr& refname,
 				if(overlaps.get(n1,n2)) { // n1 could get eliminated by some other genes for instance if it has fewer exons and it's included in a bigger one
 					//fprintf(stderr,"overlap\n");
 					if(!pred[n2]->t_eq) { // this is not a known gene -> only then I can eliminate it
-						if(pred[n1]->t_eq && pred[n2]->cov<ERROR_PERC*pred[n1]->cov) { // more strict about novel predictions if annotation is available
+						bool guide_same_strand=(!respect_filters || pred[n1]->strand==pred[n2]->strand || pred[n1]->strand=='.' || pred[n2]->strand=='.');
+						float guide_iso_thr=respect_filters ? isofrac : (float)ERROR_PERC;
+						if(pred[n1]->t_eq && guide_same_strand && pred[n2]->cov<guide_iso_thr*pred[n1]->cov) { // more strict about novel predictions if annotation is available
 							//fprintf(stderr,"Pred %d eliminated due to low percent coverage from prediction %d",n2,n1);
 							pred[n2]->flag=false;
 							//if(pred[n2]->linkpred) pred[n2]->linkpred->flag=false;
 							continue;
 						}
 						uint anchor=longintronanchor;
-						if(pred[n2]->tlen<0 && pred[n2]->cov>readthr) anchor=junctionsupport;
+						if((pred[n2]->tlen<0 && pred[n2]->cov>readthr) || (keep_short_exons && pred[n2]->cov>=readthr)) anchor=junctionsupport;
 						if(pred[n2]->exons[0].len()<anchor || pred[n2]->exons.Last().len()<anchor) {
 							//fprintf(stderr,"falseflag: pred[%d] n2=%d has low first/last exon\n",n2,n2);
 							pred[n2]->flag=false;
@@ -19829,9 +19850,13 @@ int print_predcluster(GList<CPrediction>& pred,int geneno,GStr& refname,
 								  if(shortmax) allowedfrac=DROP; // very strict criteria if short reads are maximal
 								}
 							}
-							if(!pred[n]->t_eq && (pred[n]->cov<allowedfrac*usedcov || (pred[n]->cov<lowcov && pred[n]->cov<lowisofrac*usedcov) ||
-									(pred[n]->exons.Count()==1 && pred[n]->cov<usedcov) || pred[n]->cov<1 ||
-									(pred[n]->exons.Count()==2 && (pred[n]->cov<lowcov || (pred[n]->geneno>=0 && pred[n]->cov<ERROR_PERC*usedcov))))) {
+							float min_cov=(respect_filters && readthr<1.0f) ? readthr : 1.0f;
+							float eff_lowcov=respect_filters ? readthr : lowcov;
+							float eff_lowisofrac=respect_filters ? isofrac : lowisofrac;
+							float eff_twoex_frac=respect_filters ? isofrac : (float)ERROR_PERC;
+							if(!pred[n]->t_eq && (pred[n]->cov<allowedfrac*usedcov || (pred[n]->cov<eff_lowcov && pred[n]->cov<eff_lowisofrac*usedcov) ||
+									(pred[n]->exons.Count()==1 && pred[n]->cov<usedcov) || pred[n]->cov<min_cov ||
+									(pred[n]->exons.Count()==2 && (pred[n]->cov<eff_lowcov || (pred[n]->geneno>=0 && pred[n]->cov<eff_twoex_frac*usedcov))))) {
 								adjust=true;
 								//fprintf(stderr,"flaseflag: pred[%d] has low cov=%f percentage from usedcoverage=%f < %f\n",n,pred[n]->cov,usedcov,allowedfrac*usedcov);
 								pred[n]->flag=false;
@@ -19867,7 +19892,8 @@ int print_predcluster(GList<CPrediction>& pred,int geneno,GStr& refname,
 					pred[n]->cov/=pred[n]->tlen;
 
 					if(!pred[n]->t_eq) {
-						if(pred[n]->cov<1 || (pred[n]->exons.Count()==1 && pred[n]->cov<singlethr)) {
+						float min_cov=(respect_filters && readthr<1.0f) ? readthr : 1.0f;
+						if(pred[n]->cov<min_cov || (pred[n]->exons.Count()==1 && pred[n]->cov<singlethr)) {
 							//if(pred[n]->cov<readthr || (pred[n]->exons.Count()==1 && pred[n]->cov<singlethr) ) {
 							pred[n]->flag=false;
 							//fprintf(stderr,"falseflag: pred[%d]->cov=%f eliminated due to low coverage\n",n,pred[n]->cov);
@@ -21869,6 +21895,20 @@ void add_nascent_to_refpred(int n,GList<CPrediction>& pred,int npred,GVec<int>&
 	}
 }
 
+static inline bool guide_suppresses_novel(CPrediction* novel, CPrediction* guide) {
+	if(novel->t_eq) return false;
+	if(!respect_filters) return novel->cov < guide->cov*ERROR_PERC;
+	if(novel->cov >= guide->cov*isofrac) return false;
+	if(novel->strand!='.' && guide->strand!='.' && novel->strand!=guide->strand) return false;
+	int ei=0, ej=0;
+	while(ei<novel->exons.Count() && ej<guide->exons.Count()) {
+		if(novel->exons[ei].end < guide->exons[ej].start) ei++;
+		else if(guide->exons[ej].end < novel->exons[ei].start) ej++;
+		else return true;
+	}
+	return false;
+}
+
 int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 
 	uint runoffdist=200;
@@ -22230,7 +22270,7 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 					if(pred[i]->exons.Count()==1 && pred[i]->end<pred[n]->start && (pred[i]->strand==pred[n]->strand || pred[i]->strand=='.')) {
 						if(!pred[i]->t_eq || !strcmp(pred[i]->t_eq->getID(),pred[n]->t_eq->getID())) reflink[i].Add(n);
 					}
-					if(!pred[i]->t_eq && pred[i]->end>pred[n]->start && pred[i]->cov<pred[n]->cov*ERROR_PERC) {
+					if(pred[i]->end>pred[n]->start && guide_suppresses_novel(pred[i],pred[n])) {
 						//fprintf(stderr,"1 set pred[%d] to false\n",i);
 						pred[i]->flag=false;
 						//if(pred[i]->linkpred) pred[i]->linkpred->flag=false;
@@ -22238,7 +22278,7 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 					i--;
 				}
 				while(i>=0 && pred[i]->end>pred[n]->start){
-					if(!pred[i]->t_eq && pred[i]->cov<pred[n]->cov*ERROR_PERC) {
+					if(guide_suppresses_novel(pred[i],pred[n])) {
 						pred[i]->flag=false;
 						//if(pred[i]->linkpred) pred[i]->linkpred->flag=false;
 					}
@@ -22253,7 +22293,7 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 						}
 						else if(pred[i]->end<=pred[n]->t_eq->end && !pred[i]->t_eq) reflink[i].Add(n);
 					}
-					if(!pred[i]->t_eq && pred[i]->start<pred[n]->end && pred[i]->cov<pred[n]->cov*ERROR_PERC) {
+					if(pred[i]->start<pred[n]->end && guide_suppresses_novel(pred[i],pred[n])) {
 						//fprintf(stderr,"2 set pred[%d] to false\n",i);
 						pred[i]->flag=false;
 						//if(pred[i]->linkpred) pred[i]->linkpred->flag=false;
@@ -22262,7 +22302,7 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 					i++;
 				}
 				while(i<npred && pred[i]->start<pred[n]->end) {
-					if(!pred[i]->t_eq && pred[i]->cov<pred[n]->cov*ERROR_PERC) {
+					if(guide_suppresses_novel(pred[i],pred[n])) {
 						pred[i]->flag=false;
 						//if(pred[i]->linkpred) pred[i]->linkpred->flag=false;
 					}
@@ -22496,6 +22536,12 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 							fprintf(stderr,", tlen=%d)\n",pred[m]->tlen);*/
 							uint flen=pred[m]->exons[0].len();
 							uint llen=pred[m]->exons.Last().len();
+							uint min_start=pred[m]->exons[0].start < pred[n]->exons[0].start ? pred[m]->exons[0].start : pred[n]->exons[0].start;
+							uint max_end=pred[m]->exons.Last().end > pred[n]->exons.Last().end ? pred[m]->exons.Last().end : pred[n]->exons.Last().end;
+							bool has_guide=(pred[m]->t_eq!=NULL || pred[n]->t_eq!=NULL);
+							float orig_m_cov=pred[m]->cov;
+							float orig_n_cov=pred[n]->cov;
+							bool m_was_guide=(pred[m]->t_eq!=NULL);
 							if(!pred[m]->t_eq && (pred[n]->t_eq || pred[n]->cov>pred[m]->cov)) { // prefer prediction with higher coverage here
 								if(isnascent) reconcile_nascents(pred,m,n);
 								//fprintf(stderr,"After reconcile: pred[%d]->tlen=%d pred[%d]->tlen=%d pred[%d]->cov=%f pred[%d]->cov=%f\n",n,pred[n]->tlen,m,pred[m]->tlen,n,pred[n]->cov,m,pred[m]->cov);
@@ -22508,6 +22554,23 @@ int printResults(BundleData* bundleData, int geneno, GStr& refname) {
 								if(pred[n]->mergename=="n" || pred[n]->mergename=="N") pred[m]->mergename=pred[n]->mergename;
 								if(pred[n]->t_eq) pred[m]->flag=true;
 							}
+							if(extend_guides && !eonly && !mergeMode && has_guide && (!pred[m]->t_eq || !isNascent(pred[m]->t_eq))) {
+								float g_cov=m_was_guide ? orig_m_cov : orig_n_cov;
+								float o_cov=m_was_guide ? orig_n_cov : orig_m_cov;
+								bool allow_ext=(!trim || o_cov>=g_cov*(ERROR_PERC/DROP));
+								if(allow_ext) {
+								uint dlen=(pred[m]->exons[0].start-min_start)+(max_end-pred[m]->exons.Last().end);
+								if(dlen) {
+									pred[m]->start=min_start;
+									pred[m]->exons[0].start=min_start;
+									pred[m]->end=max_end;
+									pred[m]->exons.Last().end=max_end;
+									pred[m]->tlen=(pred[m]->tlen<0) ? (pred[m]->tlen-(int)dlen) : (pred[m]->tlen+(int)dlen);
+									flen=pred[m]->exons[0].len();
+									llen=pred[m]->exons.Last().len();
+								}
+								}
+							}
 							/*pred[m]->cov+=pred[n]->cov;
 							for(int k=0;k<pred[m]->exons.Count();k++) {
 								pred[m]->exoncov[k]+=pred[n]->exoncov[k];
diff --git a/stringtie.cpp b/stringtie.cpp
index f88f171..2af1d80 100644
--- a/stringtie.cpp
+++ b/stringtie.cpp
@@ -80,6 +80,13 @@ Options:\n\
     do not follow consensus (default:false)\n\
  -x do not assemble any transcripts on the given reference sequence(s)\n\
  -u no multi-mapping correction (default: correction enabled)\n\
+ --keep-short-exons : honor -a for novel terminal exons and mismatched\n\
+    short-exon junctions instead of enforcing hardcoded 25 bp floor\n\
+ --extend-guides : allow -G guided transcripts (without -e) to extend\n\
+    5'/3' terminal exons into continuous read-supported UTRs\n\
+ --respect-filters : honor -c, -f, and -M without hardcoded overrides\n\
+    (cov>=1, 10%% guided/2-exon floor, unstranded -M*0.9, NH>2 as NM,\n\
+    and cross-strand/intronic suppression by overlapping guides)\n\
  -h print this usage message and exit\n\
  --ref/--cram-ref reference genome FASTA file for CRAM input\n\
 \n\
@@ -152,6 +159,9 @@ bool eonly=false; // parameter -e ; for mergeMode includes estimated coverage su
 bool longreads=false;
 bool rawreads=false;
 bool nomulti=false;
+bool keep_short_exons=false; // --keep-short-exons (GitHub #384)
+bool extend_guides=false;    // --extend-guides (GitHub #333)
+bool respect_filters=false;  // --respect-filters (honor -c/-f/-M/-u without hardcoded floors)
 bool enableNames=false;
 bool includecov=false;
 bool fr_strand=false;
@@ -165,7 +175,7 @@ int mintranscriptlen=200; // minimum length for a transcript to be printed
 //int sensitivitylevel=1;
 uint junctionsupport=10; // anchor length for junction to be considered well supported <- consider shorter??
 uint sserror=25; // window arround splice sites that we use to generate consensus in case of long read data
-int junctionthr=1; // number of reads needed to support a particular junction
+float junctionthr=1; // number of reads needed to support a particular junction (allows fractional -j)
 float readthr=1;     // read coverage per bundle bp to accept it; // paper uses 3
 float singlethr=4.75;
 uint bundledist=50;  // reads at what distance should be considered part of separate bundles
@@ -625,6 +635,7 @@ int main(int argc, char* argv[]) {
    "max-extension-5p=;max-extension-3p=;guide-policy=;guide-replace-frac=;dedup-guides;"
    "allow-fusions;allow-cds-bridges;report=;guide-slop-bp-5p=;guide-slop-bp-3p=;"
    "guide-fragments=;max-intron-overhang=;"
+   "keep-short-exons;extend-guides;respect-filters;"
    "exclude=zihvteuLRNx:n:j:s:D:G:C:S:l:m:o:a:j:c:f:p:g:P:M:Bb:A:E:F:T:");
  args.printError(USAGE, true);
 
@@ -1572,7 +1583,10 @@ void processOptions(GArgs& args) {
 	 }
 
 	 s=args.getOpt('j');
-	 if (!s.is_empty()) junctionthr=s.asInt();
+	 if (!s.is_empty()) {
+		 junctionthr=(float)s.asDouble();
+		 if (junctionthr<0) GError("Error: invalid -j value, must be >=0\n");
+	 }
 
 	 s=args.getOpt('E');
 	 if (!s.is_empty()) sserror=s.asInt();
@@ -1677,6 +1691,9 @@ void processOptions(GArgs& args) {
 	 retained_intron=(args.getOpt('i')!=NULL);
 
 	 nomulti=(args.getOpt('u')!=NULL);
+	 keep_short_exons=(args.getOpt("keep-short-exons")!=NULL);
+	 extend_guides=(args.getOpt("extend-guides")!=NULL);
+	 respect_filters=(args.getOpt("respect-filters")!=NULL);
 
 	 //isunitig=(args.getOpt('U')!=NULL);
 
```

---

## 5. Verification & Before/After Reproduction Results

### 5.1 Build & Upstream Regression Suite
- Built on Pax compute nodes via 4-CPU Slurm jobs in `/tmp` (no login-node compile, zero writes to `/cluster/scratch` or `StringTie_Env`):
  - `stringtie_upstream`: Slurm job `8415640` (`COMPLETED`, exit `0:0`, `pax002`).
  - `stringtie` (patched) + test suite: Slurm job `8416871` (`COMPLETED`, exit `0:0`, `pax005`, 33 s).
- **`run_tests.sh` (official upstream suite, `stringtie-testdata` `v3.0.2`):** **11 / 11 `OK`** (short reads, short+super-reads, short guided, long reads, long guided, mixed, mixed guided, short `-N`, short `--nasc`, short `--ptf`, long `--ptf`).
- **`test_merge_policy.sh`:** **`merge policy test: OK`**.
- **Negative `-j` validation:** `./stringtie -j -1 /dev/null` -> `Error: invalid -j value, must be >=0`.

### 5.2 Synthetic Reproduction Suite (`tests/repro_bug.bam`, `tests/ref.gtf`)
Generated by `tests/make_repro.py` (8,050 alignments, 17 loci on `chr1a..chr7`, 60 GTF lines) and executed via `tests/run_verify.py` (full log at `tests/verify_report.txt`).

**Default-flag parity (patched without new flags vs. `stringtie_upstream`, ignoring `#` header):**
- `-G ref.gtf`: **IDENTICAL**
- Unguided: **IDENTICAL**
- `-G ref.gtf -e` (even with `--extend-guides` passed): **IDENTICAL**

**Per-locus before vs. after** (`dan` = `-m 30 -a 5 -t -j 0.01 -c 0.01 -s 1 -M 1 -f 0 -g 0 -u`; `sens` = `-m 50 -a 5 -j 2 -c 0.5 -s 4 -M 1 -f 0.001 -g 50`; `sens_j1` = same with `-j 1`; `pat` adds `--keep-short-exons --respect-filters` plus `--extend-guides` in `-G` runs):

| Locus | Scenario / Defect | `v2.2.1` (`dan_G`) | `v3.0.4` (`dan_G` / `sens_G` / `sens_U`) | Patched (`pat_dan_G` / `pat_sens_G` / `pat_sens_U`) | Result |
|---|---|---|---|---|---|
| `chr1a` | #384: 20-bp 5' exon -> internal ex1 (15 clean reads) | DROPPED | DROPPED in all | `+6000-22692` (`6000-6019`, cov=10.94) | **FIXED** |
| `chr1b` | #384: 20-bp 5' exon -> ex2 skipping ex1 (15 reads) | DROPPED | DROPPED in all | `+6000-22692` (`6000-6019`, cov=18.09) | **FIXED** |
| `chr1c` | #384: 24-bp 5' exon (1 bp below 25-bp cliff) | DROPPED | DROPPED in all | `+5996-22692` (`5996-6019`, cov=11.03) | **FIXED** |
| `chr1d` | #384: 25-bp 5' exon (control on cliff) | ASSEMBLED (`5995-22692`) | ASSEMBLED | ASSEMBLED (`5995-22692`, cov=11.05) | **PASS** |
| `chr2a` | #384b: 20-bp 5' exon, `NM=3 + 5S` clip (15 reads) | DROPPED | DROPPED in all | `+6000-22692` (cov=18.09, incl. `-j 2`) | **FIXED** |
| `chr2b` | #384b: 20-bp 5' exon, `NH=3`, `NM=0` (15 reads) | DROPPED | DROPPED in all | `+6000-22692` (cov=18.09 w/ `-u`, 8.49 w/o `-u`) | **FIXED** |
| `chr3` | #384c: 120-bp 5' exon at ~3.5% of guide (`-G`) | DROPPED | DROPPED in `G` (OK in `U`) | `+10000-22400` (cov=3.11) in `G` and `U` | **FIXED** |
| `chr4a` | #384d: 0.76x 3-exon tx across 40-bp gaps (`sens_j1_U`) | split at `-g 0` | `(NONE)` at `-c 0.5 -j 1` | `+25000-27049` (n=3, cov=0.76) | **FIXED** |
| `chr4b` | #384d: 2-exon isoform (~4.4%) overlapping host | DROPPED | DROPPED in `G` and `U` | `+18000-22300` (cov=2.42) in `G` and `U` | **FIXED** |
| `chr5a` | #333: `+` CDS-only guide (`10300-14200`), 300/400-bp UTRs | `10300-14200` (clamped) | `10300-14200` (clamped in `G`) | `10000-14600` (cov=28.09, `ref=T_5A_CDS`) | **FIXED** |
| `chr5b` | #333: `-` CDS-only guide (`10400-14200`), 400/300-bp UTRs | `10400-14200` (clamped) | `10400-14200` (clamped in `G`) | `10000-14500` (cov=28.09, `ref=T_5B_CDS`) | **FIXED** |
| `chr5c` | #333 + trim: 30x UTRs + 1x noisy tail `14501-14700` | `10300-14200` + orphan | `10300-14200` (`G`) / `10000-14500` (`U`) | `10000-14500` (no `-t`) / `10000-14700` (w/ `-t`) | **FIXED** |
| `chr5d` | #333 non-shrink: guide `10300-14200`, reads `10310-14190` | `10300-14200` | `10300-14200` | `10300-14200` (cov=24.88) | **PASS** |
| `chr6a` | HERV: antisense 2-exon tx inside host intron (~5%) | DROPPED | DROPPED in `G` (OK in `U`) | `-14000-15250` (cov=4.20) in `G` and `U` | **FIXED** |
| `chr6b` | HERV: 100% multimap (`NH=5`) unstranded SET (`-M 1`) | `(NONE)` | `(NONE)` in all | `.10000-10499` (cov=82.0 w/ `-u`, 16.4 w/o `-u`) | **FIXED** |
| `chr6c` | HERV: 0.5% minor 5' junction (3 vs ~400 reads) | fragmented SET | fragmented SET in all | `+10000-22300` (n=3, cov=3.18) in all | **FIXED** |
| `chr7` | Neg ctrl: canonical + 1-read 3-bp + 1-read 15-bp spur | keeps 15-bp (`-j 0`) | canonical only (`sens_G/U`) | canonical only (`sens_G/U`, `-j 2`); 3-bp always rejected | **PASS** |

*(Note on `chr7`: when `-j 0.01` is passed in `pat_dan_G`, the 1-read 15-bp spur satisfies `1 >= 0.01` and `15 >= 5`, so it is assembled at its true low coverage `cov=0.59` leaving `T_7_CAN` at `cov=26.13`, whereas in `v2.2.1`/`v3.0.4` `dan_G` it was inflated to `cov=13.12` vs `13.34`. The 3-bp spur is rejected in every run, and at `-j 2` both spurs are rejected.)*

### 5.3 Real Human-chr19 Smoke Test (`stringtie-testdata` `v3.0.2`)
Using `mix_short.bam` (656 KB), `short_reads.bam` (171 KB), and `long_reads.bam` (108 KB) against `mix_guides.gff` / `human-chr19_P.gff`:
- **Default parity (`G`, `U`, `-e`) between `stringtie_upstream` and `stringtie` (patched):** **IDENTICAL** on all 3 BAMs.
- **`mix_short.bam` + `mix_guides.gff`** (patched with `--keep-short-exons --extend-guides --respect-filters -a 5 -j 2 -f 0.01 -c 0.5`):
  - `guides(n=7): same=0, ext5=1, ext3=0, extBoth=6, shrunk=0` (e.g. `rna81947(+) +58L/+71R`, `rna81954(+) +58L/+14R`, `rna81955(+) +58L/+0R`).
  - Transcript count: `a221_G=8`, `aup_G=9`, `apext_G=8` (1 fewer than `aup_G` due to `-j 2` vs default `-j 1`); `aup_U=5`, `apext_U=4`.
- **`long_reads.bam` + `human-chr19_P.gff`** (same flags):
  - `guides(n=8): same=3, ext_5p_only=2, ext_3p_only=1, ext_both=2, shrunk=0` (e.g. `uc060qpk.2(-) 617224-617997 -> 617224-618487 [+490R]`, `uc060qpn.1(-) 617646-619226 -> 617570-619296 [+76L/+70R]`).

---

## 6. Recommended CLI Flags for PanDarkDB

Set `ST=/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/stringtie_patched/stringtie`.  
Assuming STAR 2.7.11b BAMs from `run_star_stringtie_t2t_proto.sbatch` (`--outSAMattributes NH HI AS nM XS --outSAMstrandField intronMotif --outFilterMultimapNmax 100 --outSAMmultNmax 100`):

1. **Reference-guided assembly (`-G`, primary PanDarkDB track — captures known transcripts + UTR extensions + novel short/minor/2-exon/antisense/intronic HERV-exonized isoforms):**
   ```bash
   "$ST" star.Aligned.sortedByCoord.out.bam \
     -G /cluster/tufts/biocontainers/datasets/references/gencodes/human/gencode.v49.primary_assembly.annotation.gtf \
     -p 16 -l "${SAMPLE}" -o stringtie_guided.gtf \
     --keep-short-exons --extend-guides --respect-filters \
     -a 6 -j 2 -c 0.5 -s 4.75 -f 0.01 -M 1
   ```
   *(Add `--rf` or `--fr` whenever the library is known-stranded, e.g. dUTP/TruSeq Stranded; omit for unstranded libraries. Keep default trimming enabled — do NOT pass `-t` — so 1x run-off tails do not over-extend UTRs. Add `-N` for RiboZero/total-RNA/non-polyA libraries.)*

2. **De novo assembly (no `-G`, unbiased novel & non-reference HERV/TE discovery):**
   ```bash
   "$ST" star.Aligned.sortedByCoord.out.bam \
     -p 16 -l "${SAMPLE}" -o stringtie_denovo.gtf \
     --keep-short-exons --respect-filters \
     -a 6 -j 2 -c 0.5 -s 4.75 -f 0.01 -M 1
   ```
   *(For young/high-copy HERV families such as HML-2 where `NH` can be 10-50, `1/NH` weighting lowers junction counts; run a targeted rescue pass with `-j 0.25`, or pass `-u` ONLY in a dedicated repeat-rescue pass since `-u` disables `1/NH` scaling globally and inflates multi-copy coverage.)*

3. **Targeted low-abundance / ultra-sensitive isoform rescue (e.g. `< 1%` minor splice or `< 25 bp` terminal exons like `SERPING1` #384):**
   ```bash
   "$ST" star.Aligned.sortedByCoord.out.bam \
     -G ref.gtf -p 16 -l "${SAMPLE}" -o stringtie_sens.gtf \
     --keep-short-exons --extend-guides --respect-filters \
     -a 5 -j 2 -c 0.25 -s 4 -f 0.002 -M 1
   ```
   *(Avoid `-j 0.01 -f 0 -g 0` in production: `-g 0` splits exons at any 1-bp zero-coverage dip, and `-j 0.01` admits single-read splice noise.)*

4. **Multi-sample merge (`stringtie --merge`, using `v3.0.4` evidence-aware merge):**
   ```bash
   "$ST" --merge -G gencode.v49.primary_assembly.annotation.gtf \
     -o merged.gtf -l PANDARK -m 50 -c 0 -f 0.005 \
     --min-support 2 --guide-policy best --report merge_report.tsv \
     gtf_list.txt
   ```
   *(See `src/MERGE_MODE.md` for details on `v3.0.4`'s `--guide-policy`, `--guide-replace-frac`, and `--min-support` options.)*
