# Telescope 1.0.3 Audit, STAR/Salmon Comparison, and Patched/Fast Implementation

**Date:** 2026-12-18  
**Audited installation (untouched, read-only):** `/cluster/tufts/coffinlab/dworst01/condaenv/telescope_env/lib/python3.6/site-packages/telescope/` (Python 3.6.10, `numpy` 1.16.3, `scipy` 1.2.1, `pysam` 0.15.2, `intervaltree` 3.0.2, `telescope-ngs==1.0.3`).  
**Patched installation on Pax:** `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/telescope_patched/`  
**Upstream repository:** `mlbendall/telescope` (latest tagged release is still **`v1.0.3`**, 2019-05-08, commit `0b9e4e7c60`; `main` is 48 commits ahead at `4cf18595ee`, last code commit 2023-02-22, `pushed_at` 2024-02-08, 35 open issues).

---

## Executive Summary

1. **Does Telescope 1.0.3 do what Bendall et al. (2019) claim?** Partially. It implements the PathoScope-derived $(\pi, \theta)$ Bayesian EM for fragment reassignment, **not** an ad-hoc sliding-window "fill-in," **but** the code deviates materially from a calibrated generative likelihood model. Specifically, the M-step weights every fragment by $w_i = \operatorname{expm1}(100 \cdot R_{i,\max} / R_{\max})$ where $R_{i,j} = (\text{AS}_{i,j} - \text{minAS} + 1) + \text{alnlen}_{i,j}$ (`model.py:289, 303, 570-571, 608-617, 648-658`). Because `alnlen` is the *union* of mate coordinates (`calignment.pyx:79-87`) and `scale()` divides by the *global* BAM maximum (`sparse_plus.py:90-91`), mate overlap, `fastp` trimming, and single mismatches exponentially distort each fragment's vote in the M-step. In our controlled benchmark (Regime 7), **5** non-overlapping 300 bp-insert unique reads completely overruled **50** overlapping 135 bp-insert unique reads and stole all 1,000 shared reads (**50 vs 1,005** instead of **959 vs 96**).
2. **Upstream `main` did not fix the math or speed.** Diffing `v1.0.3...main` shows `TelescopeLikelihood` changed only `np.int` $\to$ `np.uint8` and added `csr_matrix(...)` wrapping around `reassign()`. `main` added unreleased `--stranded_mode` (PR #24, which contains a bug for unpaired R2 mates in mixed pairs) and `exon` filtering (PR #21), and split the output report via `pandas` (breaking `final_count`, issue #53).
3. **CIGAR `N` is NOT broken; `STAR` `AS` double-counting and Bowtie2 short-exon loss ARE the real issues.** `calignment.pyx:81-84` calls `pysam.AlignedSegment.get_blocks()`, which splits on `N` and `D` (verified: `50M1000N50M` $\to$ `[(100, 150), (1150, 1200)]`; intronic HERV false counts were **0.0** across all runs). However, STAR stores the **joint pair `AS`** identically on both R1 and R2 (verified: **3,583/3,583** equal when grouped by `(qname, HI)`), so `r1.AS + r2.AS` double-counts STAR `AS`. Conversely, **Bowtie2 2.5.1** (`--very-sensitive-local --score-min L,0,1.6`) requires $\ge 120$ matching bases for a 150 bp read (`AS >= 240`), losing **100% (0 / 2,000)** of 2×150 bp reads from a simulated gene with 110 bp exons (below the ~122 bp median human internal coding exon), whereas **STAR 2.7.11b** recovered **2,000 / 2,000**.
4. **Patched & fast implementation (`telescope_fast`, C++17 + htslib 1.9 + OpenMP, plus patched Python package `telescope_py_patched`):**
   - **Exact `--compat` parity** with stock 1.0.3 on the bundled dataset (59/59 loci, `max_diff = 0.0` on `final_count`, `unique_count`, `init_aligned`, `final_prop`) and on the 7-regime synthetic benchmark (`MAE = 287.2` on both).
   - **Accuracy (7-regime ground truth):** drops MAE from **287.2** (stock 1.0.3, `r = 0.896`, `rho = 0.717`, `FP0 = 1,000`) to **8.2** (Bowtie2 + `telescope_fast`, `r = 0.9996`, `rho = 0.9970`, `FP0 = 0.0`) and **9.7** (STAR `R=5` + `telescope_fast` $\beta=3.0$, `r = 0.9995`, `rho = 0.9951`, `FP0 = 0.0`), matching **Salmon 1.10.1** on STAR `TranscriptomeSAM` (**10.3**, `r = 0.9996`, `FP0 = 0.0`) and outperforming mapping-based Salmon without decoys (**58.3**, `FP0 = 135.4`).
   - **Speed & RAM (real 602,056-feature / 1,162,766-exon PanDarkDB GTF, 200k pairs = 520k pair-alignments):**
     - Stock 1.0.3: **130.6 s**, **2,709 MB** peak RSS (+ 10.6 MB `checkpoint.npz`).
     - `telescope_py_patched`: **106.9 s**, **2,042 MB** peak RSS (still Python-bound).
     - `telescope_fast` (1 thread): **1.78 s** (**73.4× faster**), **189 MB** RSS (**14.3× less RAM**).
     - `telescope_fast` (4 threads): **1.33 s** (**98.2× faster**), **189 MB** RSS (**14.3× less RAM**); **1M pairs** finishes in **2.38 s** at flat **188 MB** RSS (1.42 s BAM load = **~704k pairs/sec**; GTF load **0.78 s** vs 72 s stock).
   - **Drop-in `compute_telescope_tpm.py` compatibility:** verified (`TPM_COMPAT_OK`, `sum_tpm = 1,000,000.00`).

---

## 1. Upstream GitHub Status & Line-by-Line Exact Mathematics

### 1.1 Upstream Status (`mlbendall/telescope`)
- Latest release: **`v1.0.3`** (2019-05-08). No subsequent PyPI/Bioconda release exists (issue #58 asks for one; PR #21 bumped version to `1.0.3.1` on `main` without a release tag).
- `main` (`4cf18595ee`, 2023-02-22) is 48 commits ahead of `v1.0.3`:
  - `2434bfc315` / `09f7894fb5` (PR #21, 2021-05): filters GTF `feature == 'exon'` and warns/skips missing `--attribute`.
  - PR #24 (2021-09): adds `--stranded_mode {None,RF,R,FR,F}` (issues #35, #52, #54 stem from this being unreleased).
  - PR #25 (2021-09) & later commits (2023-02): added and partially removed single-cell (`scTelescope`) scaffolding; switched `output_report` to `pandas` splitting counts and stats (issue #53).
  - Open issues remain on speed (#49), splicing (#14), `multiprocessing` + `--updated_sam` (#37), `'cached'` `int()` crash (#9), and missing `final_count` (#53).
  - **`TelescopeLikelihood` is mathematically unchanged between `v1.0.3` and `main`.**

### 1.2 Exact Equations Extracted from Telescope 1.0.3 Source
All citations refer to `lib/python3.6/site-packages/telescope/`.

1. **Raw score matrix `R` (`model.py:37-46, 249-251, 289, 295, 303`; `calignment.pyx:79-94`):**
   - For each aligned fragment $i$ (pair `(r1, r2)` or singleton `r1`):
     - `alnscore`: `r1.get_tag('AS') + r2.get_tag('AS')` if paired, else `r1.get_tag('AS')` (`calignment.pyx:90-94`).
     - `refblocks`: `merge_blocks(r1.get_blocks() + r2.get_blocks(), dist=1)` (`calignment.pyx:79-84`).
     - `alnlen`: $\sum_{(s,e) \in \text{refblocks}} (e - s)$ (`calignment.pyx:86-87`).
   - Over *all* mapped fragments in the BAM (including unannotated ones, `model.py:249-251`), record `minAS` and `maxAS`.
   - For fragments with at least one alignment overlapping an annotated feature (`model.py:255-262`), per feature $j \in \{0, 1, \dots, K-1\}$ (column $0$ is `__no_feature`), keep the single alignment maximizing `alnscore + alnlen` and store in a `uint16` `dok_matrix`:
     $$R_{i,j} = (\text{AS}_{i,j} - \text{minAS} + 1) + \text{alnlen}_{i,j}$$
2. **Alignment-score likelihood matrix `Q` (`model.py:570-571`; `sparse_plus.py:89-91`):**
   Let $R_{\max} = \max_{i,j} R_{i,j}$ (global matrix maximum, since `scale()` is called with `axis=None`):
   $$Q_{i,j} = \operatorname{expm1}\!\left(100 \cdot \frac{R_{i,j}}{R_{\max}}\right)$$
3. **Ambiguity indicator & fragment weights (`model.py:597, 608-617`):**
   - $Y_i = \mathbb{1}\!\left[|\{j : Q_{i,j} > 0\}| > 1\right]$ (unique vs ambiguous *across features including `__no_feature`*).
   - $w_i = \max_j Q_{i,j}$, $\quad w_{\max} = \max_i w_i = \operatorname{expm1}(100) \approx 2.688 \times 10^{43}$.
   - Weighted priors: $\tilde{a}_\pi = a_\pi w_{\max}$ (default $a_\pi = 0$), $\tilde{a}_\theta = a_\theta w_{\max}$ (default $a_\theta = 200{,}000$).
   - Fixed unique-fragment sum: $U_j = \sum_{i: Y_i=0} Q_{i,j}$.
4. **Initialization (`model.py:585, 591`):** $\pi_j^{(0)} = 1/K$, $\theta_j^{(0)} = 1/K$, where $K$ is the number of active features (plus `__no_feature`), not all annotated GTF features.
5. **E-step (`model.py:620-640`):**
   $$z_{i,j}^{(t)} = \frac{\pi_j^{(t-1)} \left(\theta_j^{(t-1)}\right)^{Y_i} Q_{i,j}}{\sum_{k=0}^{K-1} \pi_k^{(t-1)} \left(\theta_k^{(t-1)}\right)^{Y_i} Q_{i,k}}$$
   (For $Y_i = 0$, $z_{i,j}^{(t)} = 1$ at the sole nonzero $j$ whenever $\pi_j > 0$.)
6. **M-step (`model.py:642-660`):**
   Let $T_j^{(t)} = \sum_{i: Y_i = 1} w_i z_{i,j}^{(t)}$, $W_{\text{amb}} = \sum_{i: Y_i = 1} w_i$, $W_{\text{tot}} = \sum_i w_i$:
   $$\theta_j^{(t)} = \frac{T_j^{(t)} + a_\theta w_{\max}}{W_{\text{amb}} + K a_\theta w_{\max}}, \qquad \pi_j^{(t)} = \frac{U_j + T_j^{(t)} + a_\pi w_{\max}}{W_{\text{tot}} + K a_\pi w_{\max}}$$
7. **Convergence (`model.py:662-724`):**
   - Default: stops when $\sum_j |\pi_j^{(t)} - \pi_j^{(t-1)}| < 10^{-7}$ (ignores $\theta$) or $t = 100$.
   - `--use_likelihood`: uses $\sum_{i,j} z_{i,j} \log(1 + \pi_j \theta_j^{Y_i} Q_{i,j})$ (`model.py:676`), which is **not** the true marginal log-likelihood (uses `log1p`, omits log-sum-exp marginalization, omits $w_i$ and Dirichlet priors).
8. **Reassignment modes (`model.py:726-777`; `sparse_plus.py:99-154`):**
   - `exclude` (default): `binmax(1)` keeps only entries equal to `row_max` to exact float64 precision (`==`), then drops rows with $>1$ tied maxima. A posterior of `0.5000001` vs `0.4999999` assigns **100%** to the leader; `0.5` vs `0.5` discards the read entirely.
   - `choose`: uniformly picks one tied maximum using `np.random.choice`.
   - `average`: divides `1.0` evenly among tied maxima (NOT the EM posterior $z_{i,j}$!).
   - `conf`: zeroes entries $< 0.9$ (`--conf_prob`), then row-normalizes to sum to `1.0` (hard count of confident reads).
   - `unique`: counts only $Y_i = 0$ rows.
   - `all`: counts every nonzero entry (`init_aligned`).
   - There is **no** expected-count (`sum_i z_{i,j}`) reassignment mode in 1.0.3.

### 1.3 Answering Daniel's Intuition Directly
> *"From what I recall it sort of fills in reads of multimapped reads based on reads around where the multimapped reads would have been. It feels hacky, but maybe there isn't a much better way."*

- **Where that intuition is spot-on:** Telescope does anchor ambiguous reads onto loci supported by unique (or higher-scoring SNP-bearing) reads (`U_j`). Because default `pi_prior = 0`, `theta_prior = 200,000`, and `reassign_mode = exclude` (exact-tie `argmax`), it acts as a strong winner-take-all allocator: whenever one copy has even 1–2 extra unique/discriminating reads and the paralog has 0, EM pushes the paralog toward $\pi = 0$ and `exclude` hands 100% of the shared reads to the anchored copy. The arbitrary `expm1(100 * R / R_max)` score weighting and extra `theta` parameter also give it genuinely "hacky" behavior.
- **Where it differs:** It does **not** use local spatial proximity along the chromosome ("reads around the window" or smoothing). It operates purely at the **locus level** via a mixture model inherited from PathoScope (Francis et al., 2013): all uniquely mapped reads anywhere inside a locus increase that locus's global proportion $\pi_j$, which then competes multiplicatively with alignment quality $Q_{i,j}$ to re-weight ambiguous reads across the whole locus (including across chromosomes). That mixture-model principle *itself* is mathematically standard (it is the same foundation as RSEM, Salmon, and kallisto); the flaws are the uncalibrated $Q$ / exponential $w_i$, missing length normalization, missing strand/multi-overlap handling, and hard `argmax` discretization.

---

## 2. Verified Bugs, Numerical Flaws & Edge Cases

| # | Severity | Location | Verified Behavior / Impact | Status in `telescope_patched` |
|---|---|---|---|---|
| 1 | **Critical** | `model.py:570-571, 608-617, 648-658`; `sparse_plus.py:90-91` | **Exponential M-step fragment weighting ($w_i = \operatorname{expm1}(100 R_{i,\max}/R_{\max})$):** global `R_max` scaling + merged-block `alnlen` means a 2×150 bp pair loses ~351× weight at 50 bp mate overlap (250 bp insert), ~123,000× at 100 bp overlap (200 bp insert), ~34× per 10 bp trimmed by `fastp`, and ~2.55× per mismatch (assuming `minAS=48`, `R_max=853`). Prior `theta_prior_wt` is scaled by $w_{\max}$, inflating effective `theta_prior` by orders of magnitude for normal fragments. | Fixed (`delta_as`: per-fragment $s - s_{\max}$, unweighted M-step $w_i = 1$). |
| 2 | **High** | `model.py:40, 289, 303, 570-571`; `calignment.pyx:90-94` | **Uncalibrated `AS` scale & STAR `AS` double-counting:** Bowtie2 local 1 SNP ($\Delta\text{AS}=8$) yields only $e^{800/853} \approx 2.55:1$ likelihood ratio (vs ~1,500:1 at $\varepsilon=0.002$). STAR stores joint pair `AS` on both R1 and R2 (verified **3,583/3,583** identical per `HI`), so `r1.AS + r2.AS = 2 * AS_pair`; 1 SNP ($\Delta\text{AS}=2 \to 4$) yields only ~1.59:1. `minAS` also depends on unannotated reads across the whole BAM. | Fixed (`--aligner auto` deduplicates STAR `AS`; calibrated $\beta$ = 3.0 STAR, 0.75 Bowtie2). |
| 3 | **High** | `model.py:636, 650-658, 753-756` | **`theta` feedback, `theta_prior=200000`, `pi_prior=0`, exact-tie `exclude`:** `theta_prior=0` creates a quadratic $\pi_j \theta_j \propto (U_j+T_j)T_j$ winner-take-all collapse (MAE **129.9** vs **97.9**). `theta_prior=200,000` largely neutralizes $\theta_j \approx 1/K$ (MAE **98.4** vs **97.9** without $\theta$), while `exclude` turns 50.01/49.99 posteriors into 100/0 and drops 50/50 ties to 0/0. | Fixed (`standard` EM without $\theta$, `expected` fractional counts, configurable `tie_eps=1e-12`, float `pi_prior`). |
| 4 | **High** | `model.py:40-46, 303, 636` | **No effective-length normalization & `max` intra-locus aggregation:** A 9.5 kb provirus with unique internal reads captures **100%** of shared LTR reads from an identical 968 bp solo-LTR, even when the solo-LTR is 20× more abundant (**2,363 vs 0** instead of **925 vs 1,438**). Taking `max` instead of `sum` over alignments to the same locus ignores 2× multiplicity of 5'+3' LTRs. | Fixed (`--length_norm eff` with $L_{\text{eff}} = \max(150, L - \mu + 1)$ and `--sum_intra_locus 1`). |
| 5 | **High** | `model.py:788-814` | **Single-winner `f.most_common()[0]` & unimplemented overlap stubs:** Drops all co-overlapping features except one (arbitrary `IntervalTree` tie-break). PanDarkDB's unified GTF has **30,941 same-strand** and **19,223 opposite-strand** HERV×GENCODE exon overlaps. `intersection-strict` and `union` are literal `pass` stubs returning `None` (**Unit test T3:** `TypeError` crash in stock). | Fixed (`--multi_overlap 1`, deterministic tie-break when `0`, all 3 modes implemented). |
| 6 | **High** | `_annotation_intervaltree.py:84-90`; `model.py:788-798` | **No strand-specificity in 1.0.3** (and upstream `main` PR #24 checks `r1_is_reversed` against `stranded_mode[0]` even when an unpaired singleton is actually `read2`). | Fixed (`--stranded_mode RF|FR|R|F`; **T4:** unpaired R2 forward in `RF` $\to$ `+` strand). |
| 7 | **Medium** | `_annotation_intervaltree.py:45, 87` | **1-bp coordinate offset & width expansion:** GTF 1-based inclusive `[s, e]` stored as `[s, e+1)` (1-based half-open), while `pysam.get_blocks()` 0-based half-open `[b_s, b_e)` is queried as `[b_s, b_e+1)` (1 bp left overhang). **T1:** a 4 bp read strictly after `[1, 100]` falsely overlaps `F_LEFT` in stock (`true`), not in patched (`false`). | Fixed (exact 0-based half-open `[s-1, e)` vs `[b_s, b_e)`). |
| 8 | **Medium** | `_annotation_intervaltree.py:38-55` | **No `exon` filter & `assert len(mergeable) == 1` crash:** Loads `gene`/`transcript` rows if present; crashes when an exon bridges two earlier exons of the same gene (**T2:** stock `AssertionError`, `rc=1`; patched `rc=0`). Missing `--attribute` raises `KeyError`; requires trailing `;`. | Fixed (filters `exon`, merges all overlapping/adjacent intervals, skips missing attr with warning). |
| 9 | **Medium** | `alignment.py:34-46, 128-145, 155-161`; `calignment.pyx:68` | **`alns[0].is_proper_pair` gate & `readcache` overwrite:** If record 0 is discordant, *every* alignment in the bundle (including proper pairs) is unpacked as unpaired singletons. `readcache` dict overwrites alignments with identical `(pos, mpos, abs(tlen))` (missing `HI`/CIGAR). `is_unmapped` ignores `r2`. `fetch_bundle` lacks empty-BAM guard. | Fixed (pairs all proper pairs via `HI` tag then multi-value buckets; optionally pairs same-chr discordant; checks `r1` and `r2`). |
| 10 | **Low-Med** | `model.py:295` | **`uint16` score matrix overflow:** Silently wraps modulo 65,536 if `(AS - minAS + 1) + alnlen > 65535`. **T5:** read with `AS=65500` vs `AS=100` (`minAS=0`) flipped to `LO_AS=1, HI_AS=0` in stock; `HI_AS=1, LO_AS=0` in `telescope_fast --compat`. | Fixed (`int64`/`float64` internally). |
| 11 | **Low-Med** | `model.py:345, 541, 676, 699`; `alignment.py:188`; `telescope_assign.py:65`; `helpers.py:37, 111` | Stale `self.read_index` (binds local `_ridx`); `Telescope.__str__` mixes `%s` with `.format`; parallel mode yields `'cached'` string crashing `int(code)` (issue #9); `--logfile` uses `FileType('r')` (**T6:** `rc=2` on new file); `phred(1.0)` returns `255` (SAM "unavailable") and overflows `uint8` near 1; `helpers.py` missing `import re` in `GenomeRegion`. | Fixed across `telescope_fast` and `telescope_py_patched`. |
| 12 | **Verified OK** | `calignment.pyx:79-84`; `helpers.py:74-104` | **CIGAR `N` handling:** `get_blocks()` skips `N` and `D` (`50M1000N50M` $\to$ `[(100,150),(1150,1200)]`). Minor: `merge_blocks(..., dist=1)` merges 1-bp `D` deletions, inflating `alnlen` by 1 bp per 1-bp deletion. | Preserved `N` splitting; changed default `dist=0` (`dist=1` only in `--compat`). |
| 13 | **Critical (perf)** | `model.py:107-120, 218, 295, 336-344, 430-437, 636-638`; `sparse_plus.py:122-129, 161-165` | Pure-Python `IntervalTree` + `pysam` (~19–20k frags/sec on Pax), Python list of tuples, `dok_matrix((1e9, 1e7))` + 3–4 sparse copies, 50M read-name strings in RAM, unconditional `checkpoint.npz` write (10.6 MB for 200k pairs), 5+ sparse allocations/iter in `estep` (including unique rows), 8× `reassign()` calls with Python lambdas, unused/broken `--ncpu`. | Fixed (`telescope_fast`: C++17 IITree, htslib BGZF threads, OpenMP batches, unique-read collapsing, exact equivalence classes, zero checkpoint/read-name strings). |

---

## 3. Is There a Mathematically Better Way?

| Method | Generative Model & Strengths | Key Limitations for HERVs / PanDarkDB |
|---|---|---|
| **Telescope 1.0.3** (Bowtie2 + $(\pi,\theta)$ EM) | Genomic-coordinate locus EM; tolerates unannotated fragments via `__no_feature`. | Exponential $w_i$ bias, uncalibrated `AS`, no length norm, no strand, single-winner overlap, hard `exclude` `argmax`, Bowtie2 misses short-exon spliced reads, ~100 min align + ~75 min Telescope per 55M pairs, ~140 GB RAM. |
| **Patched `telescope_fast` (STAR + length-norm EM)** | Spliced genome alignment; calibrated $\exp(\beta \Delta\text{AS})$ with STAR `AS` dedup & `HI` pairing; unweighted M-step; $1/L_{\text{eff}}$ + intra-locus sum; multi-overlap + strand; `expected` counts + `equiv_group_total` & `identifiability` flags; ~2 min STAR + ~1.5 min EM, ~1–4 GB RAM. | Length-norm assumes roughly uniform read density across a locus (strong 5'/3' bias or LTR-only transcription in a provirus can spill reads to an identical solo-LTR — run `--length_norm none` for sensitivity checks if needed). Uses `AS` rather than base-quality-level error models. |
| **RSEM / Salmon / kallisto** (transcriptome EM) | Gold-standard length-normalized EM; Salmon adds fragment-length, GC, sequence, and positional bias models plus Gibbs/bootstrap uncertainty. In our test, **Salmon 1.10.1** on STAR `TranscriptomeSAM` achieved **MAE = 10.3, FP0 = 0.0**. | Requires a complete transcriptome FASTA (mapping-based Salmon without full-genome decoys had **MAE = 58.3, FP0 = 135.4**, leaking 135 reads into silent solo-LTR, and deduplicated 100%-identical copies unless `--keepDuplicates` is passed). Intronic/unannotated read-through transcription requires full-genome decoys or STAR `TranscriptomeSAM`. Does not preserve genomic `__no_feature` competition cleanly for partial/fragmented LTRs. |
| **TEtranscripts / SQuIRE / ERVmap** | `TEtranscripts`: fast subfamily-level EM (avoids paralog unidentifiability). `SQuIRE`: STAR + locus-level EM. `ERVmap`: strict unique-only filtering (zero false reassignment). | `TEtranscripts` sacrifices locus resolution (unusable for individual HML-2/nonref loci). `ERVmap` discards most reads from young HML-2/HERV-H paralogs (0 sensitivity on identical copies). `SQuIRE` is much slower and less maintained. |

**Bottom line:** The mathematically right solution for locus-specific HERV/PanDarkDB quantification is **STAR 2.7.11b (spliced) + calibrated, strand-aware, length-normalized EM with equivalence-class uncertainty reporting** (either `telescope_fast` on genome BAM, or Salmon `TranscriptomeSAM` with genomic-decoy filtering and `--keepDuplicates` / Gibbs bootstraps). Crucially, **no** short-read EM can identify which of two 100%-identical paralogs (e.g., identical tandem `7p22.1` HERV-K108 units) generated a read; the honest mathematical fix is reporting **`expected_count`**, **`unique_count`**, **`mean_post_prob`**, **`equiv_group_id`**, **`equiv_group_total`**, and an **`identifiability` flag** (`UNIQUE_DOMINANT`, `ANCHORED`, `SNP_ANCHORED`, `WEAKLY_ANCHORED`, `UNIDENTIFIABLE`).

*(Note on `theta_prior` and `equiv_group_total` nuance: for `R3_P9995` — 99.95% identical, 2 SNPs / 4 kb — finite-sample Poisson noise across ~20 SNP-spanning reads gave ~371 / 629 across BOTH `telescope_fast` and Salmon STAR-aln vs 500 / 500 truth; stock Telescope swung wildly to 42 / 958 with Bowtie2 and 933 / 67 with STAR! Grouping them in `EG_2` with `equiv_group_total = 1000.00` and `UNIDENTIFIABLE` is the only statistically honest summary.)*

---

## 4. Quantitative Ground-Truth Benchmark (Slurm Jobs `8418303` & `8419365`, `pax019`)

### 4.1 Bundled Dataset Parity (`data/alignment.bam`, 1,000 HML-2 pairs, 99 loci)
- `stock 1.0.3` vs `telescope_py_patched --compat`: **59/59** active loci, `max_diff = 0.0` (`final_count`, `unique_count`, `init_aligned`, `final_prop`).
- `stock 1.0.3` vs `telescope_fast --compat` (1t & 4t): **59/59** active loci, `max_diff = 0.0` across all four columns; identical `RunInfo` (`total=1000, pair_mapped=1000, overlap_ambig=1000`).
- Walltime: `3.10 s` (stock) $\to$ `1.44 s` (`py_patched`) $\to$ `0.063 s` (`fast` 1t) $\to$ `0.038 s` (`fast` 4t, **81× faster**).
- On `HML2_1q22` (`unique_count=0, init_best=326, final_count=1000`), `telescope_fast` appends `equiv_group_id=EG_1, equiv_group_size=32, equiv_group_total=1000.00, identifiability=SNP_ANCHORED`.

### 4.2 Overall Accuracy Across 7 Synthetic Regimes (2×100 bp, RF-stranded, `frag=250±35 bp`, `err=0.002`)
*(Unannotated intergenic reads = 1,000; `__no_feature` leakage was `0.0` across all runs.)*

| Configuration | MAE | RMSE | Pearson $r$ | Spearman $\rho$ | FP on 0-loci | Wall (s) |
|---|---:|---:|---:|---:|---:|---:|
| `BT2_stock_1.0.3` | 287.2 | 514.4 | 0.8961 | 0.7174 | 1,000.0 | 4.41 |
| `BT2_py_compat` | 287.2 | 514.4 | 0.8961 | 0.7174 | 1,000.0 | 2.59 |
| `BT2_fast_compat` (4t) | 287.2 | 514.4 | 0.8961 | 0.7174 | 1,000.0 | 0.04 |
| `BT2_fast_unstr_noLN` | 155.0 | 385.8 | 0.9393 | 0.8482 | 500.0 | 0.04 |
| `BT2_fast_RF_noLN` | 97.9 | 346.8 | 0.9496 | 0.8943 | 0.0 | 0.04 |
| `BT2_fast_RF_eff_b0.25` | 13.0 | 40.7 | 0.9993 | 0.9955 | 0.0 | 0.04 |
| **`BT2_fast_RF_eff_b0.5`** | **8.2** | **31.0** | **0.9996** | **0.9970** | **0.0** | **0.04** |
| `BT2_fast_RF_eff_b1.0` | 8.5 | 30.0 | 0.9996 | 0.9970 | 0.0 | 0.04 |
| `BT2_py_RF_eff_b0.5` | 8.2 | 31.0 | 0.9996 | 0.9970 | 0.0 | 2.90 |
| `BT2_fast_RF_eff_excl` (`exclude` vs `expected`) | 78.1 | 171.0 | 0.9884 | 0.9412 | 0.0 | 0.04 |
| `BT2_fast_theta0_ablation` (`theta_prior=0`, no LN) | 129.9 | 367.0 | 0.9445 | 0.8669 | 0.0 | 0.04 |
| `BT2_fast_theta200k_ablation` (`theta_prior=200k`, no LN) | 98.4 | 346.9 | 0.9496 | 0.8943 | 0.0 | 0.04 |
| `STAR_R5_stock_1.0.3` | 287.2 | 513.4 | 0.8945 | 0.7285 | 1,000.0 | 4.61 |
| `STAR_R5_fast_compat` (4t) | 287.2 | 513.4 | 0.8945 | 0.7285 | 1,000.0 | 0.04 |
| `STAR_R5_fast_RF_noLN` | 100.0 | 347.3 | 0.9495 | 0.8937 | 0.0 | 0.04 |
| `STAR_R5_fast_RF_eff_b0.5` | 40.6 | 108.2 | 0.9948 | 0.9816 | 48.6 | 0.04 |
| `STAR_R5_fast_RF_eff_b1.0` | 24.7 | 59.0 | 0.9985 | 0.9923 | 31.2 | 0.04 |
| `STAR_R5_fast_RF_eff_b2.0` | 13.2 | 37.0 | 0.9994 | 0.9948 | 3.6 | 0.04 |
| **`STAR_R5_fast_RF_eff_b3.0`** | **9.7** | **32.2** | **0.9995** | **0.9951** | **0.0** | **0.05** |
| `STAR_R5_fast_RF_eff_b2_as2x` (eff. $\beta=4.0$) | 8.9 | 30.7 | 0.9996 | 0.9966 | 0.0 | 0.04 |
| `STAR_R5_fast_RF_eff_nm` (`delta_nm`, $\beta=4.0$) | 23.1 | 50.7 | 0.9989 | 0.9926 | 64.7 | 0.04 |
| `STAR_R5_fast_unstr_eff_b2.0` | 124.9 | 284.1 | 0.9637 | 0.9162 | 1,029.5 | 0.04 |
| `STAR_R1_fast_RF_eff_b2.0` | 12.2 | 35.5 | 0.9994 | 0.9948 | 3.5 | 0.03 |
| `STAR_R10_fast_RF_eff_b2.0` | 13.2 | 37.0 | 0.9994 | 0.9948 | 3.6 | 0.04 |
| `STAR_R20_fast_RF_eff_b2.0` | 13.2 | 37.0 | 0.9994 | 0.9948 | 3.6 | 0.04 |
| `Salmon_1.10.1_map_ISR` (no genome decoy) | 58.3 | 134.4 | 0.9920 | 0.9609 | 135.4 | 1.06 |
| **`Salmon_1.10.1_STAR_aln_ISR`** | **10.3** | **30.5** | **0.9996** | **0.9967** | **0.0** | **3.19** |

**Key STAR parameter findings:**
- **`delta_as` beats `delta_nm`:** `nM` ignores soft-clipping, so reads spanning a provirus LTR-internal junction that soft-clipped onto `R6_SILENT_SOLO` still had `nM=0`, leaking **64.7** false reads into the silent solo-LTR (vs **0.0** for `delta_as` $\beta=3.0$).
- **Temperature $\beta$:** Because 1 SNP is $\Delta\text{AS}=2$ in STAR (after deduplicating pair `AS`) vs $\Delta\text{AS}=8$ in Bowtie2 local, STAR needs a 4× larger $\beta$: **$\beta = 3.0$** ($\Delta = -6$, 403:1 per SNP, matching Bowtie2 $\beta = 0.75$) eliminated all false positives (`FP0 = 0.0`, `MAE = 9.7`). Note: at higher error/polymorphism rates, `beta = 2.0–3.0` balances SNP discrimination against tolerance for sequencing errors.
- **`--outFilterMultimapScoreRange`:** `R=5`, `R=10`, and `R=20` gave identical results at $\beta=2.0$ (`MAE = 13.2`); `R=5` is the recommended sweet spot because it retains 0-, 1-, and 2-SNP candidates (preventing a single sequencing error or donor polymorphism from forcing a unique wrong-locus assignment, unlike `R=1`) without the BAM bloat of `R=20`.

### 4.3 Spotlight Locus Counts (Key Regimes)

| Locus | True | BT2 Stock | BT2 Fast (RF, eff, b0.5) | STAR Stock | STAR Fast (RF, eff, b3.0) | Salmon STAR-aln | Salmon Map |
|---|---:|---:|---:|---:|---:|---:|---:|
| `R2_P95_UN_1 / _2` (10:1) | 2000 / 200 | 2000 / 200 | 2000 / 200 | 2001 / 199 | 2000 / 200 | 2000 / 200 | 2000 / 200 |
| `R3_IDENT_1 / _2` (100% id) | 500 / 500 | **0 / 0** | **500 / 500** | **1000 / 0** | **500 / 500** | 504.1 / 495.9 | **1000 / 0** |
| `R3_P9995_1 / _2` (99.95%) | 500 / 500 | **42 / 958** | 370.9 / 629.1 | **933 / 67** | 367.8 / 632.2 | 376.3 / 623.7 | 375.6 / 624.4 |
| `R3_P995_A / _B` (99.5%) | 1000 / 100 | **1077 / 23** | **998.9 / 101.1** | **1099 / 1** | **1001.5 / 98.5** | 988.2 / 111.8 | 989.6 / 110.4 |
| `R4_GENE2 / HERV2_ACT` | 2000 / 500 | **2500 / 0** | **2000 / 500** | **2500 / 0** | **2000 / 500** | 2000 / 500 | 2000 / 500 |
| `R4_GENE3_SIL / HERV3_ONLY` | 0 / 1000 | **1000 / 0** | **0 / 1000** | **1000 / 0** | **0 / 1000** | 0 / 1000 | 0 / 1000 |
| `R5_INT_HERV1/2/3` (intronic) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| `R6_SILENT_PROV / SOLO` | 1850 / 0 | 1850 / 0 | 1850 / 0 | 1850 / 0 | 1850 / 0 | 1850 / 0 | 1714.6 / **135.4** |
| `R6_EQ_PROV / SOLO` | 1850 / 144 | **1994 / 0** | **1849.8 / 144.2** | **1994 / 0** | **1838.2 / 155.8** | 1850.3 / 143.7 | 1693.7 / 300.3 |
| `R6_HIGH_PROV / SOLO` (20×) | 925 / 1438 | **2363 / 0** | **912.4 / 1450.6** | **2363 / 0** | **900.9 / 1462.1** | 912.8 / 1450.2 | 835.9 / 1527.1 |
| `R7_WBUG_1 / _2` (insert wt) | 959 / 96 | **50 / 1005** | **959.1 / 95.9** | **50 / 1005** | **959.1 / 95.9** | 964.2 / 90.8 | 964.2 / 90.8 |

*(Note: on `R5` in the 2×100 bp benchmark, exons were 300–500 bp so at least one mate fit inside an exon and Bowtie2 rescued pairs as mixed singletons, giving 2,500/2,500 and 999/1,000. In the realistic short-exon test below — 12 × 110 bp exons, 2 kb introns, **2×150 bp** reads, 2,000 true pairs — Bowtie2 returned **0 / 2,000** for `SHORT_EX_GENE` under both stock and `telescope_fast`, while STAR returned **2,000 / 2,000** with `INT_HERV = 0`. Both `STAR_R5_stock_1.0.3` and `STAR_R5_fast_compat` also collapsed `R3_IDENT` to `1000 / 0` — and `ID1/ID2` to `500 / 0` — whereas `BT2` compat discarded both as exact ties `0 / 0`, and `telescope_fast` improved mode split them `500 / 500` and `250 / 250`.)*

### 4.4 Real 602,056-Feature PanDarkDB GTF Throughput & Peak RSS (`os.wait4` `ru_maxrss`)
Using `track3a_unified_gencode_v49_plus_herv_nonref.merged.gtf` (1,162,766 exons) and synthetic queryname-collated BAMs (60% unique, 40% 5-locus multimappers = 2.6 pair-alignments / 5.2 BAM records per fragment):

| Run | GTF load (s)* | BAM load (s)* | EM (s, iters)* | Total Wall (s) | Peak RSS (MB) | Speedup vs Stock | RAM vs Stock |
|---|---:|---:|---:|---:|---:|---:|---:|
| `200k_stock_1.0.3` | 72 | 51 | <1 (15) | 130.64 | 2,709.3 | 1.0× | 1.0× |
| `200k_py_patched` | 53 | 41 | 10 (432) | 106.92 | 2,041.7 | 1.2× | 1.3× |
| `200k_fast_1t` | 0.79 | 0.79 | 0.030 (432) | 1.78 | 188.9 | **73.4×** | **14.3×** |
| `200k_fast_4t` | 0.80 | 0.29 | 0.030 (432) | 1.33 | 188.9 | **98.2×** | **14.3×** |
| `1M_fast_1t` | 0.80 | 3.85 | 0.033 (466) | 4.71 | 187.4 | — | — |
| `1M_fast_4t` | 0.78 | 1.42 | 0.034 (466) | 2.38 | 187.7 | — | — |

*\*Stage breakdown from job `8418303`; total wall and exact `ru_maxrss` from job `8419365`. Stock also wrote a `10.61 MB` `checkpoint.npz` for 200k pairs (extrapolated ~2.9 GB for 55M pairs).*  
*Linear extrapolation caveat:* At the measured 1M-pair 4-thread load rate (~704k pairs/sec), 55M pairs projects to **~80–120 s** (~1.5–2 min), but real samples with `-k 100` Bowtie2 BAMs (higher average multimapping than 2.6×) and far more distinct equivalence classes than the 4,392 ECs in our 5,000-locus scale test will take proportionally longer and hold larger EC tables (still far below stock's 140 GB, because unique reads and read names consume zero per-read RAM).

---

## 5. Impact on Currently Running `pub_kidney` (`8409784`) & PanDarkDB Recommendations

### 5.1 Impact on Live `pub_kidney` (`8409784`)
- **Measured live state (2026-12-18 02:02 UTC):** `SRR12937852` (55.3M pairs) is at 42.5M pairs after 38 min 11 s (~18.6k frags/sec, +50 s GTF); `SRR12937849` (64.9M pairs) is at 32.5M pairs after 27 min 25 s (~19.8k frags/sec, +49 s GTF). Both are running cleanly and **will not crash** on the exon-only GTF (1,162,766 `exon` rows, 0 non-exon, 0 missing `gene_id`, 0 multi-strand genes), `--ncpu 1`, or CIGAR `N`.
- **Scientific biases affecting `8409784`:**
  1. **Exponential M-step weighting** amplified by `fastp --length_required 30` and overlapping 2×150 bp mates (Regime 7).
  2. **Bowtie2 short-exon dropout** (`--score-min L,0,1.6` requires $\ge 120$ matching bp per 150 bp read), depressing GENCODE exon counts and inflating unspliced HERV TPMs in `compute_telescope_tpm.py`, while missing spliced HML-2 `rec`/`np9`/`env` junctions.
  3. **Single-winner `most_common()[0]`** across **30,941 same-strand** and **19,223 opposite-strand** HERV×GENCODE exon overlaps in the unified GTF.
  4. **Unstranded 1.0.3** (manifest sets `strand=None` for all 12 samples; if any PRJNA638927/PRJNA878298 libraries are actually TruSeq Stranded RF, sense/antisense reads mix across those 19,223 overlaps — verify strandedness on a subset with RSeQC or Salmon `-l A`).
  5. **No length normalization** (solo-LTRs sharing identical LTRs with active proviruses get zeroed out) and **exact-tie `exclude` `argmax`** (50.1/49.9 $\to$ 100/0; 50/50 $\to$ 0/0).
- **Recommendation for `8409784`:** Do **not** kill the running array mid-flight; let it finish as a legacy stock-Telescope 1.0.3 reference baseline (useful for comparing old vs new PanDarkDB). Then re-quantify those 12 samples with **STAR 2.7.11b + `telescope_fast`** once validated (~3–6 min/sample instead of ~3 hours/sample, so all 12 finish in minutes).

### 5.2 Recommended Production Pipeline for PanDarkDB Track 3a
1. **Align with STAR 2.7.11b** (replacing Bowtie2 2.5.1 `-k 100 --very-sensitive-local`):
   ```bash
   STAR --runThreadN ${CPUS} --genomeDir "${STAR_IDX}" \
     --readFilesIn "${T1}" "${T2}" --readFilesCommand zcat \
     --outSAMtype BAM Unsorted --outSAMunmapped Within \
     --outFilterMultimapNmax 100 --outFilterMultimapScoreRange 5 \
     --outSAMattributes NH HI AS nM NM MD \
     --quantMode TranscriptomeSAM   # optional, for Salmon cross-check / isoform TPM
   ```
2. **Quantify with `telescope_fast`** (with exact library strandedness inferred/verified first via Salmon `-l A` or RSeQC `infer_experiment.py`):
   ```bash
   /cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/telescope_patched/bin/telescope_fast assign \
     --attribute gene_id --ncpu "${CPUS}" \
     --stranded_mode "${STRAND}" \
     --aligner star --score_mode delta_as --score_beta 3.0 \
     --model standard --length_norm eff --reassign_mode expected \
     --outdir "${WORK}/tel_out" --exp_tag "${SAMPLE}" \
     "${STAR_BAM}" "${GTF}"
   ```
   *(Keep `--length_norm none` as a fast secondary run if evaluating proviruses with strong 5'/3' truncation bias or LTR-only transcription.)*
3. **Propagate `identifiability`, `unique_count`, `mean_post_prob`, and `equiv_group_total`** into PanDarkDB output tables so downstream analyses never mistake a `UNIDENTIFIABLE` or `WEAKLY_ANCHORED` paralog for a uniquely resolved locus.

---

## 6. Files Created & Unpatched Scope

**Under `/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/tools/telescope_patched/`:**
- `src/telescope_fast.cpp` — standalone C++17 + htslib 1.9 + OpenMP implementation (compiles cleanly with `-O3 -std=c++17 -fopenmp -Wall -Wextra`, zero warnings, links `telescope_env/lib/libhts.so.2` via `rpath`).
- `Makefile` — build file (`make` produces `bin/telescope_fast`, `version 1.0.3-patched1`).
- `bin/telescope_fast` — compiled binary (verified compatible with `compute_telescope_tpm.py`).
- `py_patched/telescope/` — patched Python package copied from 1.0.3 (`_annotation_intervaltree.py`, `_alignment.py`, `alignment.py`, `sparse_plus.py`, `helpers.py`, `model.py`, `telescope_assign.py`, `_version.py`).
- `bin/telescope_py_patched` — wrapper running `py_patched/telescope` under `telescope_env/bin/python`.
- `diff_vs_1.0.3.patch` — unified diff of `py_patched/telescope` against stock 1.0.3.
- `bench/sim_and_bench.py`, `bench/run_bench.sbatch`, `bench/bench_results.json`, `bench/tel_bench_8418303.{out,err}` — 7-regime + parity + unit tests + 602k GTF scale benchmark.
- `bench/rss_and_splice_check.py`, `bench/run_rss.sbatch`, `bench/rss_and_splice.json`, `bench/tel_rss_8419365.{out,err}` — exact `os.wait4` RSS + short-exon 2×150 spliced test + STAR `(qname, HI)` `AS` check.
- `TELESCOPE_AUDIT_REPORT.md` — this report (also saved to `/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/TELESCOPE_AUDIT_REPORT.md`).

**Intentionally left unpatched / not implemented in `telescope_fast`:**
- `--updated_sam` and `--save_checkpoint` / `resume` are supported in `telescope_py_patched` only (not in `telescope_fast`, because avoiding per-read string storage and temporary BAMs is what keeps `telescope_fast` at ~189 MB RSS).
- Base-quality-aware / GC-bias / positional-bias / fragment-length likelihood modeling (use Salmon on `TranscriptomeSAM` with genomic decoys if needed).
- Bootstrap / Gibbs sampling credible intervals (fast union-find `equiv_group_total` + `mean_post_prob` are reported instead).
