# Adventure 06 — `WEFT-Microbe`: Bacterial Methylation Flanking Epistasis, Basecaller Auditing & Bacterial RNA 3'-End Structure

> **Origin:** Comsequent's strongest anchored real-data regime (`docs/DEV_INSIGHTS.md` §0: bacterial methylation) + Oliver's microbiome research domain.
> **Scope (Post-Pass-1 Reconfiguration, 2026-12-02):** Stage 1 focuses strictly on **two anchored pillars** — **Pillar 1 (Bacterial 6mA Flanking Epistasis & Basecaller Auditing)** and **Pillar 2 (Bacterial RNA 3'-End Structure, NusA Perturbation & `RNAfold` Residual Auditing)**. Former Gate 2 (de novo motif-calling F1) and former Gate 4 (unanchored phage avoidance) are removed from Stage 1 (Steers 7–8 `VERIFIED_CLOSED`).
> **Standing Constraint:** **ZERO CRISPR-Cas real-data analyses** (no Cas9/Cas13/PAM/editing mechanics). *(Per O.J.R. Pass 0 triage, host labels derived from CRISPR spacer matches do not breach this rule if ever used in future work.)*

---

## 1. Competitive Landscape & Hypotheses (Untested Pre-`CP1`)

### A. Out-of-Scope Regimes
- **De novo consensus methylation motif calling in ONT/PacBio:** `Nanomotif`, `MicrobeMod`, `modkit motif search`, `MultiMotifMaker`. We sit *downstream* of per-site basecaller/kinetics calls on known or pre-called motifs.
- **Unanchored bacterial TF PWM discovery:** `STREME`/`MEME` (`DEV_INSIGHTS.md` §0 & §8.1).
- **Single-sequence MFE terminator folding / classification:** `RNAfold`/`Infernal`/`BacTermFinder` — our goal is to **audit their residuals** on quantitative termination efficiency (`TE`), not to replace them.

### B. Pillar 1 Confounders & Controls (Bacterial 6mA Flanking Epistasis vs. `audit-caller`)
> **Sequence-Context Measurement Confound:** Both ONT Dorado (pore k-mer context) and PacBio SMRT kinetics (IPD context) exhibit strong flanking sequence bias. Naive `weft continuous` on raw native `%mod` around a methylation motif cannot distinguish biological flanking modulation from basecaller/kinetics artifacts.

**Planned Stage-1 Controls (to be evaluated empirically at `CP1`):**
1. **Specificity & False-Positive Controls (WGA & Isogenic Knockout):**
   - **Native-vs-WGA Continuous Contrast (`y_diff = %mod_WT - %mod_WGA`):** Controls context-dependent false positives on unmethylated (WGA) DNA. Because WGA is ~0% methylated, `y_diff` cannot control context-dependent missed calls (false negatives) at truly methylated sites.
   - **Isogenic Type I MTase Knockout (`Psph ΔhsdMSR` vs. WGA in Zenodo `15165726`):** Knockout DNA is unmethylated at the cognate motif (like WGA), so it serves as a **specificity and false-positive control** on native DNA (testing whether candidate flanking signals disappear when the methyltransferase is deleted), *not* as a missed-call control.
2. **Missed-Call Control (Cross-Platform Biophysical Orthogonality):**
   - **ONT Dorado $\cap$ PacBio SMRT Replication:** Pore ionic current and polymerase IPD kinetics have distinct physical mechanisms; cross-platform sign and effect replication (`Dorado y_diff` vs. `PacBio SMRT IPDRatio`) is the **sole missed-call control** in Stage 1. During `CP0`, we check missingness of `_SMRT.gff` entries across all motif positions (since `ipdSummary` may omit undetected sites where methylation is weak) and report missingness rates explicitly.
3. **Fallback / Pivot Hypothesis (`weft-microbe audit-caller`, Arm 1B):**
   - Fits an out-of-strain **A-centered 9-mer empirical-Bayes lookup baseline** (`[-4..+4]`, $4^8 = 65{,}536$ cells) on all unthinned `bact_k50_mask`-passing `k12` WGA A-positions, then runs `weft continuous` on out-of-strain WGA residuals `r_i = %mod_WGA - \hat{y}_{\text{9mer}}` on spatially thinned `Psph` (`DEV`) and `DC3000` (`VAL_DEV`) A-centered `[-15..+15]` windows using `--drop-center --matched-offsets -4,-3,-2,-1,1,2,3,4` (testing strictly interactions with **at least one position outside the 9-mer window `[-4..+4]`**).

### C. Pillar 2 Hypotheses (Bacterial RNA 3'-End Structure, NusA Perturbation & `RNAfold` Residual Audit)
1. **Positive Control — Anchored RNA Hairpin Geometry (`Rend-seq`, `GSE95211`, Sub-gate 3A):** Anchored at exact 3'-OH termination sites in unified window **`L = 40` (`[-35, +4]` inclusive, where `0` is the 3'-OH termination base)**, known Rho-independent terminator stems should show complementary (`WC+GU`) anti-diagonal enrichment over matched random intergenic windows and RNA-strandedness (`GU > AC`) asymmetry that reverses sign (`GU < AC`) on antisense-strand windows. *(Recovering known terminator hairpins is a positive control validating the structural readout, not a novel biological finding.)*
2. **Causal Factor Perturbation (`Term-seq`, `GSE154522` + `GSE67058`, Sub-gate 3B):** Single pre-registered primary perturbation **`ΔTE_NusA = TE_WT - TE_dA`** in *B. subtilis* `GSE154522` (derived from paired `_final_coverage.bedgraph.gz` and `_final_peaks.bedgraph.gz` via upstream-vs-downstream read-through `TE = 1 - cov_down / cov_up`), residualized against a pre-registered `RNAfold` MFE + U-tract baseline so known weak-U-tract effects cannot trivially pass, with published `GSE67058_terminators.txt.gz` (`Δ%T`) as an independent non-vault replication check.
3. **Quantitative `RNAfold` Residual Audit (`Rend-seq`, `GSE95211`, Sub-gate 3C):** Fit an `RNAfold` MFE + U-tract (+ 3-mer/GC) baseline predicting continuous `TE` on `DEV` (*E. coli*), run `weft continuous` on out-of-fold residuals, and test strictly held-out $\Delta R^2$ on `VAL_DEV` (*B. subtilis* non-vault blocks `mod 5 ∈ {0,1,2}`). *`BacTermFinder` is excluded from `DEV`/`VAL_DEV` because published reports indicate *E. coli* and *B. subtilis* appear in its training data.*

---

## 2. Stage-1 vs. Stage-2 Engine Boundaries (Aligned with `ROADMAP.md`)

### A. Stage 1 (`CP0`–`CP1`): Frozen `WEFT v1.0.0` Binary + Python Extractors (Zero Rust Forks)
- **Frozen Binary:** Unmodified `WEFT v1.0.0` (`WEFT` @ `587df09`, built `--locked` into gitignored `data/weft_target/release/weft`; `$WEFT_BIN`), supporting `discrete`, `factorial`, and `continuous` modes with `L <= 64` and row-level within-stratum Westfall–Young max-$T$ permutation.
- **Mandatory Stage-1 Python Pre-Processing:**
  1. **Duplex Palindrome Collapse:** Collapse palindromic motif sites (e.g., `GATC`) to **one row per duplex** (canonical `+` orientation) before calling `weft`.
  2. **ACF-Driven Spatial Thinning (Steer 14):** Rather than an arbitrary 5-kb cap that collapses `N_dev` below `2,000`, measure the empirical spatial autocorrelation function (ACF) of each arm's continuous outcome on `CP0` null/WGA data at lags `d ∈ {L, 100, 250, 500, 1000, 2500, 5000}` bp. **Pre-registered rule:** set `d_thin` to the smallest lag $d \ge L$ in that grid where $|\hat{\rho}(d)| < 0.05$ AND the `CP0` real-outcome null panel holds empirical `FWER <= 0.05`.
  3. **Post-Thinning `N_dev` Scan Tiering (Steer 14 & `META_PLAN.md` §3.7.1):**
     - `N_dev >= 2,000`: allow `--max-order 2` (`--max-order 3` only if `N_dev >= 10,000` with `--min-exp 5.0`).
     - `500 <= N_dev < 2,000`: restrict to **`--max-order 1` (3-df)** and pre-registered 1-df contrasts (NO blind order-2/order-3 whole-matrix scan).
     - `N_dev < 500`: **drop the arm at `CP0`** before `CP1`.
  4. **Bacterial Mappability & Repeat Mask (`bact_k50_mask`, Steer 10):** Exact **50-mer self-uniqueness across both strands** of the reference assembly (every 50-mer overlapping the window occurs once in the genome + reverse complement) plus RefSeq GFF exclusion of `rRNA`, `tRNA`, `tmRNA`, `mobile_element`, `repeat_region`, and CDS/pseudogene features annotated with `transposase` or `IS` family product terms. *(Note: RefSeq GFFs do not reliably annotate prophages, so prophages are not claimed to be masked by GFF.)*
  5. **Deterministic Bacterial Stratification (`CDS_frame × local_GC_bin × replichore`, Steer 10):**
     - `CDS_frame ∈ {0, 1, 2, intergenic}` from RefSeq GFF CDS intervals.
     - `local_GC_bin`: quartile/tertile of 200-bp local GC centered on the anchor.
     - `replichore`: (i) circular chromosome with annotated `dnaA` → leading/lagging half-circle split at `dnaA` midpoint (`oriC`) vs `(oriC + len/2) % len`; (ii) linear chromosome (*S. coelicolor* A3(2)) → left (`pos < oriC`) vs right (`pos >= oriC`) of `dnaA`; (iii) multi-chromosome genome (*V. natriegens*) → per-chromosome split using `dnaA`/`parA` or midpoint; (iv) plasmids `< 500 kb` → single per-plasmid bin.
  6. **Gate 3A Structural Contrasts & Permutation Driver (O.J.R. Debt-Cap Exception, Pass 0 Steer 3):** Exact formulas and permutation null specified in §5 below.

### B. Stage 2 (`CP2+`, Strictly Gated on `CP1` Go/Pivot Sign-Off)
Built in shared `weft-core` *only* for surviving pillars: native `--rc-sym`, `--block-col`, optional `L <= 128` packing, and structural anti-diagonal/clique post-processor.

---

## 3. Verified Public Datasets (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json`)

All sizes, file counts, contig names, column counts, and throughput numbers below were written programmatically by `pilot/cp0_verify_datasets.py` on `2026-12-02` (`VAULT_FINAL` files were never opened). Metadata not present on a repository page is explicitly marked as not stated on the record:

1. **Pillar 1 Primary — Bacterial 6mA Benchmark (`Zenodo 15165726`, DOI `10.5281/zenodo.15165726`):**
   - **Companion Repo Verified (`LuBeifang/TGS-comparison-for-bacteria-6mA` README):** Links DOI `10.5281/zenodo.15165726` to NCBI BioProject `PRJNA1119015` and `Dorado 0.5.0`. *(Pore chemistry — e.g. R10.4.1 vs R9 — and journal citation are not stated on the Zenodo record or repo README and are not claimed as verified here.)*
   - **Verified File Formats & Contigs (`DEV`/`VAL_DEV` header probes; 1.01 MB/s throughput):**
     - Dorado `.bed` files are 18-column per-site bedMethyl tables (coverage + percent modified).
     - PacBio `_SMRT.gff` files are 9-column `ipdSummary` GFFs (`IPDRatio`); `_m6A.gff` files are 15-column filtered calls.
     - **`DEV_Psph_k12` (11 files, `1,800.24 MB` computed):** `Psph` (`refseq|NC_005773.3|chromosome`, matching RefSeq `GCF_000012205.1`; WT + WGA + `ΔhsdMSR` Dorado & PacBio SMRT) and `k12` (`NC_000913`, matching RefSeq `GCF_000005845.2`; WT + WGA Dorado only — no PacBio).
     - **`VAL_DEV_DC3000` (4 files, `610.73 MB` computed):** `DC3000` (`NC_004578.1`, matching RefSeq `GCF_000007805.1`; WT + WGA Dorado + WT PacBio SMRT).
     - **`VAULT_FINAL_BC_kp` (8 files, `1,561.36 MB` computed; never opened):** `BC` and `kp` WT + WGA Dorado + WT PacBio SMRT. *(Species identity and public reference contigs for `BC`/`kp` are not verified from vault files pre-`CP3`.)*
     - **Dropped from `DEV`:** `ecoli` (`ecoli_WT_6mA.bed`, 861.26 MB) uses private contig `ecoli1_980_2_tig00000001_pilon_pilon_pilon` with no verified public FASTA assembly; excluded from Stage 1.
2. **Pillar 2A — Cross-Species `Rend-seq` Atlas (`GEO GSE95211`, Lalanne et al., *Cell* 2018):**
   - **Verified:** `GSE95211_RAW.tar` (247 MB, 0.79 MB/s), 21 samples, WIG files (`3f`/`3r`/`5f`/`5r` + `_no_shadow`), spanning 4 species in the same `Rend-seq` assay: *E. coli* MG1655 (`DEV`), *B. subtilis* 168 (`VAL_DEV`, restricted to non-vault blocks `mod 5 ∈ {0,1,2}`), and *Caulobacter vibrioides* + *Vibrio natriegens* (`VAULT_FINAL`).
3. **Pillar 2B — *B. subtilis* NusA-Depletion `Term-seq` (`GEO GSE154522` + `GEO GSE67058`):**
   - **Verified Primary (`GSE154522`):** `GSE154522_RAW.tar` (111 MB, 0.79 MB/s), 8 samples (`WT`, `dA`, `dG`, `dAdG` duplicates) containing **both** `_final_coverage.bedgraph.gz` (12–16 MB) and `_final_peaks.bedgraph.gz` (28–34 KB), enabling direct `TE = 1 - cov_down / cov_up` calculation alongside `zfmandell/Term-seq`'s `TE_calc.py`.
   - **Verified Published-Table Replication (`GSE67058`):** `GSE67058_terminators.txt.gz` (63 KB, 11 tab columns, verified live) directly provides `%T (+ NusA)`, `%T (– NusA)`, `Δ%T`, 9-nt U-tract, and `ΔG (kCal/mol)` across *B. subtilis* terminators.
   - **Dropped:** `GSE188366` (contains `Term-ends.bedgraph.gz` peak heights only, no coverage for `TE`) and `GSE147611` (verified *E. coli* RNET-seq $\sigma^{70}$ pausing).
4. **`CP0` Null-Panel & Reference Genomes (NCBI RefSeq FTP, Live-Verified, Disjoint from `VAULT_FINAL`):**
   - *S. coelicolor* A3(2) (`GCF_000203835.1`, ~72% GC, linear), *E. coli* K-12 MG1655 (`GCF_000005845.2`, ~51% GC), *B. subtilis* 168 (`GCF_000009045.1`, ~43.5% GC), *C. difficile* 630 (`GCF_000009205.2`, ~29% GC), *M. capricolum* (`GCF_000012765.1`, ~24% GC), plus `Psph` (`GCF_000012205.1`) and `DC3000` (`GCF_000007805.1`).

---

## 4. Target Deliverables (Strictly Conditional on Surviving `CP1`–`CP4`)

- **If Surviving `CP1`–`CP4`:** Technical Report (`paper/weft_microbe_technical_report.pdf`), Process Report (`paper/weft_microbe_process_report.pdf`), and Interactive Showcase Site (`explainer/index.html`).
- **If Falsified at `CP1`:** Clean 1-page `KILL_REPORT.md` documenting exact gate outcomes and stopping without Stage-2 Rust engineering.

---

## 5. Pre-Registered Stage-1 Gates (`CP0` & `CP1`, Synchronized with `ROADMAP.md`)

### Checkpoint `CP0` — Null Panel, Oracle-Fails, ACF Thinning & Power Pre-Check
- **Null Panel:** Frozen `weft v1.0.0` across all 5 RefSeq null genomes (24%–72% GC; zero vault overlap) in **every mode used by Stage-1 gates** (`continuous`, `discrete`, and the Gate 3A permutation driver) on deployment-shaped units (motif-anchored sites and 3'-end-like windows) across `N ∈ {25, 50, 100, 500, 2000}` (up to maximum achievable `N` after `d_thin`).
  - **Passing arm:** Duplex-collapsed, `bact_k50_mask`-filtered, `d_thin`-thinned, `(CDS_frame × local_GC_bin × replichore)`-stratified rows MUST hold empirical **FWER $\le 0.05$**.
  - **Oracle-fail arms (same `weft` binary, one safeguard off; planted imbalance strength explicitly reported):**
    1. Dropped stratum column under reported CDS/GC imbalance (`FWER > 0.50`);
    2. `--no-center-strata` in `continuous` mode under reported stratum baseline shift (`FWER > 0.50`);
    3. Dependent rows left in — **values assigned per duplex, then duplicated onto both strands (and/or overlapping windows)** so dependence is real (`FWER > 0.05`, reported quantitatively).
- **Power Abort Rule (Steer 6d & Steer 14b):** Compute post-filter $N_{\text{dev}}$, empirical $\sigma^2(y)$, and `MDE_80%` at `CP0`. Drop any arm before `CP1` if `N_dev < 500`, OR if `MDE_80% > 0.15` (15% mod) for Arm 1A, OR `MDE_80% > 0.05` (5% mod) for Arm 1B WGA residuals, OR `MDE_80% > 0.20` (20% `ΔTE`) for Sub-gate 3B.

### Checkpoint `CP1` — Two Stage-1 Smoke Gates (Zero Rust Forks)

#### Gate 1 — Bacterial 6mA Flanking Epistasis (Arm 1A) vs. `audit-caller` Pivot (Arm 1B) (`Zenodo 15165726`)
- **Arm 1A (Biological Flanking Epistasis, `weft continuous`, primary strain `Psph` `DEV`):**
  - Anchored on duplex-collapsed, `bact_k50_mask`-filtered, `d_thin`-thinned `Psph` Type I motif sites (`N_dev` tiering from §2A.3).
  - Run `weft continuous` on Dorado `y_diff = %mod_WT - %mod_WGA`, `Psph` knockout specificity check `y_ko = %mod_ΔhsdMSR - %mod_WGA`, and paired PacBio SMRT `IPDRatio` (reporting missingness across motif sites explicitly). *(`k12` has no PacBio file and does not enter Arm 1A replication; `DC3000` serves as `VAL_DEV` cross-platform replication only, with no knockout clause.)*
  - **Pass (Arm 1A):** $\ge 3$ distinct flanking interaction offsets in `Psph` achieving `p_adj <= 0.05` on Dorado `y_diff` that (i) replicate in sign on PacBio SMRT (cross-platform effect-vector Pearson $r > 0.5$ and nominal $p \le 0.01$ on PacBio) AND (ii) attenuate by $> 80\%$ in $|\hat{\beta}|$ (or `p_adj > 0.05`) in `Psph ΔhsdMSR - WGA`.
  - **Pivot Trigger:** If Arm 1A fails (or is dropped at `CP0` on `MDE_80%`), KILL biological MTase-flank claims and evaluate Arm 1B.
- **Arm 1B (`audit-caller` Pivot, `weft continuous` on Out-of-Strain 9-mer Residuals):**
  - **Baseline Fit:** Fit an A-centered 9-mer empirical-Bayes lookup (`[-4..+4]`, $4^8 = 65{,}536$ cells) on **all unthinned `bact_k50_mask`-passing `k12` WGA A-sites**.
  - **Test Input:** Extract A-centered `[-15..+15]` windows on `d_thin`-thinned `Psph` WGA (`DEV`) and `DC3000` WGA (`VAL_DEV`), compute out-of-strain residuals `r_i = %mod_WGA - \hat{y}_{\text{9mer}}`, and run `weft continuous --drop-center --matched-offsets -4,-3,-2,-1,1,2,3,4` (testing strictly interactions with $\ge 1$ position outside `[-4..+4]`).
  - **Pass (Arm 1B):** $\ge 2$ FWER-calibrated (`p_adj <= 0.05`) residual interactions on `Psph` WGA (`DEV`) replicating in sign on `DC3000` WGA (`VAL_DEV`) AND adding $\Delta R^2 \ge 0.01$ strictly held-out on `DC3000` WGA over the 9-mer baseline.
  - **Hard Kill (Gate 1):** If **both** Arm 1A and Arm 1B fail (or are dropped at `CP0`), **KILL Gate 1**.

#### Gate 3 — Bacterial RNA 3'-End Structure, NusA Perturbation & `RNAfold` Audit (`GSE95211` + `GSE154522` + `GSE67058`)
- **Unified Window:** **`L = 40` (`[-35, +4]` inclusive, where `0` is the 3'-OH termination anchor)** after `bact_k50_mask` and `d_thin` thinning.
- **Sub-gate 3A (Positive Control — Calibrated Hairpin Geometry on `GSE95211` *E. coli* `DEV`, O.J.R. Debt-Cap Exception):**
  - **Index Sets:** Let $\mathcal{C} = \{\text{AU, UA, GC, CG, GU, UG}\}$ and $\mathcal{N}_{\text{mm}} = \{\text{AC, CA, AG, GA, CU, UC}\}$, and for any offset pair $(i,j)$ ($i < j$) let $\delta_{ij}(a,b) = p_{ij}(a,b) - p_i(a) p_j(b)$ be the marginal-subtracted excess and $E_{\text{comp}}(i,j) = \sum_{(a,b)\in\mathcal{C}} \delta_{ij}(a,b)$.
  - **On-Anti-Diagonal Stem Band & Span-Matched Off-Band:**
    - $\mathcal{B}_{\text{on}} = \{(i,j) : -34 \le i < j \le -8,\; 5 \le j - i \le 24,\; -48 \le i + j \le -34\}$.
    - $\mathcal{B}_{\text{off}}(d) = \{(i,j) \in [-35,+4]^2 : j - i = d,\; (i + j < -48 \text{ or } i + j > -34)\}$, weighted by $w_d = |\mathcal{B}_{\text{on}}(d)| / |\mathcal{B}_{\text{on}}|$.
  - **Exact Three Exempted Contrasts (evaluated as $\Delta T = T(\text{terminators}) - T(\text{intergenic})$):**
    1. **Signed `WC+GU` vs. Mismatches on $\mathcal{B}_{\text{on}}$:** $T_{\text{comp}} = \frac{1}{|\mathcal{B}_{\text{on}}|} \sum_{(i,j)\in\mathcal{B}_{\text{on}}} \left(\sum_{(a,b)\in\mathcal{C}} \delta_{ij}(a,b) - \sum_{(a,b)\in\mathcal{N}_{\text{mm}}} \delta_{ij}(a,b)\right)$.
    2. **Signed `GU-vs-AC` Strandedness on $\mathcal{B}_{\text{on}}$:** $T_{\text{GU-AC}} = \frac{1}{|\mathcal{B}_{\text{on}}|} \sum_{(i,j)\in\mathcal{B}_{\text{on}}} \left(\delta_{ij}(\text{G,U}) + \delta_{ij}(\text{U,G}) - \delta_{ij}(\text{A,C}) - \delta_{ij}(\text{C,A})\right)$.
    3. **On- vs. Distance-Matched Off-Anti-Diagonal Enrichment:** $T_{\text{diag}} = \frac{1}{|\mathcal{B}_{\text{on}}|} \sum_{(i,j)\in\mathcal{B}_{\text{on}}} E_{\text{comp}}(i,j) - \sum_{d=5}^{24} w_d \frac{1}{|\mathcal{B}_{\text{off}}(d)|} \sum_{(i,j)\in\mathcal{B}_{\text{off}}(d)} E_{\text{comp}}(i,j)$.
  - **Exact Permutation Null:** Two-group within-stratum (`local_GC_bin × replichore`) Westfall–Young permutation (`R = 1,000`) shuffling the `terminator` vs. `bact_k50_mask`-matched `random_intergenic` group label across all three contrasts simultaneously.
  - **Pass (Sub-gate 3A):**
    1. Sense terminators vs. matched intergenic achieve `p_adj <= 0.05` (positive direction) on all three contrasts ($T_{\text{comp}}, T_{\text{GU-AC}}, T_{\text{diag}}$);
    2. **Antisense-strand terminator windows** reverse sign on strandedness ($T_{\text{GU-AC}}^{\text{antisense}} < 0$, `p_adj <= 0.05` in negative direction; antisense is *not* required to fail `WC` complementarity since WC stems are symmetric on both strands);
    3. **Split random-intergenic negative control** (random half A vs. random half B of matched intergenic windows) fails enrichment (`p_adj > 0.05`, calibrated FWER $\le 0.05$ verified in `CP0`);
    4. Reported alongside a 1-line distinct-3-mer/dinucleotide + GC baseline.
- **Sub-gate 3B (Single Pre-Registered Perturbation `ΔTE_NusA`, `GSE154522` + `GSE67058`, *B. subtilis* Non-Vault Blocks):**
  - **Primary Outcome:** `ΔTE_NusA = TE_WT - TE_dA` derived from `GSE154522` paired `_final_coverage.bedgraph.gz` and `_final_peaks.bedgraph.gz` (`TE = 1 - cov_down / cov_up`), strictly on `DEV` blocks (`mod 5 ∈ {0, 1}`, 5-kb boundary buffers). *(No unadjusted multi-mutant shopping across `Δrho`/`ΔnusG`.)*
  - **Baseline & Residualization:** Fit an `RNAfold` MFE + U-tract length/fraction (+ 3-mer/GC) baseline predicting `ΔTE_NusA` on `DEV` blocks; run `weft continuous` on the out-of-fold baseline residuals `r_i = ΔTE_NusA - \hat{y}_{\text{MFE+U}}` using `--exclude-offsets -8,-7,-6,-5,-4,-3,-2,-1,0` (excluding the canonical U-tract so known weak-U-tract effects cannot pass) and respecting §2A.3 `N_dev` order tiering.
  - **Pass (Sub-gate 3B):** $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) interaction on the MFE+U-tract residuals in `DEV` (`mod 5 ∈ {0, 1}`) that replicates in sign on `VAL_DEV` (`mod 5 == 2` in `GSE154522` and `GSE67058_terminators.txt.gz` `mod 5 ∈ {0, 1, 2}`) AND adds strictly held-out $\Delta R^2 \ge 0.02$ on `GSE154522` `VAL_DEV` blocks.
- **Sub-gate 3C (`RNAfold` Residual Audit on Continuous `Rend-seq` TE, `GSE95211` `DEV` → `VAL_DEV`):**
  - Fit `RNAfold` MFE + U-tract (+ 3-mer/GC) baseline predicting `TE` on `DEV` (*E. coli* `GSE95211`), run `weft continuous` on out-of-fold residuals, and evaluate strictly held-out $\Delta R^2$ on `VAL_DEV` (*B. subtilis* `GSE95211`, restricted to non-vault blocks `mod 5 ∈ {0, 1, 2}`).
  - **Pass (Sub-gate 3C):** $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) residual interaction adding $\Delta R^2 \ge 0.03$ strictly held-out on `VAL_DEV` (else drop the `RNAfold` residual-audit sub-claim).
- **Hard Kill (Gate 3):** If Sub-gate 3A (positive control) fails OR both Sub-gate 3B and Sub-gate 3C fail (or are dropped at `CP0`), **KILL Gate 3**.

---

## 6. Risk Register

| Risk Area | Concrete Mitigation Planned in `CP0`–`CP1` |
|---|---|
| **Basecaller / IPD sequence-context bias** | Native-vs-WGA + `Psph ΔhsdMSR` specificity control + ONT $\cap$ PacBio missed-call replication + out-of-strain 9-mer baseline (`k12` → `Psph`/`DC3000`) |
| **Dependent rows vs. `N_dev` collapse** | Duplex collapse + ACF-driven `d_thin` selection + explicit `N_dev` order tiering (`>=2k` / `500–2k` / `<500` drop) + `CP0` real-dependence oracle-fail |
| **Bacterial CDS 3-bp periodicity & repeats** | `(CDS_frame × local_GC_bin × replichore)` stratification (defined for circular/linear/multi-chr/plasmid) + `bact_k50_mask` |
| **Missingness in PacBio `_SMRT.gff` or low variance** | Explicit `CP0` missingness audit, empirical $\sigma^2(y)$, and pre-registered `MDE_80%` abort cutoffs before `CP1` |
| **Vault leakage / training contamination** | First-line vault guard in every parser; Pillar 2A *B. subtilis* restricted to `mod 5 ∈ {0,1,2}`; `BacTermFinder` excluded from `DEV`/`VAL_DEV` |
