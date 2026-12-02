# Adventure 06 — `WEFT-Microbe`: Bacterial Methylation Flanking Epistasis, Basecaller Auditing & Bacterial RNA 3'-End Structure

> **Origin:** Comsequent's strongest anchored real-data regime (`docs/DEV_INSIGHTS.md` §0: bacterial methylation) + Oliver's microbiome research domain.
> **Scope (Post-Pass-0 Reconfiguration, 2026-12-02):** Stage 1 focuses strictly on **two anchored pillars** — **Pillar 1 (Bacterial 6mA Flanking Epistasis & Basecaller Auditing)** and **Pillar 2 (Bacterial RNA 3'-End Structure, Factor Perturbation & Terminator Model Auditing)**. De novo motif-calling F1 benchmarking (former Gate 2) and unanchored phage restriction-site avoidance (former Gate 4) have been **removed from Stage 1** following Pass 0 audit steers (Steers 7–8).
> **Standing Constraint:** **ZERO CRISPR-Cas real-data analyses** (no Cas9/Cas13/PAM/editing mechanics). *(Per O.J.R. Pass 0 triage, if any future post-Stage-1 work uses host labels derived from CRISPR spacer matches, that does not breach this rule.)*

---

## 1. Competitive Landscape & Hypotheses (Untested Pre-`CP1`)

### A. Where Existing Tools Already Perform Well (Out of Scope)
- **De novo consensus methylation motif calling in ONT/PacBio:** **`Nanomotif`**, **`MicrobeMod`**, **`modkit motif search`**, **`MultiMotifMaker`**. We do **not** compete on de novo motif-calling F1 (former Gate 2 deleted); `weft-microbe` sits *downstream* of per-site basecaller/kinetics calls on already-known or pre-called motifs.
- **Unanchored bacterial TF PWM discovery:** `STREME`/`MEME` (`DEV_INSIGHTS.md` §0 & §8.1).
- **Single-sequence MFE terminator folding / classification:** `RNAfold`/`Infernal`/`BacTermFinder` — our goal is to **audit their residuals** on quantitative termination efficiency (`TE`), not to replace them.

### B. The Primary Confounder in Pillar 1 — Basecaller & Kinetics Sequence-Context Bias
> **Sequence-Context Measurement Confound:** Both ONT Dorado (pore k-mer context) and PacBio SMRT kinetics (IPD context) exhibit strong flanking sequence bias. Naive `weft continuous` on raw native `%mod` around a methylation motif cannot distinguish biological flanking modulation from basecaller/kinetics artifacts.

**Planned Stage-1 Controls (to be empirically tested at `CP1`):**
1. **Native-vs-WGA Continuous Contrast (`y_diff = %mod_WT - %mod_WGA`):** Controls context-dependent false positives on unmethylated (WGA) DNA. Because WGA is ~0% methylated, `y_diff` alone does **not** control context-dependent missed calls (false negatives) at truly methylated sites.
2. **Missed-Call Controls (Isogenic MTase Knockout + Cross-Platform Replication):**
   - **Isogenic Type I MTase Knockout (`Psph ΔhsdMSR` vs WT in Zenodo `15165726`):** Tests whether flanking effects disappear when the cognate methyltransferase is deleted in native DNA.
   - **Cross-Platform Sign & Effect Replication (ONT R10.4.1 Dorado $\cap$ PacBio SMRT):** Pore ionic current and polymerase IPD kinetics have distinct physical error mechanisms; flanking effects replicating in sign and magnitude across both platforms on the same strain provide independent evidence against single-platform artifacts.
3. **Fallback / Pivot Hypothesis (`weft-microbe audit-caller`):** Running `weft continuous` on WGA (0% methylated) basecalls **after residualizing a 9-mer lookup/ridge baseline** tests whether FWER-calibrated higher-order or non-local basecaller error interactions exist beyond local pore k-mer tables. This pivot has its own pre-registered baseline and hard kill criterion (§5).

### C. Planned Hypotheses in Pillar 2 (Bacterial RNA 3'-End Structure & Termination)
1. **Positive Control — Anchored RNA Hairpin Geometry (`Rend-seq`, `GSE95211`):** Anchored at exact 3'-OH termination sites (`L = 40`, `-35..+5`), known Rho-independent terminator stems should produce complementary (`WC+GU`) anti-diagonal enrichment over composition-matched non-complementary pairs at the same offsets, with RNA-strandedness (`GU > AC`) asymmetry, while antisense-strand and matched random-intergenic negative controls should fail. *(Note: recovering known terminator hairpins is a positive control validating the anchored structural readout, not a novel biological discovery.)*
2. **Causal Factor Perturbation (`Term-seq`, `GSE188366` / `GSE154522`):** Testing `weft continuous` on per-terminator $\Delta\text{TE} = \text{TE}_{\text{WT}} - \text{TE}_{\Delta\text{nusA}}$ (and $\text{TE}_{\text{WT}} - \text{TE}_{\Delta\text{rho}}$ / $\text{TE}_{\Delta\text{nusG}}$) to identify higher-order flanking sequence interactions mediating factor-dependent termination.
3. **Quantitative `RNAfold` Residual Audit (`Rend-seq`, `GSE95211`):** Fitting a pre-registered `RNAfold` MFE + U-tract baseline predicting continuous `TE` on `DEV` (*E. coli*), running `weft continuous` on out-of-fold residuals, and testing whether discovered interactions improve strictly held-out $R^2$ on `VAL_DEV` (*B. subtilis*). *(Because `BacTermFinder` was trained on 22 bacterial species including *E. coli* and *B. subtilis*, it is excluded from `DEV`/`VAL_DEV` auditing; any future `BacTermFinder` audit is restricted to species verified outside its training set.)*

---

## 2. Stage-1 vs. Stage-2 Engine Boundaries (Aligned with `ROADMAP.md`)

### A. Stage 1 (`CP0`–`CP1`): Frozen `WEFT v1.0.0` Binary + Python Extractors (Zero Rust Forks)
- **Frozen Binary:** Unmodified `WEFT v1.0.0` (`$WEFT_BIN`, default `../WEFT/rust/target/release/weft`), supporting `discrete`, `factorial`, and `continuous` modes with `L <= 64` and row-level within-stratum Westfall–Young max-$T$ permutation.
- **Mandatory Stage-1 Python Pre-Processing (Required for Valid Calibration under `v1.0.0`):**
  1. **Duplex Palindrome Collapse:** Collapse palindromic sites (e.g., `GATC`) to **one row per duplex** (canonical `+` orientation) before calling `weft` — preventing duplicated `+`/`-` strand rows from breaking permutation independence.
  2. **Spatial Thinning:** Enforce non-overlapping windows (`>= L`) and, for spatial-autocorrelation control under row-level permutation, deterministic **5-kb block thinning** (at most 1 site per 5-kb genomic block) in the calibrated arm, with an explicit `CP0` oracle-fail proving unthinned/duplicated rows inflate FWER.
  3. **Bacterial Mappability & Repeat Mask (`bact_k50_mask`):** Replace human `umap k50` with exact **50-mer self-uniqueness across both strands** of the reference assembly plus GFF exclusion of `rRNA`, `tRNA`, `tmRNA`, `IS`/transposase, prophage, and annotated `repeat_region` intervals.
  4. **Bacterial CDS-Frame Stratification:** Stratify sites by `(CDS_frame ∈ {0,1,2,intergenic} × local_GC_bin × replichore)` (staying well within `weft`'s stratum limits).
  5. **Gate 3 Structural Contrasts & Permutation Driver (O.J.R. Debt-Cap Exception, Pass 0 Steer 3):** Python post-processor + calibrated permutation driver computing the three Gate 3 contrasts (`WC+GU` on- vs off-anti-diagonal, `GU-vs-AC` strandedness, and composition-matched non-complementary contrast) within `L = 40` (`-35..+5`).

### B. Stage 2 (`CP2+`, Strictly Gated on `CP1` Go/Pivot Sign-Off)
Only if one or more Stage-1 gates clear `CP1` audit will Stage-2 Rust extensions be built (in shared `weft-core`, never forked during Stage 1):
1. `L <= 128` packing (`[u64; 4]`) + banded order-3 (if longer riboswitch/upstream A-tract windows are justified by `CP1`).
2. Native duplex palindrome collapse (`--rc-sym`) and paired hemimethylation contrast (`y_+ - y_-`).
3. Native spatial-block / circular-genome permutation (`--block-col`) so dense within-block sites can be retained without thinning.
4. Structural graph post-processor for anti-diagonal stem and bipartite clique decomposition.

---

## 3. Live-Verified Public Datasets (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json`)

Every accession, file format, size, and download throughput below was live-verified on `2026-12-02` by `pilot/cp0_verify_datasets.py` (replacing unverified/erroneous accessions from the initial draft, such as `GSE147611`, which verified as *E. coli* RNET-seq $\sigma^{70}$ pausing, and >100 GB raw ENA/S3 read archives):

1. **Pillar 1 Primary — Bacterial 6mA Multi-Platform Benchmark (`Zenodo 15165726`, DOI `10.5281/zenodo.15165726`, BioProject `PRJNA1119015`, *Nat Commun* 2025):**
   - **Verified Contents:** 64 files (21.9 GB total across all callers; selective Stage-1 Dorado `.bed` + PacBio SMRT `.gff` subset is **~3.4 GB** total at **1.19 MB/s** measured throughput).
   - **Strains & Controls:**
     - `Psph` (*P. syringae* pv. *phaseolicola* 1448A): Dorado WT (251 MB), Dorado WGA (253 MB), Dorado `ΔhsdMSR` Type I KO (247 MB), PacBio SMRT WT (228 MB), PacBio SMRT WGA (282 MB), PacBio SMRT `ΔhsdMSR` (225 MB).
     - `ecoli` (*E. coli* 980-2) & `k12` (*E. coli* K-12): Dorado WT (297 MB / 152 MB), Dorado WGA (285 MB / 159 MB), PacBio SMRT WT (269 MB).
     - `DC3000` (*P. syringae* pv. *tomato* DC3000): Dorado WT (221 MB), Dorado WGA (221 MB), PacBio SMRT WT (167 MB).
     - `BC` (*Bacillus cereus*): Dorado WT (292 MB), Dorado WGA (288 MB), PacBio SMRT WT (185 MB). *(Assigned to `VAULT_FINAL`.)*
     - `kp` (*Klebsiella pneumoniae*): Dorado WT (246 MB), Dorado WGA (236 MB), PacBio SMRT WT (300 MB). *(Assigned to `VAULT_FINAL`.)*
2. **Pillar 1 Secondary Reference (Optional Post-CP1) — `Nanomotif` Assemblies/Outputs (`Zenodo 10964193`, DOI `10.5281/zenodo.10964193`):**
   - **Verified Contents:** 8 zip archives (541.8 MB total, 1.23 MB/s measured), including `e_coli_K12.zip` (1.8 MB), `zymoHMW.zip` (13.4 MB), and metagenome bins. Not required for Stage-1 Gate 1.
3. **Pillar 2A — Cross-Species `Rend-seq` Atlas (`GEO GSE95211`, Lalanne et al., *Cell* 2018):**
   - **Verified Contents:** `GSE95211_RAW.tar` (247 MB, 0.79 MB/s measured), 21 samples spanning **4 bacterial species in the same `Rend-seq` assay**:
     - *E. coli* K-12 MG1655 (`GSM2500131` WT, `GSM2971252` 5'-exo, RNase mutants) — `DEV`.
     - *B. subtilis* 168 (`GSM2500127`–`GSM2500130` WT, `GSM2500132` `rho`, RNase mutants) — `VAL_DEV`.
     - *Caulobacter vibrioides* (`GSM2971251` WT) & *Vibrio natriegens* (`GSM2971249` WT) — **`VAULT_FINAL`** (same assay, strictly sealed until `CP3` clears).
4. **Pillar 2B — *B. subtilis* Factor-Perturbation `Term-seq` (`GEO GSE188366` + `GEO GSE154522`, Mandell/Babitzke lab):**
   - **Verified Contents:**
     - `GSE188366`: `GSE188366_RAW.tar` (**1.7 MB**, 0.34 MB/s measured), 32 *B. subtilis* Term-seq samples: triplicate WT, `ΔnusA` (`dA`), `ΔnusG` (`dG`), `Δrho` (`dR`), and combinatorial mutants.
     - `GSE154522`: `GSE154522_RAW.tar` (**111 MB**, 0.74 MB/s measured), 8 *B. subtilis* Term-seq samples: duplicate WT, `dA`, `dG`, `dAdG` (internal replication cohort on `DEV`/`VAL_DEV` blocks only).
   - **Auxiliary Verification Checked:** `GSE109766` (*E. coli* WT Term-seq, 1.0 MB, 0.82 MB/s) and `GSE67058` (*B. subtilis* `Plus_NusA`/`No_NusA`, 63 KB terminator table) also verified live.
5. **`CP0` Null-Panel Reference Genomes (NCBI RefSeq FTP, Live-Verified, Disjoint from `VAULT_FINAL`):**
   - *Streptomyces coelicolor* A3(2) (`GCF_000203835.1`, ~72% GC, 2.42 MB FASTA)
   - *Escherichia coli* K-12 MG1655 (`GCF_000005845.2`, ~51% GC, 1.32 MB FASTA)
   - *Bacillus subtilis* 168 (`GCF_000009045.1`, ~43.5% GC, 1.19 MB FASTA)
   - *Clostridioides difficile* 630 (`GCF_000009205.2`, ~29% GC, 1.16 MB FASTA)
   - *Mycoplasma capricolum* ATCC 27343 (`GCF_000012765.1`, ~24% GC, 0.26 MB FASTA)

---

## 4. Target Deliverables (Strictly Conditional on Surviving `CP1`–`CP4`)

1. **If Pillar 1 (Arm 1A or 1B) and/or Pillar 2 Clear `CP1`–`CP4`:**
   - **Technical Report (`paper/weft_microbe_technical_report.pdf`):** Calibrated null/power certificates, `DEV`/`VAL_DEV` analyses, and single-shot `VAULT_FINAL` confirmation across passing pillars.
   - **Development & Process Report (`paper/weft_microbe_process_report.pdf`):** Transparent record of all Neon ↔ Fable audit passes (`Pass 0`–`CP4`).
   - **Interactive Showcase Site (`explainer/index.html`):** Real data-backed figures and final equation-to-code audit.
2. **If Falsified at `CP1`:** Clean 1-page `KILL_REPORT.md` documenting exact gate outcomes and stopping without Stage-2 Rust engineering.

---

## 5. Pre-Registered Stage-1 Gates (`CP0` & `CP1`, Synchronized with `ROADMAP.md`)

- **Checkpoint `CP0` (Real Bacterial Null Panel + Oracle-Fail Lock + Post-Filter Power Pre-Check):**
  - Run frozen `weft v1.0.0` across the 5 RefSeq null genomes (24%–72% GC; zero overlap with `VAULT_FINAL`) in **every mode used by Stage-1 gates (`continuous`, `discrete`, plus `factorial` if used, and the Gate 3 permutation driver)** on deployment-shaped motif-anchored and 3'-end-like units across `N ∈ {25, 50, 100, 500, 2000}` (and up to maximum achievable `N_blocks` under 5-kb block thinning).
  - **Passing arm:** Duplex-collapsed, `bact_k50_mask`-filtered, spatially thinned, `(CDS_frame × local_GC_bin × replichore)`-stratified rows MUST hold empirical **FWER $\le 0.05$** across all GC extremes and tested `N`.
  - **Oracle-fail arms (same `weft` binary, one safeguard disabled):** Dropping the stratum column (under CDS/GC imbalance), passing `--no-center-strata` (in `continuous` mode under stratum shift), or leaving duplicated `+`/`-` palindromic rows / overlapping windows unthinned MUST inflate FWER well above `0.05` (`> 0.50` under strong confound).
  - **Power & Variance Pre-Check:** Compute exact post-filter $N_{\text{dev}}$, empirical per-site variance $\sigma^2(y)$ (for Gate 1 `%mod` and Gate 3 `TE`), and analytical/simulated `MDE_80%` before entering `CP1`.

- **Checkpoint `CP1` (Two Stage-1 Smoke Gates on `DEV` Split Only, Frozen `weft v1.0.0`):**
  1. **Gate 1 (Bacterial 6mA Flanking Epistasis vs. `audit-caller` — Zenodo `15165726` `DEV`):**
     - **Arm 1A (Biological Flanking Epistasis, `weft continuous`):** On duplex-collapsed, `bact_k50_mask`-filtered, spatially thinned motif anchors in `Psph` (Type I motif) and `ecoli` (`GATC`), run `weft continuous` on `y_diff = %mod_WT - %mod_WGA` (Dorado R10.4.1), `y_ko = %mod_WT - %mod_ΔhsdMSR` (`Psph` knockout), and paired PacBio SMRT IPD/fraction.
       - **Pass (Arm 1A):** $\ge 3$ distinct flanking order-1/2/3 interaction offsets with `p_adj <= 0.05` on Dorado `y_diff` that replicate in sign on PacBio SMRT (with cross-platform Pearson $r > 0.5$ across the tested flanking interaction effect vector $\hat{\beta}$ and at least nominal `p <= 0.01` on PacBio) AND attenuate by $> 80\%$ in $|\hat{\beta}|$ (or `p_adj > 0.05`) in `Psph ΔhsdMSR - WGA`.
       - **Pivot Trigger:** If Arm 1A fails (`< 3` cross-platform replicated flanking hits, or $> 90\%$ of raw Dorado WT flanking variance $\sum \hat{\beta}^2$ fails to survive `y_diff` / PacBio replication), KILL biological MTase-flank claims and evaluate **Arm 1B (`audit-caller`)**.
     - **Arm 1B (`audit-caller`, `weft continuous` on 9-mer-Residualized WGA Calls):** Fit an out-of-fold **9-mer lookup / ridge baseline** (`[-4..+4]` pore window + 3-mer/GC baseline) predicting `%mod_WGA`, then run `weft continuous` on the WGA residuals `r_i = %mod_WGA - \hat{y}_{\text{9mer}}`.
       - **Pass (Arm 1B):** $\ge 2$ FWER-calibrated (`p_adj <= 0.05`) non-local/higher-order residual interactions on `DEV` (`Psph` + `ecoli` WGA) that replicate in sign on `VAL_DEV` (`DC3000` WGA) AND improve held-out WGA prediction $R^2$ by **$\Delta R^2 \ge 0.01$** over the 9-mer baseline.
       - **Hard Kill (Gate 1):** If **both** Arm 1A and Arm 1B fail, **KILL Gate 1**.
  2. **Gate 3 (Bacterial RNA 3'-End Structure, `ΔnusA`/`Δrho` Perturbation & `RNAfold` Residual Audit — `GSE95211` + `GSE188366` `DEV`):**
     - **Unified Window:** `L = 40` (`-35..+5` relative to 3'-OH anchor) after `bact_k50_mask` and spatial thinning.
     - **Sub-gate 3A (Positive Control — Calibrated Hairpin Geometry on `GSE95211` *E. coli* `DEV`):** Using the dedicated permutation-calibrated Gate 3 driver (O.J.R. debt-cap exception), require: (i) statistically significant (`p_adj <= 0.05`) **on-anti-diagonal vs. distance-matched off-anti-diagonal enrichment of complementary (`WC+GU`) over composition-matched non-complementary pairs at the same offsets**; (ii) significant RNA-strandedness asymmetry (`GU > AC`, `p_adj <= 0.05`); (iii) **antisense-strand** and **mappability/repeat-matched random intergenic** negative controls fail enrichment (`p_adj > 0.05` or effect $< 20\%$ of sense); and (iv) report alongside a 1-line distinct-3-mer/dinucleotide + GC baseline.
     - **Sub-gate 3B (Causal Factor Perturbation on `GSE188366` *B. subtilis* `DEV` Blocks):** `weft continuous` on $\Delta\text{TE} = \text{TE}_{\text{WT}} - \text{TE}_{\Delta\text{nusA}}$ (and $\Delta\text{rho}$ / $\Delta\text{nusG}$) recovers $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) flanking interaction (calibrated FWER verified on WT-replicate null in `CP0`, without requiring an ad-hoc `0 hits` pass rule).
     - **Sub-gate 3C (`RNAfold` Residual Audit on Continuous `Rend-seq` TE):** Fit `RNAfold` MFE + U-tract (+ 3-mer/GC) baseline on `DEV` (*E. coli* `GSE95211`), run `weft continuous` on out-of-fold residuals, and evaluate held-out gain on `VAL_DEV` (*B. subtilis* `GSE95211`). **Pass (Sub-gate 3C):** $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) residual interaction adding **$\Delta R^2 \ge 0.03$** strictly held-out on `VAL_DEV` (else drop the `RNAfold` residual-audit sub-claim).
     - **Hard Kill (Gate 3):** If Sub-gate 3A (positive control) fails calibration/negative controls, OR both Sub-gate 3B and Sub-gate 3C fail to find calibrated signal beyond baselines, **KILL Gate 3**.

---

## 6. Risk Register (Replacing Ungrounded Pre-Data Scores)

| Risk Area | Concrete Mitigation Planned in `CP0`–`CP1` |
|---|---|
| **Basecaller / IPD sequence-context bias** | Native-vs-WGA subtraction + isogenic `Psph ΔhsdMSR` KO + ONT $\cap$ PacBio orthogonal replication + 9-mer baseline for `audit-caller` |
| **Dependent rows (palindromes + clustering)** | Stage-1 duplex collapse + 5-kb block thinning + `CP0` oracle-fail verification |
| **Bacterial CDS 3-bp periodicity & repeats** | `(CDS_frame × local_GC_bin × replichore)` stratification + `bact_k50_mask` (50-mer self-uniqueness + GFF repeat masking) |
| **Low per-site variance / power collapse** | Mandatory `CP0` post-filter $N_{\text{dev}}$, empirical $\sigma^2(y)$, and `MDE_80%` before running `CP1` discovery |
| **Vault leakage / training-set contamination** | Strict species/block vault exclusion as line 1 of every parser; `BacTermFinder` excluded from training species (*E. coli*, *B. subtilis*) |
