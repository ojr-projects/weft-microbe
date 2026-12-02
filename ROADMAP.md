# Master Roadmap & Kill-Gate Registry — `WEFT-Microbe`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Phase:** `CP0` Pre-Work Reconfiguration complete (addressing Pass 0 Steers 1–8, 10–13; Steer 9 waived by O.J.R.). Live dataset verification executed (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json`).
> - **AUDIT_DEBT:** See `AUDIT_STATE.md` (Pass 0 steers remain `OPEN` until re-verified by Claude Fable).
> - **Frozen Foundation Binary:** `${WEFT_BIN:-../WEFT/rust/target/release/weft}` (`WEFT v1.0.0`, read-only; never mutate tracked files in `../WEFT`).
> - **Shared Reference Cache:** `${WEFT_SHARED_DATA:-data/cache}` (repo-local scratch gitignored; reuse shared local genomes if `$WEFT_SHARED_DATA` is set).
> - **Standing Rule:** Zero CRISPR-Cas real-data analyses (CRISPR-spacer-derived host labels permitted per O.J.R. Pass 0 triage, though Gate 4 is removed from Stage 1). Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

### Post-Pass-0 `CP0` / `CP1` Reconfiguration Summary (2026-12-02)
1. **Stage-1 Narrowed to Two Anchored Flagship Pillars (Steers 7 & 8):** Former Gate 2 (de novo motif-calling F1 vs `Nanomotif`) and former Gate 4 (unanchored phage restriction-site avoidance) are **removed from Stage 1**. Stage 1 tests **Gate 1** (Bacterial 6mA Flanking Epistasis + `audit-caller` pivot) and **Gate 3** (Bacterial RNA 3'-End Structure + `ΔnusA`/`Δrho` perturbation + `RNAfold` residual audit).
2. **Stage-1 Calibration Compatible with Frozen `WEFT v1.0.0` (Steers 1 & 2):** Stage-1 Python extractors enforce **duplex palindrome collapse** (1 row per duplex) and **spatial thinning** (`>= L` non-overlapping and 5-kb block thinning, <= 1 site per 5-kb block) so frozen `weft v1.0.0`'s row-level within-stratum Westfall–Young permutation runs with **0 new estimators** added outside the O.J.R.-exempted Gate 3 contrasts. Every oracle-fail toggles one safeguard off in the *same* `weft` binary (`--no-center-strata`, dropped stratum column, `--factorial-pooled`, or uncollapsed/unthinned dependent rows).
3. **Bacterial Mappability Mask Defined (Steer 10):** Replace human `umap k50` with **`bact_k50_mask`** — exact 50-mer self-uniqueness across both strands of the reference assembly plus GFF exclusion of `rRNA`, `tRNA`, `tmRNA`, `IS`/transposase, prophage, and annotated `repeat_region` intervals.
4. **Live-Verified Datasets & Contradiction-Free Splits (Steers 4 & 5):** Verified via `pilot/cp0_verify_datasets.py`:
   - **Pillar 1:** `Zenodo 15165726` (6 strains: Dorado R10.4.1 WT + WGA + `Psph ΔhsdMSR` KO + paired PacBio SMRT). Split cleanly by strain: `DEV` (`Psph`, `ecoli`, `k12`) / `VAL_DEV` (`DC3000`) / `VAULT_FINAL` (`BC` *B. cereus*, `kp` *K. pneumoniae*).
   - **Pillar 2A (`Rend-seq`):** `GSE95211` (4 species in the exact same `Rend-seq` assay, 247 MB). Split cleanly by species: `DEV` (*E. coli*) / `VAL_DEV` (*B. subtilis*) / `VAULT_FINAL` (*C. vibrioides*, *V. natriegens*).
   - **Pillar 2B (`Term-seq` Perturbations):** `GSE188366` (1.7 MB, triplicate *B. subtilis* WT / `ΔnusA` / `ΔnusG` / `Δrho`) + `GSE154522` (111 MB, duplicate `WT`/`ΔnusA`/`ΔnusG`). Split by disjoint 100-kb genomic blocks with 5-kb buffer zones (`DEV` `mod 5 ∈ {0,1}`, `VAL_DEV` `mod 5 ∈ {2}`, `VAULT_FINAL` `mod 5 ∈ {3,4}`).
   - **`CP0` Null Genomes (Zero Vault Overlap):** RefSeq *S. coelicolor* (72% GC), *E. coli* MG1655 (51% GC), *B. subtilis* 168 (43.5% GC), *C. difficile* 630 (29% GC), *M. capricolum* (24% GC).
   - **Removed Erroneous/Unusable Draft Entries:** `GSE147611` (verified RNET-seq $\sigma^{70}$ pausing), *B. thetaiotaomicron* (no verified same-assay Rend-seq; removed from vault and null panel), and >100 GB raw ENA/S3 runs.
5. **Unified Gate 3 & O.J.R. Debt-Cap Exception (Steer 3):** Single window `L = 40` (`-35..+5`). O.J.R. granted a debt-cap exception covering **only** the three Gate 3 contrasts (`WC+GU` on- vs off-anti-diagonal, `GU-vs-AC` strandedness, composition-matched non-complementary contrast) and their dedicated permutation driver. Removed brittle `STREME == 0` and `WT-vs-WT == 0` pass rules; `BacTermFinder` excluded from training species (*E. coli*, *B. subtilis*).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits, Live Data Verification & Real-Genome Null-Oracle Lock
- [x] Build and run committed live dataset-verification script (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json` & `.md`) verifying URLs, biological content, file formats, byte sizes, and download throughput (Steer 5).
- [x] Reconfigure `docs/BLUEPRINT.md`, `ROADMAP.md`, `splits/SPLIT_PROTOCOL.md`, `README.md`, `AGENTS.md`, `docs/META_PLAN.md`, and `AUDIT_STATE.md` to resolve Pass 0 design steers (Steers 1–8, 10–13).
- [ ] Build read-only frozen `WEFT v1.0.0` release binary (without mutating tracked files in `../WEFT`) and record exact commit hash (`587df09`).
- [ ] Download minimal `CP0` RefSeq null genomes + Pillar 1/2 `DEV`+`VAL_DEV` manifests (keeping `VAULT_FINAL` files untouched/unparsed; first-line vault guard in every parser).
- [ ] Implement & verify `bact_k50_mask` (50-mer self-uniqueness + GFF repeat/rRNA/tRNA/IS/prophage mask), duplex palindrome collapse, and 5-kb block thinning in Stage-1 Python extractor.
- [ ] Populate exact post-filter $N$, empirical per-site variance $\sigma^2(y)$, analytical/simulated `MDE_80%`, and SHA256 hashes in `splits/SPLIT_PROTOCOL.md` (separate rows for Pillar 1, Pillar 2A, and Pillar 2B) **before inspecting positive discovery statistics**.
- [ ] Build & run the **real-genome exchangeable null panel + oracle-fail tests** across all 5 RefSeq null genomes (24%–72% GC; zero vault overlap) in **every mode used by Stage-1 gates** (`continuous`, `discrete`, `factorial` if used, plus the Gate 3 permutation driver) on deployment-shaped motif-anchored and 3'-end-like units across `N ∈ {25, 50, 100, 500, 2000}` (and up to achievable `N_blocks` under 5-kb thinning):
  - **Passing arm:** Duplex-collapsed, `bact_k50_mask`-filtered, spatially thinned, `(CDS_frame × local_GC_bin × replichore)`-stratified rows MUST hold empirical **FWER $\le 0.05$** across all GC extremes and tested `N`.
  - **Oracle-fail arms (same `weft` binary, one safeguard switched off):** Dropped strata (under CDS/GC imbalance), `--no-center-strata` (under stratum shift), and uncollapsed palindromes / overlapping windows MUST inflate FWER well above `0.05`.
- [ ] Verify trivial baselines (9-mer lookup/ridge baseline for Gate 1B; 1-line distinct-3-mer/dinucleotide + GC baseline and `RNAfold` MFE + U-tract baseline for Gate 3) and comparator positive controls (`docs/DEV_INSIGHTS.md` §3.5).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, update `AUDIT_STATE.md`, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. triage before touching real positive discovery outputs.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only; `VAL_DEV` Used Strictly for Pre-Registered Out-of-Species `R²` / Sign Replication Checks)
- [ ] Execute the two Stage-1 smoke gates using **Frozen `WEFT v1.0.0` binary + Stage-1 Python extractors + O.J.R.-exempted Gate 3 permutation driver (ZERO Rust forks in Stage 1)**:
  1. **Gate 1 (6mA Flanking Epistasis vs. `audit-caller` — Zenodo `15165726`):**
     - **Arm 1A (`weft continuous` on `y_diff = %mod_WT - %mod_WGA`, `y_ko = %mod_WT - %mod_ΔhsdMSR`, and PacBio SMRT):** Pass requires $\ge 3$ flanking interaction offsets (`p_adj <= 0.05` on Dorado `y_diff`) replicating in sign on PacBio SMRT (cross-platform effect-vector Pearson $r > 0.5$, nominal $p \le 0.01$ on PacBio) AND attenuating $> 80\%$ in $|\hat{\beta}|$ (or `p_adj > 0.05`) in `Psph ΔhsdMSR - WGA`.
     - **Arm 1B (`audit-caller` Pivot — `weft continuous` on 9-mer-residualized WGA):** If Arm 1A fails, pass requires $\ge 2$ FWER-calibrated (`p_adj <= 0.05`) non-local/higher-order WGA residual interactions on `DEV` (`Psph` + `ecoli`) replicating in sign on `VAL_DEV` (`DC3000`) AND adding $\Delta R^2 \ge 0.01$ over the 9-mer lookup baseline on `VAL_DEV`. If both Arms 1A and 1B fail, **KILL Gate 1**.
  2. **Gate 3 (Bacterial RNA 3'-End Structure, Perturbation & `RNAfold` Audit — `GSE95211` + `GSE188366`, unified `L = 40`, `-35..+5`):**
     - **Sub-gate 3A (Positive Control — `GSE95211` *E. coli* `DEV`):** Calibrated on- vs distance-matched off-anti-diagonal enrichment of `WC+GU` over composition-matched non-complementary pairs at the same offsets (`p_adj <= 0.05`), `GU > AC` RNA-strandedness (`p_adj <= 0.05`), antisense & matched random-intergenic negative controls failing (`p_adj > 0.05` or $< 20\%$ of sense effect), reported alongside 1-line 3-mer/dinucleotide + GC baseline.
     - **Sub-gate 3B (`WT vs ΔnusA` / `Δrho` Perturbation — `GSE188366` *B. subtilis* `DEV` Blocks):** `weft continuous` on $\Delta\text{TE}$ recovers $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) flanking interaction.
     - **Sub-gate 3C (`RNAfold` Residual Audit — `GSE95211` `DEV` → `VAL_DEV`):** `weft continuous` on out-of-fold `RNAfold` MFE + U-tract residuals recovers $\ge 1$ FWER-calibrated (`p_adj <= 0.05`) interaction adding $\Delta R^2 \ge 0.03$ strictly held-out on `VAL_DEV` (*B. subtilis*) (else drop `RNAfold` sub-claim).
     - If Sub-gate 3A fails OR both 3B and 3C fail, **KILL Gate 3**.
- [ ] Evaluate every pre-registered gate criterion honestly (zero moving goalposts; zero vs-background rescue of null within-study contrasts).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO / PIVOT:* Unlock Stage 2 below for surviving pillar(s) only.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine strictly for surviving pillar(s) in shared `weft-core` (`--rc-sym` duplex palindrome collapse, `--block-col` circular-chromosome perms, `L <= 128` if justified by `CP1`, structural anti-diagonal/clique post-processor).
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; verify zero hard-coded branches and purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL` (Pillar 1: *B. cereus* + *K. pneumoniae*; Pillar 2A: *C. vibrioides* + *V. natriegens*; Pillar 2B: *B. subtilis* blocks `mod 5 ∈ {3,4}`).
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_microbe_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_microbe_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md` (`CP0` ready).
- **2026-12-01 (Post-Chimera Update):** Added 6 universal `META_PLAN.md` §3.7 safeguards (`CP0` `N`/`MDE_80%`, mappability/repeat/3-mer baselines, anti-saturation geometric gate, live download check, first-line vault guard).
- **2026-12-02 (Pass-0 Reconfiguration):** Executed `pilot/cp0_verify_datasets.py`; dropped Gates 2 & 4 from Stage 1 (Steers 7–8); aligned `CP0` null panel and oracle-fails to frozen `WEFT v1.0.0` with duplex collapse + 5-kb block thinning (Steers 1–2); defined `bact_k50_mask` (Steer 10); unified Gate 3 (`L=40`, O.J.R. debt-cap exception, Steer 3) and falsifiable Gate 1 (`weft continuous` + KO/PacBio + 9-mer baseline, Steer 6); resolved split/vault contradictions with live-verified datasets (Steers 4–5); updated paths/housekeeping (Steers 11–13).
