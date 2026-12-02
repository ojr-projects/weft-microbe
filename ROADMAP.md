# Master Roadmap & Kill-Gate Registry — `WEFT-Microbe`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Phase:** **`ARCHIVED — CLOSED AT CP1`** (Pass 3 `CP1` audit completed @ `34cff21`, `docs/audit/AUDIT_LOG.md`; O.J.R. elected clean closure via [`KILL_REPORT.md`](KILL_REPORT.md) with zero Stage-2 Rust engineering and `VAULT_FINAL` permanently sealed).
> - **AUDIT_DEBT:** See `AUDIT_STATE.md` (`CLOSED / ARCHIVED AT CP1`; Pass 3 Steers 19–24 reflected in `KILL_REPORT.md` and handoff/roadmap updates).
> - **Frozen Foundation Binary:** `${WEFT_BIN:-data/weft_target/release/weft}` (compiled `--locked` from read-only `../WEFT/rust` @ `587df09`; never mutate tracked files in `../WEFT`).
> - **Shared Reference Cache:** `${WEFT_SHARED_DATA:-data/cache}` (repo-local scratch gitignored).
> - **Standing Rule:** Zero CRISPR-Cas real-data analyses (CRISPR-spacer host labels permitted per O.J.R., though Gate 4 is removed). Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

### Post-Pass-1 Reconfiguration Summary (2026-12-02)
1. **Closed in Pass 1 (`VERIFIED_CLOSED` @ `49efa3c`):** Former Gates 2 & 4 removed (Steers 7–8); wording tightened (Steer 11); stage boundaries aligned (Steer 12); paths/housekeeping fixed (Steer 13).
2. **ACF-Driven Thinning & `N_dev` Tiering (Steer 14):** Replaced arbitrary 5-kb thinning cap with a pre-registered empirical ACF rule (`d_thin` = smallest lag `d ∈ {L, 100, 250, 500, 1000, 2500, 5000}` bp with `|ACF(d)| < 0.05` and `CP0` null `FWER <= 0.05`) plus explicit `N_dev` scan tiering (`>= 2,000` order-2; `500–1,999` order-1 + 1-df contrasts only; `< 500` drop arm).
3. **Gate 3A Exact Math, Null & Antisense Fix (Steer 3):** Unified window `L = 40` (`[-35, +4]` inclusive, `0` = 3'-OH). Defined exact formulas for all 3 O.J.R.-exempted contrasts ($T_{\text{comp}}$, $T_{\text{GU-AC}}$, $T_{\text{diag}}$) on $\mathcal{B}_{\text{on}}$ vs. span-matched $\mathcal{B}_{\text{off}}$ under a two-group within-stratum (`GC_bin × replichore`) permutation of terminators vs. `bact_k50_mask`-matched random intergenic windows. Antisense tests **`GU-vs-AC` sign reversal (`< 0`) only**; split random-intergenic tests enrichment null.
4. **Pillar 2A/2B Vault Disjointness & Sub-gate 3B Re-Spec (Steers 4 & 15):**
   - Pillar 2A *B. subtilis* `VAL_DEV` restricted to blocks `mod 5 ∈ {0, 1, 2}` (5-kb boundary buffers) so Pillar 2B's `VAULT_FINAL` blocks (`mod 5 ∈ {3, 4}`) are never touched by Pillar 2A.
   - Dropped `GSE188366` (no coverage). Sub-gate 3B uses **`GSE154522`** (`_final_coverage.bedgraph.gz` + `_final_peaks.bedgraph.gz`) on **one primary perturbation (`ΔTE_NusA = TE_WT - TE_dA`)**, residualized against `RNAfold` MFE + U-tract (`--exclude-offsets -8..0`), with published `GSE67058_terminators.txt.gz` (`Δ%T`) as independent replication on non-vault blocks.
5. **Pillar 1 File-Header Verification & Gate 1 Tightening (Steers 5 & 6):**
   - Extended `pilot/cp0_verify_datasets.py` checked `DEV`/`VAL_DEV` headers, column counts, contigs, and programmatic subset totals (`DEV_Psph_k12` = 1,800.24 MB; `VAL_DEV_DC3000` = 610.73 MB; `VAULT_FINAL_BC_kp` = 1,561.36 MB; vault never opened).
   - Dropped `ecoli` 980-2 (private pilon contig, no public FASTA); removed unverified `R10.4.1` / journal claims (recording verified `Dorado 0.5.0` and `PRJNA1119015` from companion repo README).
   - Reclassified `Psph ΔhsdMSR` KO as a **specificity/false-positive control** (PacBio replication is the sole missed-call control); specified Arm 1A per-strain rules (`Psph` primary; `k12` excluded from 1A replication) and Arm 1B (`k12` WGA fits 9-mer baseline on all unthinned A-sites; `Psph`/`DC3000` thinned WGA tested with `--drop-center --matched-offsets -4,-3,-2,-1,1,2,3,4`); added `CP0` `MDE_80%` abort cutoffs.
6. **Bacterial Mask & Replichore Rule (Steer 10):** Dropped unannotated "prophages" from `bact_k50_mask` (50-mer self-uniqueness + GFF `rRNA`/`tRNA`/`tmRNA`/`mobile_element`/`repeat_region`/`transposase`/`IS`) and specified deterministic `replichore` rules for circular, linear (*S. coelicolor*), multi-chromosome (*V. natriegens*), and plasmid replicons.

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, Live Verification, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [x] Build and run committed live dataset-verification script (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.{json,md}`) verifying URLs, `DEV`/`VAL_DEV` file headers/contigs, programmatic subset totals, companion repos, and throughput (Steer 5).
- [x] Apply Pass 0 + Pass 1 document fixes across `docs/BLUEPRINT.md`, `ROADMAP.md`, `splits/SPLIT_PROTOCOL.md`, `README.md`, `AGENTS.md`, `docs/META_PLAN.md`, and `AUDIT_STATE.md`.
- [x] Compile read-only frozen `WEFT v1.0.0` release binary (`--locked` from `../WEFT/rust` @ `587df09` into gitignored `data/weft_target/release/weft`).
- [x] Download `CP0` RefSeq null genomes + `DEV`/`VAL_DEV` datasets (`VAULT_FINAL` Pillar 1 files never downloaded or opened; `GSE95211_RAW.tar` contains the 24 vault-species WIG files which were never extracted or opened; first-line vault guard in every parser) — `pilot/cp0_fetch_data.py` → `results/cp0_fetch_manifest.json` (Zenodo MD5 re-checked; extracted vault-named files present: none).
- [x] Implement & verify `bact_k50_mask`, deterministic `replichore` assignment, duplex palindrome collapse, empirical ACF-based `d_thin` selection, and the O.J.R.-exempted Gate 3A permutation driver — implemented in `pilot/bact_prep.py` and `pilot/gate3a_driver.py` (earlier names `pilot/cp0_extract_and_mask.py` / `pilot/cp0_gate3a_driver.py` were never created); verified by `pilot/cp0_verify_prep.py` → `results/cp0_prep_checks.{json,md}`. `d_thin` selection and duplex collapse run in `pilot/cp0_splits_and_power.py`.
- [x] Populate exact post-filter $N$, empirical $\sigma^2(y)$, PacBio `_SMRT.gff` missingness rate, analytical/simulated `MDE_80%`, `d_thin`, and SHA256 hashes in `splits/SPLIT_PROTOCOL.md` (applying `N_dev < 500` and `MDE_80%` abort rules before `CP1`) — `pilot/cp0_splits_and_power.py` → `results/cp0_splits_and_power.{json,md}` + `splits/*_manifest.tsv` + `splits/SHA256SUMS.txt`; table written by `pilot/cp0_write_registry.py`. **Abort rule triggered for Sub-gate 3B** (Pillar 2B): the ACF rule has no solution in the lag grid and thinned `N_dev < 500`; the arm is dropped before `CP1`. MDE is analytical only (no simulation).
- [x] Run the **real-genome exchangeable null panel + oracle-fail tests** — `pilot/cp0_null_panel.py --part {genomes,oracles,realnull}` → `results/cp0_null_panel.{json,md}` (400 reps per cell/arm). Passing arm holds per-order FWER in all 129 cells. **Not every oracle-fail arm fails:** `--no-center-strata` and shifted overlapping windows do not inflate, and neither do the unthinned real-outcome dependence oracles; see `docs/audit/HANDOFF_CP0.md`. Original item text: across all 5 RefSeq null genomes (24%–72% GC; zero vault overlap) in **every mode used by Stage-1 gates** (`continuous`, `discrete`, and Gate 3A permutation driver) on deployment-shaped units across `N ∈ {25, 50, 100, 500, 2000}`:
  - **Passing arm:** Duplex-collapsed, `bact_k50_mask`-filtered, `d_thin`-thinned, `(CDS_frame × local_GC_bin × replichore)`-stratified rows MUST hold empirical **FWER $\le 0.05$**.
  - **Oracle-fail arms (same `weft` binary, one safeguard toggled off; exact planted imbalance reported):** Dropped strata, `--no-center-strata`, and **duplicated duplexes (values assigned per duplex then duplicated onto both strands) / overlapping windows** MUST inflate FWER.
- [x] Verify trivial baselines (9-mer empirical-Bayes lookup on `k12` WGA; 1-line 3-mer/dinucleotide + GC baseline; `RNAfold` MFE + U-tract baseline) and comparator sanity checks (`docs/DEV_INSIGHTS.md` §3.5) — `pilot/cp0_baselines.py` → `results/cp0_baselines.{json,md}` (ViennaRNA 2.8.0 installed into the local `.venv`). The 3-mer baseline's null rejection rate is slightly above nominal (see handoff).
- [x] **HALT (`AUDIT_DEBT = RED`):** Named `CP0` snapshot committed (`b7d2ff0`), Pass 2 fast summary audit logged (`docs/audit/AUDIT_LOG.md`), O.J.R. waived oracle-fail non-inflation and `CP0` debt-cap overrun; Steers 3, 4, 16, 17, 18 resolved before `CP1` execution.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split + Pre-Registered `VAL_DEV` Held-Out Checks)
- [x] Execute surviving Stage-1 gates using **Frozen `WEFT v1.0.0` binary + Stage-1 Python extractors + Gate 3A driver (ZERO Rust forks)**, enforcing `CP0` `scan_tier` in code (Steer 17) and dividing FWER `0.05` by the number of orders scanned in every gate (Steer 18) — `pilot/cp1_gate1.py` → `results/cp1_gate1.{json,md}`, `pilot/cp1_gate3.py` → `results/cp1_gate3.{json,md}`:
  1. **Gate 1 (`Zenodo 15165726`) — `Arm 1A FAIL`; `Arm 1B PASS` (rule), CLOSED BY O.J.R.:**
     - **Arm 1A (`Psph` primary; `order1_and_1df_only`, `alpha = 0.05`):** **`FAIL`** (`2` qualifying offsets `[8, 7]` in internal `N6` spacer vs `>= 3` required; zero outer-flank hits; `+12` persisted in KO `p_adj = 8.98e-6`).
     - **Arm 1B (`audit-caller` pivot; `k12` fit on `NC_000913.2` per Steer 16; chosen `max_order=2`, `alpha=0.025` + 50-rep deployment-`N` shuffled null per Steer 18):** **`PASS` by pre-registered rule, CLOSED** (pre-registered held-out `DC3000` `ΔR² = +0.44297` over `k12` 9-mer baseline; Pass 3 audit showed an interaction-free 90-param log-additive model reaches `R² = 0.457`, leaving at most `~+0.06` above log-additive, so pairwise coupling is not established; Steer 18 null `0.10 [0.033, 0.218]` inconclusive at 50 reps).
  2. **Gate 3 (`GSE95211`, unified `L = 40`, `[-35, +4]`) — `HARD KILL`:**
     - **Sub-gate 3A (Positive Control, `GSE95211` *E. coli* `DEV`):** **`FAIL`** (`T_comp p_adj = 0.0859`, `T_gu_ac 0.1539`, `T_diag 0.6613` — limit of fixed-offset readout at `N=1,348`; 3-mer baseline AUC `0.7173`; split-intergenic neg control OK).
     - **Sub-gate 3B (NusA Perturbation, `GSE154522` + `GSE67058`):** **`ABORTED AT CP0`** (ACF rule unsatisfied; thinned `N_dev = 201 < 500`).
     - **Sub-gate 3C (`RNAfold` Residual Audit, `GSE95211` `DEV` → `VAL_DEV` Non-Vault Blocks; `order1_and_1df_only`, `alpha = 0.05`):** **`FAIL`** (MFE+U-tract held-out *B. subtilis* `R² = 0.6226`; 3 *E. coli* hits `[-2, 1, -8]` with `-2, +1` cross-species `r = 0.794, 0.733`, held-out *B. subtilis* **`ΔR² = -0.01508`** vs `>= 0.03`).
- [x] **CLOSED AT `CP1`:** Pass 3 audit logged (`34cff21`, `docs/audit/AUDIT_LOG.md`); O.J.R. closed track cleanly with [`KILL_REPORT.md`](KILL_REPORT.md) (`CP2`–`CP4` cancelled; `VAULT_FINAL` never unsealed).
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO / PIVOT:* Unlock Stage 2 below for surviving pillar(s) only.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine strictly for surviving pillar(s) in shared `weft-core` (`--rc-sym`, `--block-col`, optional `L <= 128`, structural post-processor).
- [ ] Verify `< 1e-8` numerical parity, sibling-mode consistency, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md`.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL` (Pillar 1: `{BC, kp}`; Pillar 2A: `{C. vibrioides, V. natriegens}`; Pillar 2B: *B. subtilis* blocks `mod 5 ∈ {3,4}`).
- [ ] Draft the **3-Artifact Release Trio** (`paper/weft_microbe_technical_report.pdf`, `paper/weft_microbe_process_report.pdf`, `explainer/index.html`).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md`.
- **2026-12-01 (Post-Chimera Update):** Added `META_PLAN.md` §3.7 safeguards.
- **2026-12-02 (Pass-0 Reconfiguration):** Verified live datasets; dropped Gates 2 & 4; unified Gate 3 & falsifiable Gate 1; resolved split/vault contradictions; cleaned paths/wording (`49efa3c`).
- **2026-12-02 (`CP0` execution & HALT):** Neon wrote the first `CP0` scripts and stopped mid-panel; a Claude Opus stand-in reviewed them, fixed bugs (listed in `docs/audit/HANDOFF_CP0.md`), re-ran splits/power, the null panel (400 reps), baselines and preprocessing checks, and wrote the handoff. No claim upgraded; Sub-gate 3B dropped by its pre-registered abort rule.
- **2026-12-02 (`CP1` Pass 3 Audit & Clean Closure):** Pass 3 audit (`34cff21`, `docs/audit/AUDIT_LOG.md`) confirmed Gate 3 `KILL` and Arm 1A `FAIL`, and showed Arm 1B's raw-scale order-2 gain is largely absorbed by a log-additive per-position G-content model (`R² = 0.457`). O.J.R. closed track cleanly at `CP1` via `KILL_REPORT.md` (Steers 19–24 addressed; zero Stage-2 Rust code; `VAULT_FINAL` never unsealed).
- **2026-12-02 (`CP1` execution & HALT):** Resolved Pass 2 blocking steers (Steer 16 `k12` `NC_000913.2` ref fix + base-match assertions; Steer 3 Gate 3A antisense clause dropped + matched intergenic bg; Steer 4 `GSE95211_RAW.tar` wording; Steer 17 `scan_tier` enforcement; Steer 18 per-order Bonferroni + Arm 1B 50-rep deployment-`N` shuffled null). Executed all surviving `CP1` gates (`pilot/cp1_gate1.py`, `pilot/cp1_gate3.py`): **Gate 3 = HARD KILL** (`3A FAIL`, `3B ABORTED AT CP0`, `3C FAIL`); **Gate 1 = `Arm 1A FAIL`, `Arm 1B PASS` by rule** (`ΔR² = +0.443` over `k12` 9-mer). Wrote `docs/audit/HANDOFF_CP1.md`; `VAULT_FINAL` strictly sealed.
- **2026-12-02 (Pass-1 Fixes & `CP0` Start):** Extended `pilot/cp0_verify_datasets.py` (`DEV`/`VAL_DEV` headers, contigs, programmatic subset totals, companion repos); resolved Pass 1 residuals for Steers 3, 4, 5, 6, 10, 14, 15 (ACF-driven `d_thin`, `N_dev` tiering, exact Gate 3A formulas & null, antisense sign-reversal fix, Pillar 2A *B. subtilis* non-vault block restriction, `GSE154522`+`GSE67058` replacing `GSE188366`, dropped `ecoli` 980-2, removed unverified chemistry/journal text); compiled frozen `weft v1.0.0`.
