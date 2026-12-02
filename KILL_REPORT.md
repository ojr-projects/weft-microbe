# Kill Report — `WEFT-Microbe` (Closed at `CP1`)

- **Date:** 2026-12-02
- **Final Audited Snapshot:** `34cff21` (`CP1` kill-gate smoke panel; Pass 3 audit in [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md))
- **Decision (O.J.R.):** **CLOSE / ARCHIVE TRACK AT `CP1`** — ZERO Stage-2 Rust engineering (`CP2`–`CP4` cancelled).
- **`VAULT_FINAL` Status:** **`SEALED — NEVER OPENED`** (Pillar 1 `BC`/`kp` never downloaded; Pillar 2A *C. vibrioides*/*V. natriegens* never extracted from `GSE95211_RAW.tar`; Pillar 2B *B. subtilis* blocks `mod 5 ∈ {3, 4}` excluded by first-line guards).

---

## 1. Executive Summary

Stage 1 (`CP0` → `CP1`) tested whether frozen `WEFT v1.0.0` (`../WEFT` @ `587df09`, zero Rust forks) justified a specialized Stage-2 bacterial engine across two anchored pillars: bacterial 6mA flanking modulation / basecaller auditing (Gate 1) and bacterial RNA 3'-end structure / `RNAfold` residual auditing (Gate 3).

- **Gate 3 (Pillar 2 — RNA 3'-End Structure & `RNAfold` Residual Audit): `HARD KILL`** (`3A = FAIL`, `3B = ABORTED AT CP0`, `3C = FAIL`).
- **Gate 1, Arm 1A (Biological 6mA Flanking Modulation): `FAIL`** (`2/3` qualifying positions; zero outer-flank hits).
- **Gate 1, Arm 1B (`audit-caller` Pivot): `PASS` by its pre-registered rule, but CLOSED by O.J.R.** Pass 3 audit (`docs/audit/AUDIT_LOG.md`) showed that most of the apparent gain over the 9-mer baseline is a non-linear G-content scale effect on unmethylated WGA DNA rather than genuine pairwise coupling, leaving too narrow a niche to warrant Stage-2 engineering.

---

## 2. Exact Gate Outcomes (All Numbers Traced to `results/*.json` & `AUDIT_LOG.md`)

| Pillar / Arm | Pre-Registered Pass Bar | Observed Result | Verdict | Source |
|---|---|---|---|---|
| **Pillar 2B / Sub-gate 3B** (`GSE154522` `ΔTE_NusA`) | ACF `d_thin` rule met & thinned `N_dev >= 500` & `MDE_80% <= 0.20` | `|ACF|` stayed `0.154–0.232` across all lags `40–5,000 bp`; 5-kb thinning collapsed `N_dev = 201` (`N_val = 88`) | **`ABORTED AT CP0`** | `results/cp0_splits_and_power.json` (`pillar2b`) |
| **Pillar 2A / Sub-gate 3A** (*E. coli* `GSE95211` `Rend-seq` positive control, `L = 40`, `N = 1,348` vs `1,348` matched intergenic) | All 3 contrasts (`T_comp`, `T_gu_ac`, `T_diag`) `p_adj_pos <= 0.05` & split-intergenic `p_adj_pos > 0.05` | `T_comp`: `Δ = +0.00605`, `p_adj_pos = 0.0859`; `T_gu_ac`: `Δ = +0.00210`, `p_adj_pos = 0.1539`; `T_diag`: `Δ = +0.00053`, `p_adj_pos = 0.6613`. Split-intergenic negative control `OK` (`p_adj_pos >= 0.680`). 3-mer/dinuc+GC baseline `AUC = 0.7173` (`p = 2.63e-85`) | **`FAIL`** | `results/cp1_gate3.json` (`subgate_3a`) |
| **Pillar 2A / Sub-gate 3C** (`RNAfold` MFE + U-tract residual audit, *E. coli* `N = 1,348` → *B. subtilis* `N = 874`, `order1_and_1df_only`, `alpha = 0.05`) | `>= 1` `DEV` order-1 offset (`p_adj <= 0.05`) & strictly held-out *B. subtilis* `ΔR² >= 0.03` | MFE+U-tract baseline $R^2$: `0.4515` (*E. coli* OOF) → `0.6226` (*B. subtilis* held-out). WEFT found `3` *E. coli* offsets (`-2`, `+1`, `-8`), but held-out *B. subtilis* **`ΔR² = -0.01508`** (`recentered -0.00415`, stage-2 `-0.00418`) | **`FAIL`** | `results/cp1_gate3.json` (`subgate_3c`) |
| **Pillar 1 / Arm 1A** (`Psph` `CAGCN6CTC` duplexes, `N = 1,211`, `order1_and_1df_only`, `alpha = 0.05`) | `>= 3` Dorado `y_diff` offsets (`p_adj <= 0.05`) replicating on PacBio SMRT (`p_emp <= 0.01`, `r > 0.5`) & attenuating in `ΔhsdMSR` KO (`> 80%` or `p_adj > 0.05`) | `7` Dorado `y_diff` hits → only **`2`** qualify (`+8`, `+7`, both inside the internal `N6` spacer; **0 outer-flank hits**). Offset `+12` (`p_adj = 1.24e-7`) persisted in KO (`p_adj = 8.98e-6`, `r = -0.07` vs SMRT); `+5, +6, -2, +20` failed SMRT (`p_emp = 0.28–1.00`) | **`FAIL`** | `results/cp1_gate1.json` (`arm_1a`) |
| **Pillar 1 / Arm 1B** (`audit-caller` WGA 9-mer resids, `Psph` `N = 54,392` → `DC3000` `N = 57,854`, chosen `max_order = 2`, `alpha = 0.025`) | `>= 2` replicated hits & strictly held-out `DC3000` `ΔR² >= 0.01` over `k12` (`NC_000913.2`) 9-mer baseline | Passed pre-registered bar: `22/22` order-1 and `222/249` order-2 terms replicated; pre-registered `ΔR² = +0.44297` (`0.07372 → 0.51668`). **Pass 3 audit qualification:** an interaction-free 90-parameter additive model on the log scale reaches `R² = 0.457` (leaving at most `~+0.06` above log-additive), and a 3-parameter cubic in ±15-nt G count already reaches `0.373` on the `k12` 9-mer baseline | **`PASS` (rule), CLOSED (too niche)** | `results/cp1_gate1.json` (`arm_1b`), `docs/audit/AUDIT_LOG.md` (Pass 3) |

---

## 3. Methodological & Scientific Lessons

1. **Gate 3 kill is a limit of the fixed-offset readout, not of the biology (Steer 23).** Sub-gate 3A is a positive control for Rho-independent terminator hairpins that are biologically present. Averaging fixed-offset pair excesses across `B_on` lacked power at `N = 1,348` (`T_comp p_adj = 0.086`) because bacterial stem-loop lengths and distances from the 3'-OH jitter across loci, whereas a 1-line 3-mer/dinucleotide + GC baseline separated the same windows from matched intergenic background at `AUC = 0.717`. In Sub-gate 3C, the two strongest *E. coli* MFE+U-tract residual positions (`-2` and `+1`) showed similar base-effect profiles in *B. subtilis* (`r = 0.794` and `0.733`), but did not improve cross-species prediction (`ΔR² = -0.0151`) over an already strong MFE+U-tract baseline (`R² = 0.623` held-out).
2. **Arm 1A controls worked as designed.** Without the isogenic `Psph ΔhsdMSR` knockout and orthogonal PacBio SMRT `IPDRatio` replication, naive Dorado `y_diff` would have reported 7 FWER-significant "flanking" positions—including `+12` at `p_adj = 1.24e-7`, which persisted in the MTase knockout (`p_adj = 8.98e-6`) and had `r = -0.07` with PacBio. Only two internal `N6` spacer positions (`+7`, `+8`) survived both orthogonal controls, with zero outer-flank hits.
3. **Arm 1B side observation (stated within measured scope, Steers 19, 20, 22, 24).** On plus-strand A sites of unmethylated WGA DNA from two *P. syringae* strains (`Psph` fit, `DC3000` test; `k12` used for the 9-mer baseline; one lab's libraries; pore chemistry unverified; no native-DNA or second-platform check at these sites), false-positive 6mA calls rise steeply and non-linearly with nearby G content outside the `[-4..+4]` 9-mer window (Pass 3 audit: mean `0.014` at 3 G → `0.46` at 15 G in `±15 nt`). Most of the raw-scale order-2 gain (`0.331 → 0.517`) is absorbed by moving to a log-additive interaction-free model (`0.457`), so pairwise coupling is not established. The 50-replicate deployment-`N` shuffled null at `N = 54,392` (`5/50 = 0.10`, 95% CI `[0.033, 0.218]` at `alpha = 0.025`; `0.20` at unadjusted `0.05`) is inconclusive at 50 replicates.
4. **Governance & audit value.** Cross-model and adversarial auditing caught real bugs before discovery (e.g., `k12` aligned to `NC_000913.2` rather than `.3` in Steer 16; raw-scale vs. log-scale interaction confounding in Steer 19; the +10/+11 duplex-coordinate bug in `CP0`) and enabled a clean, honest fast-kill exit without touching `VAULT_FINAL` or writing Stage-2 Rust code.
