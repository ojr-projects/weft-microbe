# HANDOFF — `CP1` (`weft-microbe`)

**Commit:** `34cff21` (audited in Pass 3, `docs/audit/AUDIT_LOG.md`; updated post-Pass-3 to close Steers 19–24 upon track archival) | base: Pass 2 fast-audited `CP0` snapshot `b7d2ff0` | machine: local macOS, 10 cores / 16 GB | frozen tool `data/weft_target/release/weft` (`weft 1.0.0`, `../WEFT` @ `587df09`, untouched, **ZERO Rust forks**).
**Final Track Disposition (O.J.R., 2026-12-02):** **CLOSED / ARCHIVED AT `CP1`** — see [`KILL_REPORT.md`](../../KILL_REPORT.md).

## 1. Executive CP1 Kill-Gate Verdict

| Pillar / Gate | Sub-Arm | Enforced Tier (`Steer 17`) | Per-Order Alpha (`Steer 18`) | Verdict | Key Numbers (from JSON & Pass 3 Audit) |
|---|---|---|---:|---|---|
| **Gate 1 (Pillar 1)** | **Arm 1A** (`Psph` `CAGCN6CTC`, `N=1,211`) | `order1_and_1df_only` (`max_order=1`) | `0.05` | **`FAIL`** | 7 Dorado `y_diff` hits → only **2** qualify (`[8, 7]`, internal `N6` spacer; need `>= 3`). Offset `+12` (`p=1.2e-7`) persisted in KO (`p=9.0e-6`, `r=-0.07` vs SMRT); 4 others failed SMRT. |
| **Gate 1 (Pillar 1)** | **Arm 1B** (`audit-caller` WGA 9-mer resids, `Psph` → `DC3000`, `N=54,392 / 57,854`) | `order1_order2_order3(min_exp=5)` (chosen `max_order=2`) | `0.025` | **`PASS` (rule), CLOSED** | Passed pre-registered comparison vs `k12` 9-mer (`0.07372 → 0.51668`, `ΔR² = +0.44297`; cutoff `>= 0.01`). Pass 3 audit showed an interaction-free 90-param log-additive model reaches `R² = 0.457` (leaving at most `~+0.06` above log-additive) and a 3-param cubic in ±15-nt G count reaches `0.373`; pairwise coupling is not established. |
| **Gate 3 (Pillar 2A)** | **Sub-gate 3A** (Positive control, *E. coli* `Rend-seq` vs matched intergenic, `N=1,348 / 1,348`) | 3 exempted contrasts | `0.05` | **`FAIL`** | `T_comp p_adj=0.0859`, `T_gu_ac p_adj=0.1539`, `T_diag p_adj=0.6613` (all `> 0.05`, reflecting limited power of the fixed-offset readout). 3-mer/dinuc+GC baseline AUC = `0.7173` (`p=2.6e-85`). Split-intergenic neg control `OK` (`p_adj >= 0.68`). |
| **Gate 3 (Pillar 2B)** | **Sub-gate 3B** (`GSE154522` `ΔTE_NusA`) | `DROP_N_LT_500` | — | **`ABORTED AT CP0`** | Not run at `CP1` (ACF rule unsatisfied; thinned `N_dev = 201 < 500`). |
| **Gate 3 (Pillar 2A)** | **Sub-gate 3C** (`RNAfold` residual audit, *E. coli* `DEV` → *B. subtilis* `VAL_DEV`, `N=1,348 / 874`) | `order1_and_1df_only` (`max_order=1`) | `0.05` | **`FAIL`** | MFE+U-tract transfers strongly (`R² = 0.4515` *E. coli* → `0.6226` *B. subtilis*). WEFT found 3 order-1 hits in *E. coli* (`[-2, 1, -8]`; `-2` and `+1` had cross-species `r = 0.794, 0.733`), but held-out *B. subtilis* **`ΔR² = -0.01508`** (`recentered -0.00415`; cutoff `>= +0.03`). |

**Track-Level Stage-1 Outcome:**
- **Gate 3 (Pillar 2): HARD KILL.** All three sub-gates failed or aborted (`3A = FAIL`, `3B = ABORTED AT CP0`, `3C = FAIL`).
- **Gate 1 (Pillar 1): Arm 1A KILLED; Arm 1B PASSED rule but CLOSED by O.J.R.** False-positive 6mA calls on *P. syringae* WGA plus-strand A sites rise steeply and non-linearly with nearby G content outside the 9-mer window, but the effect is largely explained by a log-additive per-position model (`R² = 0.457`) and does not justify Stage-2 Rust engineering. Track archived cleanly with `KILL_REPORT.md`.

## 2. Pass 2 Blocking Steers Resolved Before `CP1`

1. **Steer 16 (k12 reference genome & base-match assertions):** `pilot/cp0_splits_and_power.py` now loads `NC_000913.2` for `k12` and asserts `>= 99.9%` reference-base match (`A` on `+`, `T` on `-` for Dorado 6mA; context center base for PacBio SMRT) inside `load_bedmethyl_chrom` and `load_smrt_gff_chrom`. Re-running `CP0` (`cp0_splits_and_power.py`, `cp0_write_registry.py`, `cp0_verify_prep.py`, `cp0_baselines.py`) raised the `k12` 9-mer fit from `576,317` to `1,972,309` A-sites (`64,649/65,536` cells), raised out-of-strain 9-mer $R^2$ 10× (`Psph`: `0.01354 → 0.13734` unthinned / `0.09430` thinned; `DC3000`: `0.00796 → 0.12833` unthinned / `0.07372` thinned), and fixed `k12` `GATC` duplex methylation (`0` at `+1`, `16,896` at `+2`, mean `91.33%`). All 9 split SHA256 hashes remain unchanged and verified.
2. **Steer 3 (Gate 3A antisense clause & matched intergenic background):** Before examining any terminator outcome, the circular antisense sign-reversal clause was dropped from the kill rule in `ROADMAP.md` and `docs/BLUEPRINT.md` (in-place complement reported descriptively only). `pilot/cp1_gate3.py` constructs `1,348` 1:1 `(local_GC_tertile × replichore)`-matched random intergenic `L=40` windows on `NC_000913.2` (`bact_k50_mask`-passing, `d_thin = 250`, excluding `±100 bp` of any called `Rend-seq` peak).
3. **Steer 4 (`[WORDING]`):** Updated `ROADMAP.md` and `splits/SPLIT_PROTOCOL.md` to state accurately that `data/geo/GSE95211_RAW.tar` contains the 24 vault-species WIG files, which were never extracted or opened.
4. **Steer 17 (Enforce `scan_tier` in code & align pass rules):** Both `pilot/cp1_gate1.py` and `pilot/cp1_gate3.py` read `scan_tier` from `results/cp0_splits_and_power.json` and refuse wider scans via `enforce_scan_tier()`. `ROADMAP.md` and `docs/BLUEPRINT.md` pass rules for 1A and 3C are aligned to order-1 main effects.
5. **Steer 18 (Per-order Bonferroni & Arm 1B deployment-`N` shuffled null):** Every gate divides `0.05` by `n_orders_scanned` (`0.05` for 1A/3C; `0.025` for Arm 1B chosen `max_order=2`). `pilot/cp1_gate1.py` ran a 50-replicate within-stratum label-shuffled null at full deployment `N = 54,392` and `max_order = 2` (`206.2s`).

## 3. Claims → Artifacts

| Claim | Script | Output → field |
|---|---|---|
| Steer 16 `k12` (`NC_000913.2`) 9-mer baseline: `1,972,309` sites, unthinned $R^2$ `0.13734` (`Psph`) / `0.12833` (`DC3000`); `k12_GATC` `+2` mean `91.33%` | `pilot/cp0_splits_and_power.py`, `pilot/cp0_verify_prep.py` | `results/cp0_splits_and_power.json` → `pillar1.arm_1b_audit_caller_WGA`, `results/cp0_prep_checks.json` → `duplex_coordinates.k12_GATC` |
| Gate 1 Arm 1A `FAIL` (2/3 qualifying: `[8, 7]` in `N6` spacer; 0 outer flank; `+12` KO artifact `p_adj=8.98e-6`) | `pilot/cp1_gate1.py` | `results/cp1_gate1.json` → `arm_1a.*` |
| Gate 1 Arm 1B `PASS` by pre-registered rule (pre-registered `DC3000` held-out `ΔR² = +0.44297` over `k12` 9-mer, o1-only `0.25676`, ridge `0.44342`; Pass 3 audit log-additive interaction-free model `R² = 0.457`) | `pilot/cp1_gate1.py`, Pass 3 `AUDIT_LOG.md` | `results/cp1_gate1.json` → `arm_1b.*`, `docs/audit/AUDIT_LOG.md` (Pass 3 table) |
| Arm 1B Steer 18 deployment-`N` null (`N=54,392`, `max_order=2`, 50 reps, `alpha=0.025`): o1 `0.06`, o2 `0.04`, union `0.10 [0.0333, 0.2181]` (inconclusive at 50 reps) | `pilot/cp1_gate1.py` | `results/cp1_gate1.json` → `arm_1b.deployment_n_shuffled_null_steer18` |
| Gate 3 Sub-gate 3A `FAIL` (`T_comp 0.0859`, `T_gu_ac 0.1539`, `T_diag 0.6613`; 3-mer AUC `0.7173`; split-neg OK) | `pilot/cp1_gate3.py` | `results/cp1_gate3.json` → `subgate_3a.*` |
| Gate 3 Sub-gate 3C `FAIL` (MFE+U-tract `R²=0.6226` on *B. subtilis*; 3 *E. coli* hits `[-2, 1, -8]`; held-out `ΔR² = -0.01508`) | `pilot/cp1_gate3.py` | `results/cp1_gate3.json` → `subgate_3c.*` |
| `VAULT_FINAL` strictly untouched (zero vault files extracted/opened; *B. subtilis* `VAL_DEV` manifest verified non-vault) | `pilot/cp1_gate1.py`, `pilot/cp1_gate3.py`, `pilot/cp0_verify_prep.py` | `results/cp0_prep_checks.json` → `vault` |

## 4. Known Weaknesses & Pass 3 Audit Qualifications (Steers 19–24)

1. **Arm 1B scale artefact & G-content baseline (Steers 19, 20, 21, 22):** Pass 3 audit (`docs/audit/AUDIT_LOG.md`) showed that on plus-strand A sites of *P. syringae* WGA DNA (`Psph` fit, `DC3000` test; `k12` baseline), a single linear G-count term gives `R² = 0.263` (`+0.19` over `k12` 9-mer), a cubic in G count gives `0.373`, and an interaction-free 90-parameter additive model on the log scale reaches **`R² = 0.457`** (leaving at most `~+0.06` for the 2,307-term raw-scale model at `0.517`). Apparent raw-scale order-2 pairs are therefore largely a scale curvature artefact rather than established pairwise coupling, and ad-hoc terminal-only numbers previously drafted here have been deleted (Steer 21). No mechanism or multi-strain generality beyond the tested WGA libraries is claimed (Steer 22).
2. **Steer 18 deployment-`N` null inconclusive at 50 reps (Steer 24):** At `N = 54,392` (`n_perm = 500`), empirical FWER at `alpha = 0.025` was `o1 = 3/50 (0.06)`, `o2 = 2/50 (0.04)`, `union = 5/50 (0.10 [0.0333, 0.2181])`, and at unadjusted `0.05` was `o1 = 0.12`, `o2 = 0.08`, `union = 0.20`. This is inconclusive at 50 replicates (not evidence the error rate holds), though it does not change the Arm 1B gate-rule verdict.
3. **Arm 1B baseline $R^2$ difference (unthinned vs thinned):** `cp0_splits_and_power.json` reports unthinned 9-mer $R^2$ (`0.13734` `Psph`, `0.12833` `DC3000`), whereas `cp1_gate1.json` computes 9-mer $R^2$ on the exact `d_thin=100` thinned manifest rows (`0.09430` `Psph`, `0.07372` `DC3000`). Both are reported; `ΔR² = +0.44297` is computed consistently on the exact same thinned `DC3000` rows.
4. **Closure:** Per O.J.R. decision following Pass 3, `weft-microbe` is closed cleanly at `CP1` via [`KILL_REPORT.md`](../../KILL_REPORT.md). No `CP2` work is started and `VAULT_FINAL` remains permanently sealed for this track.

## 5. Prompt for Claude Fable (Full `CP1` Audit)
```
Full CP1 audit, weft-microbe @ <<CP1_COMMIT_HASH>> (base b7d2ff0, Pass 2 fast audit).
Read docs/audit/HANDOFF_CP1.md first.
Verify Pass 2 blockers (Steers 3, 4, 16, 17, 18) and carried-forward CP0 items (Steers 5, 6, 10, baselines, masks).
Verify Gate 3 HARD KILL (3A FAIL, 3B ABORTED, 3C FAIL) and Gate 1 PIVOT_PASS_ARM_1B (1A FAIL 2/3, 1B PASS ΔR²=0.443).
Audit the Arm 1B strand-asymmetric G-richness finding, the 2,308-column DEV->VAL OLS design matrix, and the Steer 18 deployment-N null (union 0.10 on 50 reps).
Rule on whether Arm 1B (`audit-caller` only) clears for CP2 or whether WEFT-Microbe should close cleanly with a KILL_REPORT.md.
VAULT_FINAL remains strictly sealed and untouched.
```
