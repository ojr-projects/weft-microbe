# HANDOFF — `CP0` (`weft-microbe`)

**Commit:** `<<CP0_COMMIT_HASH — PLACEHOLDER, fill after O.J.R. commits>>` | base: last audited `49efa3c`, HEAD before this work `0e70382` (Pass 1 doc fixes + extended `cp0_verify_datasets.py`, not yet audited) | machine: local macOS, 10 cores / 16 GB | frozen tool `data/weft_target/release/weft` (`weft 1.0.0`, `../WEFT` @ `587df09`, untouched).
**Who:** `CP0` was started by Neon, who stopped mid null panel. It was **completed by a Claude Opus stand-in implementer**. Neon's draft outputs are archived in `results/superseded_neon_draft/`. Every number below is copied from the named file and field.

## 1. Scope: files
- **Neon wrote; stand-in reviewed and changed:** `pilot/bact_prep.py`, `pilot/cp0_fetch_data.py`, `pilot/cp0_null_panel.py` (rewritten around Neon's arms and seeds), `pilot/cp0_splits_and_power.py`, `pilot/gate3a_driver.py`.
- **Stand-in wrote:** `pilot/cp0_baselines.py`, `pilot/cp0_verify_prep.py`, `pilot/cp0_write_registry.py`, `pilot/cp0_loc_count.py`, all current `results/cp0_{null_panel,splits_and_power,baselines,prep_checks,fetch_manifest,loc_count}.*`, `splits/*_manifest.tsv`, `splits/SHA256SUMS.txt`, this file. Also edited: `splits/SPLIT_PROTOCOL.md` §2 (script-written table), `ROADMAP.md`, `AUDIT_STATE.md`.
- **Untouched:** `../WEFT`, `CLAUDE.md`, `docs/audit/AUDIT_LOG.md`, `docs/BLUEPRINT.md`, `AGENTS.md`, `pilot/cp0_verify_datasets.py`, all `VAULT_FINAL` data (never downloaded; `results/cp0_fetch_manifest.json` → `vault_named_files_present = []`).
- **Bugs found in Neon's code and fixed:** (1) Arm 1A minus-strand partner at +10 instead of +11: 0/702 calls at +10, 702/702 at +11 (`cp0_prep_checks.json` → `duplex_coordinates`). Every "+" duplex had silently used one strand. (2) `window_passes_mask` checked one 50-mer for windows < 50 bp, not "every overlapping 50-mer" (`mask_strictness_Ecoli`, about 0.5% of windows affected). (3) Arm 1B ACF was computed on a strided subsample (9 pairs at the shortest lag). (4) `select_d_thin` silently returned 5000 when the rule had no solution. (5) No vault guard in the *B. subtilis* wig/bedGraph loaders: 647,118 vault records are now skipped (`vault.GSE154522_WT_1_coverage_records_skipped_by_guard`). (6) The MDE formula used allele frequency instead of variance: order-1 MDE is ×1.155 larger after the fix; the `*_pre_fix` fields keep the old values. (7) The "overlapping windows" oracle emitted identical copies; it is relabelled and a genuinely shifted arm is added. (8) The Gate 3A null used non-intergenic windows; an intergenic variant is added. (9) Wrong wording in the markdown ("still positive!" next to a negative Δ). (10) 20 replicates per cell; now 400.
- **Changed after seeing results (disclosed):** I first ran the oracle verdicts on the `any` = o1∨o2 family. weft's max-T is per order (`WEFT/rust/src/io.rs:448-450`), so that family's null rate is ~0.10. I switched all verdicts to per order. No count changed; both verdicts are stored (`verdict`, `verdict_any_union`).

## 2. Claims → artifacts
| Claim | Script | Output → field |
|---|---|---|
| Passing arm holds per-order FWER: 0/129 cells inflated (Bonferroni); pooled weft per-order rates 0.043–0.058, Gate 3A positive family 0.043–0.055 | `cp0_null_panel.py --part genomes` | `cp0_null_panel.json` → `genomes.n_cells_inflated`, `genomes.pooled` |
| o1∨o2 union rate ≈ 0.09–0.11 (gate rules count hits at any order) | same | `genomes.pooled.*.any` |
| Dropped strata fail: continuous o1 1.000, discrete o1 0.705 | `--part oracles` | `oracles.arms.cont_shift\|dropped_strata`, `disc_imbalance\|dropped_strata` |
| **`--no-center-strata` does NOT fail** (o1 0.040, o2 0.070 [0.047, 0.100]) | same | `oracles.arms.cont_shift\|no_center_strata` |
| Duplex value duplicated onto both strands fails (o2 0.163); collapsed OK | same | `oracles.arms.duplex\|*` |
| Identical 4× rows fail (1.000); **2-bp-shifted overlapping windows do NOT fail** (0.040/0.033) | same | `oracles.arms.dependent\|*` |
| Real-outcome rotation null at `d_thin` OK for 1A, 1B, 2A; **unthinned dependence oracles do NOT fail** | `--part realnull` | `realnull.arms.*` |
| Gate 3A in-place antisense: `T_gu_ac` reverses (p_adj_neg 0.002); the whole-window revcomp moves the stem out of `B_on` | `--part oracles` | `oracles.gate3a_synthetic_hairpins` |
| `d_thin` / N_dev / SD / `MDE_80%` o1: 1A 500 / 1211 / 0.0918 / 0.02762; 1B 100 / 54392 / 0.12634 / 0.00551; 2A 250 / 1348 / 0.3941 / 0.11351 | `cp0_splits_and_power.py` | `cp0_splits_and_power.json` → `pillar1.arm_1a_*`, `arm_1b_*`, `pillar2a` |
| **Sub-gate 3B abort triggered:** ACF rule unsatisfiable (\|ACF\| 0.15–0.23 at every lag), N_dev 201 | same | `pillar2b.d_thin_rule_satisfied`, `abort_triggered` |
| PacBio `_SMRT.gff` missingness on 1A duplexes 0.0 (1211/1211) | same | `pillar1.arm_1a_*.pacbio_smrt_missing_frac` |
| MFE+U-tract OOF R² 0.4515 on 2A DEV TE; residual MDE o1 0.08407 | `cp0_baselines.py` | `cp0_baselines.json` → `mfe_utract_2A_Ecoli_TE_DEV` |
| 3-mer/dinuc+GC baseline null rejection 0.067 [0.052, 0.084] (slightly anticonservative) | same | `trimer_dinuc_gc_null.pooled_*` |
| 9-mer EB out-of-strain R²: Psph 0.01354, DC3000 0.00796 | `cp0_splits_and_power.py` | `pillar1.arm_1b_*.baseline_9mer_r2_*` |
| Mask = brute force 600/600 | `cp0_verify_prep.py` | `cp0_prep_checks.json` → `k50_brute_force_Ecoli` |
| Hashes and registry | `cp0_write_registry.py` | `splits/SHA256SUMS.txt`, `splits/SPLIT_PROTOCOL.md` §2 |

Wall times: genomes 1258 s, oracles 253 s, realnull 130 s (`cp0_null_panel.json` → `parts_run`); splits 213 s; baselines 42 s.

## 3. Oracle-fail proof (exact commands, from `pilot/`)
```
../.venv/bin/python cp0_splits_and_power.py && ../.venv/bin/python cp0_write_registry.py
../.venv/bin/python cp0_null_panel.py --part genomes  --reps 400 --workers 10
../.venv/bin/python cp0_null_panel.py --part oracles  --reps 400 --workers 10
../.venv/bin/python cp0_null_panel.py --part realnull --reps 400 --workers 10
../.venv/bin/python cp0_null_panel.py --part report
../.venv/bin/python cp0_baselines.py && ../.venv/bin/python cp0_verify_prep.py && ../.venv/bin/python cp0_loc_count.py
```
Each oracle is the same binary and the same rows with one safeguard off: stratum column dropped, `--no-center-strata`, a duplex value written to both strands, rows copied or shifted, or thinning off. Replicates 0–19 reuse Neon's seeds; per-replicate hits are in `hit_string`.

## 4. Known weaknesses
1. **CP0 cannot show the thinning is needed.** With synthetic y the passing arm is exchangeable by construction. In the real-outcome rotation null, unthinned rows (1B: 3 bp spacing) do not inflate, and shifted overlapping windows do not either. Only exact value duplication inflates. The ACF rule's estimates at lags ≤ 250 rest on 6–114 pairs (SE up to ±0.41; `cp0_splits_and_power.md` ACF table), so the selected `d_thin` (1A = 500, 2A = 250) is largely noise-driven.
2. **Two specified safeguards do not act as safeguards.** `--no-center-strata` still permutes within strata (`perm.rs`), so it costs power, not size. The ROADMAP target (> 0.50) is not met. Separately, gate pass rules count hits at any order, where the union rate is about 0.10, not 0.05.
3. **Split hygiene items for the auditor's ruling.** In `CP0`, `VAL_DEV` was opened for N counts, the 9-mer R² on DC3000, and the `GSE67058` correlation (r 0.5062, from `pillar2b.gse67058_dte_pearson_r`). The Pillar 1 vault guard is by filename before each loop, not inside it. Pillar 1 `VAL_DEV` has no Arm 1A rows. Antisense windows for 3A are not yet defined. `k12` WT GATC calls are low (minus-strand mean 24.93% at coverage ≥ 10; `duplex_coordinates.k12_GATC`); I have not interpreted this.

## 5. Prompt for Claude Fable
```
CP0 audit, weft-microbe @ <<CP0_COMMIT_HASH>> (base 49efa3c). Read docs/audit/HANDOFF_CP0.md first.
CP0 was finished by a Claude Opus stand-in after Neon stopped; verify Steers 1-6, 10, 14, 15 against the code and results/.
Check the 10 listed bug fixes, the post-hoc per-order verdict switch, and that every number traces to a JSON field.
Rule on: oracle arms that do not fail (--no-center-strata, overlap, unthinned rotation), the any-order FWER, VAL_DEV use in CP0.
Sub-gate 3B abort is triggered; VAULT_FINAL untouched; no CP1 contrast was run.
```
