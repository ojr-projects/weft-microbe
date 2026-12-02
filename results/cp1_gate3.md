# CP1 Gate 3 Report — Bacterial RNA 3'-End Structure & `RNAfold` Residual Audit

- **Generated (UTC):** `2026-12-02T15:25:34Z` | **Elapsed:** `9.2s` | **Frozen binary:** `/Users/oliverrimington/Documents/WEFT_all/weft-microbe/data/weft_target/release/weft`
- **Overall Gate 3 Verdict:** **`KILL`**
  - Sub-gate 3A (Positive Control): **`FAIL`**
  - Sub-gate 3B (NusA Perturbation): **`ABORTED AT CP0`** (ACF rule unsatisfied; thinned `N_dev = 201 < 500`)
  - Sub-gate 3C (`RNAfold` Residual Audit, `order1_and_1df_only`): **`FAIL`**

## 1. Sub-gate 3A — Anchored RNA Hairpin Geometry (`GSE95211` *E. coli* `DEV`, `L = 40`)

Matched intergenic background: `N_bg = 1348` vs `N_fg = 1348` (from `3218` thinned mask-passing intergenic windows excluding `±100 bp` of peaks; 1:1 matched on `local_GC_tertile × replichore`).

| Run | Contrast | fg | bg | Δ | z_perm | p_raw (pos) | p_adj (pos) |
|---|---|---:|---:|---:|---:|---:|---:|
| Sense vs Intergenic | `T_comp` | 0.008735 | 0.002681 | 0.006054 | 1.7708 | 0.03397 | **0.08591** |
| Sense vs Intergenic | `T_gu_ac` | 0.001147 | -0.000956 | 0.002103 | 1.4775 | 0.06793 | **0.15385** |
| Sense vs Intergenic | `T_diag` | 0.000575 | 4.4e-05 | 0.000531 | 0.2365 | 0.42158 | **0.66134** |
| Split Intergenic (Neg Control) | `T_comp` | -7.1e-05 | 0.005473 | -0.005544 | -1.2173 | 0.89311 | **0.98801** |
| Split Intergenic (Neg Control) | `T_gu_ac` | -0.0007 | -0.001184 | 0.000484 | 0.235 | 0.42058 | **0.68032** |
| Split Intergenic (Neg Control) | `T_diag` | -0.002403 | 0.002449 | -0.004852 | -1.577 | 0.94206 | **0.997** |

- **1-line 3-mer/dinucleotide + GC baseline (5-fold OOF):** AUC = `0.7173`, Mann–Whitney `p = 2.625e-85`.
- **Descriptive estimator-symmetry check (in-place complement, NOT in kill rule per Steer 3):** `T_gu_ac` Δ = `-0.000192`, `p_adj_neg = 0.69327`.

## 2. Sub-gate 3C — `RNAfold` MFE + U-Tract Residual Audit (*E. coli* `DEV` → *B. subtilis* `VAL_DEV`)

- **Enforced Tier (Steer 17/18):** `order1_and_1df_only` → `--max-order 1`, `alpha = 0.05`.
- **Baseline MFE + U-tract + GC OLS:** *E. coli* `DEV` (`N = 1348`) 5-fold OOF $R^2$ = `0.45151`; *B. subtilis* `VAL_DEV` (`N = 874`, non-vault blocks only) held-out baseline $R^2$ = `0.6226` (recentered: `0.63708`).
- **WEFT continuous (`DEV` residuals, 5,000 perms):** `3` significant offset(s) at `p_adj <= 0.05` (min `p_adj = 0.000105195439`): `[-2, 1, -8]`.
- **Strictly held-out *B. subtilis* `VAL_DEV` $\Delta R^2$:** joint = **`-0.01508`** (pass cutoff `>= 0.03`), recentered = `-0.00415`, stage-2 residual = `-0.00418`.
- **Sensitivity (extended MFE + U-tract + 3-mer/dinuc + GC baseline, DEV OOF $R^2 = 0.46256$):** `2` sig offset(s) `[-2, 1]` (min `p_adj = 0.00288083177`).

### Top 10 Order-1 Positions on *E. coli* `DEV` MFE + U-Tract Residuals

| Offset | f1 | r2_1 | p_emp | p_adj |
|---:|---:|---:|---:|---:|
| -2 | 9.8009 | 0.02141 | 0.00019996 | 0.0001052 |
| 1 | 8.1080 | 0.01778 | 0.0011998 | 0.001033 |
| -8 | 5.7885 | 0.01276 | 0.023995 | 0.023995 |
| -3 | 4.5818 | 0.01012 | 0.12158 | 0.12158 |
| -5 | 3.7960 | 0.00840 | 0.32394 | 0.32394 |
| -6 | 3.5627 | 0.00789 | 0.41532 | 0.41532 |
| -9 | 3.4664 | 0.00768 | 0.46271 | 0.46271 |
| -32 | 3.2476 | 0.00720 | 0.55589 | 0.55589 |
| -21 | 3.1917 | 0.00707 | 0.58208 | 0.58208 |
| -26 | 2.9312 | 0.00650 | 0.71606 | 0.71606 |

### Significant Offsets: Cross-Species Base Effects (*E. coli* `DEV` vs *B. subtilis* `VAL_DEV`)

| Offset | p_adj (DEV) | E. coli effects (A / C / G / T) | B. subtilis effects (A / C / G / T) | Cross-species r |
|---:|---:|---|---|---:|
| -2 | 0.000105195439 | `+0.0110 / +0.0039 / -0.0972 / +0.0262` | `-0.0308 / -0.0429 / -0.0733 / +0.0279` | 0.7942 |
| 1 | 0.0010330186 | `-0.0440 / +0.0608 / +0.0343 / +0.0096` | `-0.0267 / +0.0084 / +0.0353 / +0.0166` | 0.7326 |
| -8 | 0.023995201 | `-0.0273 / +0.0136 / +0.0256 / -0.0724` | `-0.0457 / +0.0379 / -0.0016 / -0.0120` | 0.4934 |
