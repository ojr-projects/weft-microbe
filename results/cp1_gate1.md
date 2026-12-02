# CP1 Gate 1 Report — Bacterial 6mA Flanking Modulation (Arm 1A) & `audit-caller` Pivot (Arm 1B)

- **Generated (UTC):** `2026-12-02T15:32:41Z` | **Elapsed:** `252.24s` | **Frozen binary:** `/Users/oliverrimington/Documents/WEFT_all/weft-microbe/data/weft_target/release/weft`
- **Overall Gate 1 Verdict:** **`PIVOT_PASS_ARM_1B`**
  - **Arm 1A (Biological 6mA Flanking, `Psph` `CAGCN6CTC`, `order1_and_1df_only`):** **`FAIL`** (2 qualifying offsets; need `>= 3`)
  - **Arm 1B (`audit-caller` WGA 9-mer Residuals, `Psph` → `DC3000`, `max_order=2`, `alpha=0.025`):** **`PASS`** (244 replicated hits, held-out `ΔR² = 0.44297`; need `>= 2` hits & `ΔR² >= 0.01`)

## 1. Arm 1A — Biological Flanking Modulation (`Psph` `CAGCN6CTC` Duplexes, `N = 1,211`)

- **Enforced Tier (Steer 17/18):** `order1_and_1df_only` → `--max-order 1`, `alpha = 0.05` over `34` variable positions (`[-20..-2, +3..+8, +12..+20]`; 6 locked motif bases `-1,1,2,9,10,11` excluded).
- **FWER Hits (`p_adj <= 0.05`):** Dorado `y_diff` = **`7`**, PacBio SMRT `IPDRatio` = **`5`** (`log2`: `5`), `Psph ΔhsdMSR` KO = **`3`**.
- **Qualifying Offsets (Dorado `p_adj <= 0.05` & SMRT `p_emp <= 0.01` & `r > 0.5` & KO pass):** **`2`** (`[8, 7]`; outer flank: `[]`, internal `N6` spacer: `[8, 7]`).
- **Cross-Platform Effect-Vector Correlation (`Dorado y_diff` vs `PacBio SMRT IPDRatio`):** pooled across sig offsets `r = 0.2724` (`log2 SMRT`: `0.2619`); across all 34 variable positions (136 base effects) `r = 0.2282`.

### Top 10 Positions on Dorado `y_diff` (Arm 1A)

| Offset | Region | Dorado f1 | Dorado r2_1 | Dorado p_adj | SMRT p_emp | SMRT p_adj | KO p_adj |
|---:|---|---:|---:|---:|---:|---:|---:|
| 12 | `outer_flank` | 13.5714 | 0.03263 | 1.2395e-07 | 0.00019996 | 8.6343e-07 | 8.9811e-06 |
| 5 | `internal_N6_spacer` | 9.3064 | 0.02261 | 7.962e-05 | 0.95961 | 0.95961 | 0.4933 |
| 6 | `internal_N6_spacer` | 8.0632 | 0.01965 | 0.00052416 | 0.27954 | 0.27954 | 1 |
| -2 | `outer_flank` | 8.0609 | 0.01964 | 0.00052598 | 0.94121 | 0.94121 | 0.055389 |
| 20 | `outer_flank` | 6.8368 | 0.01671 | 0.0033993 | 1 | 1 | 0.96841 |
| 8 | `internal_N6_spacer` | 6.088 | 0.01491 | 0.011198 | 0.00019996 | 1.4269e-34 | 1 |
| 7 | `internal_N6_spacer` | 5.3221 | 0.01306 | 0.032593 | 0.00019996 | 5.7078e-10 | 1 |
| 3 | `internal_N6_spacer` | 4.8098 | 0.01181 | 0.074785 | 0.00019996 | 1.304e-09 | 0.81284 |
| -14 | `outer_flank` | 4.5117 | 0.01109 | 0.10898 | 0.9994 | 0.9994 | 1 |
| -3 | `outer_flank` | 3.9677 | 0.00977 | 0.21196 | 0.59428 | 0.59428 | 0.69806 |

### Significant Dorado `y_diff` Offsets: Cross-Platform SMRT & KO Specificity Breakdown

| Offset | Region | Dorado p_adj | SMRT p_emp | r(Dorado, SMRT) | r(Dorado, log2 SMRT) | KO p_adj | KO atten (L2) | Qualifies? |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 12 | `outer_flank` | 1.2395e-07 | 0.00019996 | -0.07 | -0.0929 | 8.9811e-06 | 0.6228 | **`False`** |
| 5 | `internal_N6_spacer` | 7.962e-05 | 0.95961 | 0.2849 | 0.3165 | 0.4933 | 0.747 | **`False`** |
| 6 | `internal_N6_spacer` | 0.00052416 | 0.27954 | -0.0709 | -0.0978 | 1 | 0.8836 | **`False`** |
| -2 | `outer_flank` | 0.00052598 | 0.94121 | 0.3723 | 0.3506 | 0.055389 | 0.6935 | **`False`** |
| 20 | `outer_flank` | 0.0033993 | 1 | 0.0176 | -0.0511 | 0.96841 | 0.7726 | **`False`** |
| 8 | `internal_N6_spacer` | 0.011198 | 0.00019996 | 0.5238 | 0.5149 | 1 | 0.9349 | **`True`** |
| 7 | `internal_N6_spacer` | 0.032593 | 0.00019996 | 0.9203 | 0.9325 | 1 | 0.7972 | **`True`** |

## 2. Arm 1B — `audit-caller` Pivot (Out-of-Strain 9-mer Residuals on `Psph` `DEV` → `DC3000` `VAL_DEV`)

- **Steer 16 Reference Fix Applied:** 9-mer EB lookup fitted on `1,972,309` `k12` WGA A-sites (`NC_000913.2`). Baseline 9-mer $R^2$ on thinned `Psph` `DEV` (`N = 54392`) = **`0.0943`**; on thinned `DC3000` `VAL_DEV` (`N = 57854`) = **`0.07372`**.
- **Enforced Tier & Steer 18 Threshold:** `order1_order2_order3(min_exp=5)` → pre-named `--max-order 2`, per-order Bonferroni `alpha = 0.025` (`22` outer order-1 offsets, `407` outer+bridge order-2 pairs).
- **Discovered Hits on `Psph` `DEV` (`p_adj <= 0.025`):** Order 1 = **`22`** (`22` replicate same-sign on `DC3000`); Order 2 = **`249`** (`96` bridge, `153` outer-outer; `222` replicate same-sign on `DC3000`).
- **Strictly Held-Out `DC3000` `VAL_DEV` $\Delta R^2$ (`2308` DEV-fitted cols):**
  - Baseline 9-mer $R^2$ = `0.07372` → Combined (9-mer + WEFT OLS) $R^2$ = **`0.51668`** → **`ΔR² = 0.44297`** (pass cutoff `>= 0.01`).
  - Order-1-only `ΔR²` = `0.25676`; Ridge(`λ=10`) `ΔR²` = `0.44342`; $R^2$ on residuals = `0.4636`.

### Significant Order-1 Outer Offsets (`Psph` `DEV` → `DC3000` `VAL_DEV`)

| Offset | DEV f1 | DEV r2_1 | DEV p_adj | VAL f1 | VAL p_adj | r(DEV, VAL) | Replicates? |
|---:|---:|---:|---:|---:|---:|---:|---|
| -9 | 405.921 | 0.0219 | 1.4118e-250 | 447.417 | 7.6294e-267 | 0.9988 | `True` |
| -10 | 319.151 | 0.0173 | 7.8474e-197 | 380.678 | 6.3104e-227 | 1.0 | `True` |
| -8 | 313.985 | 0.017024 | 1.2433e-193 | 368.109 | 2.0776e-219 | 0.9997 | `True` |
| -12 | 286.46 | 0.015555 | 1.3909e-176 | 343.247 | 1.5414e-204 | 0.9969 | `True` |
| -11 | 263.958 | 0.014351 | 1.2038e-162 | 354.658 | 2.3049e-211 | 0.9997 | `True` |
| -7 | 241.009 | 0.013119 | 1.9725e-148 | 312.83 | 2.403e-186 | 0.9985 | `True` |
| -5 | 233.607 | 0.012722 | 7.5878e-144 | 267.54 | 2.9418e-159 | 0.9993 | `True` |
| -6 | 224.547 | 0.012234 | 3.1012e-138 | 229.264 | 2.3012e-136 | 0.9981 | `True` |
| -13 | 222.538 | 0.012126 | 5.4482e-137 | 231.461 | 1.1162e-137 | 0.9989 | `True` |
| -14 | 179.316 | 0.009794 | 3.2167e-110 | 206.723 | 6.9819e-123 | 0.999 | `True` |
| -15 | 153.249 | 0.008382 | 4.499e-94 | 190.569 | 3.2042e-113 | 0.9912 | `True` |
| 9 | 116.29 | 0.006374 | 3.5085e-71 | 127.766 | 1.1723e-75 | 0.9938 | `True` |
| 10 | 93.63 | 0.005138 | 3.8082e-57 | 115.954 | 1.3606e-68 | 0.9826 | `True` |
| 8 | 84.029 | 0.004614 | 3.3669e-51 | 107.386 | 1.8126e-63 | 0.9935 | `True` |
| 13 | 83.366 | 0.004577 | 8.6657e-51 | 86.723 | 4.1388e-51 | 0.9815 | `True` |
| 12 | 78.003 | 0.004284 | 1.818e-47 | 86.539 | 5.3368e-51 | 0.9979 | `True` |
| 7 | 76.265 | 0.004189 | 2.1704e-46 | 72.357 | 1.6207e-42 | 0.9975 | `True` |
| 11 | 74.82 | 0.00411 | 1.7036e-45 | 87.676 | 1.1139e-51 | 0.9669 | `True` |
| 5 | 69.217 | 0.003803 | 5.0348e-42 | 64.309 | 1.0541e-37 | 0.996 | `True` |
| 14 | 65.917 | 0.003623 | 5.5683e-40 | 89.761 | 6.3112e-53 | 0.9982 | `True` |
| 15 | 52.706 | 0.002899 | 8.4904e-32 | 71.559 | 4.8614e-42 | 0.9898 | `True` |
| 6 | 49.589 | 0.002728 | 7.2314e-30 | 58.29 | 4.1975e-34 | 0.9925 | `True` |

### Top 20 Significant Order-2 Residual Pairs (`Psph` `DEV` → `DC3000` `VAL_DEV`)

| Pair | Type | DEV f2 | DEV dr2_2 | DEV p_adj | VAL f2 | VAL p_adj | r(DEV, VAL 16-cell) | Replicates? |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `(-5, -4)` | `bridge(outer,inner)` | 33.111 | 0.00533 | 3.9697e-59 | 32.172 | 8.9311e-29 | 0.9786 | `True` |
| `(-9, -8)` | `outer_outer` | 27.789 | 0.004397 | 7.2931e-49 | 43.196 | 3.0669e-35 | 0.9776 | `True` |
| `(-10, -9)` | `outer_outer` | 25.12 | 0.003977 | 1.0257e-43 | 23.38 | 1.4816e-22 | 0.985 | `True` |
| `(-8, -7)` | `outer_outer` | 23.48 | 0.00375 | 1.4934e-40 | 28.323 | 3.4229e-26 | 0.9796 | `True` |
| `(-13, -12)` | `outer_outer` | 21.697 | 0.003479 | 4.0984e-37 | 16.315 | 1.4454e-16 | 0.9658 | `True` |
| `(-10, -8)` | `outer_outer` | 20.207 | 0.003215 | 3.0712e-34 | 19.44 | 2.3974e-19 | 0.9833 | `True` |
| `(-6, -5)` | `outer_outer` | 19.772 | 0.003178 | 2.1192e-33 | 21.89 | 2.2324e-21 | 0.9833 | `True` |
| `(-11, -9)` | `outer_outer` | 18.431 | 0.002929 | 8.154e-31 | 22.165 | 1.3435e-21 | 0.9662 | `True` |
| `(-6, -4)` | `bridge(outer,inner)` | 18.153 | 0.002932 | 2.8033e-30 | 17.859 | 5.7194e-18 | 0.9848 | `True` |
| `(-12, -9)` | `outer_outer` | 17.301 | 0.002751 | 1.233e-28 | 17.729 | 7.474e-18 | 0.9702 | `True` |
| `(-7, -6)` | `outer_outer` | 17.064 | 0.002743 | 3.5329e-28 | 24.889 | 1.0434e-23 | 0.9731 | `True` |
| `(-9, -3)` | `bridge(outer,inner)` | 16.226 | 0.002606 | 1.459e-26 | 11.597 | 7.0353e-12 | 0.9816 | `True` |
| `(-11, -10)` | `outer_outer` | 16.065 | 0.002566 | 2.9836e-26 | 25.95 | 1.7034e-24 | 0.974 | `True` |
| `(-12, -11)` | `outer_outer` | 15.975 | 0.002556 | 4.4603e-26 | 24.534 | 1.9324e-23 | 0.9701 | `True` |
| `(-8, -6)` | `outer_outer` | 15.909 | 0.002548 | 5.9807e-26 | 17.745 | 7.2364e-18 | 0.965 | `True` |
| `(-10, -4)` | `bridge(outer,inner)` | 15.908 | 0.00256 | 5.9982e-26 | 19.769 | 1.2584e-19 | 0.948 | `True` |
| `(-9, -7)` | `outer_outer` | 15.122 | 0.002407 | 1.9669e-24 | 22.354 | 9.4966e-22 | 0.968 | `True` |
| `(-12, -8)` | `outer_outer` | 14.748 | 0.002355 | 1.0373e-23 | 14.644 | 5.5801e-15 | 0.9721 | `True` |
| `(-13, -11)` | `outer_outer` | 14.641 | 0.002351 | 1.6646e-23 | 14.834 | 3.6526e-15 | 0.992 | `True` |
| `(-13, -4)` | `bridge(outer,inner)` | 14.591 | 0.00236 | 2.0779e-23 | 11.622 | 6.6113e-12 | 0.9443 | `True` |

### Steer 18 Deployment-`N` Label-Shuffled Null (`Psph` `N = 54,392`, `max_order = 2`, `50` reps)

- Wall time: `206.2s` (`500` perms/rep).
- **At Bonferroni `alpha = 0.025` per order:** o1 = `0.06` `[0.0125, 0.1655]`, o2 = `0.04` `[0.0049, 0.1371]`, **union (`o1 ∨ o2`) = `0.1` `[0.0333, 0.2181]`** (target `<= 0.05`).
- At unadjusted `0.05` per order (info): o1 = `0.12`, o2 = `0.08`, union = `0.2`.
