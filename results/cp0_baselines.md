# CP0 Trivial-Baseline Verification

- **Written by:** `pilot/cp0_baselines.py` | generated `2026-12-02T15:29:52Z` | wall `65.3s` | ViennaRNA `2.8.0`
- No WEFT discovery contrast is run. Pillar 2 baselines use thinned `DEV` rows only.

## 1. 9-mer empirical-Bayes lookup (Arm 1B)

Fitted on `1972309` unthinned `k12` WGA A-sites (`64649/65536` cells). Out-of-strain R² on `Psph` WGA (`DEV`) = `0.13734`; on `DC3000` WGA (`VAL_DEV`) = `0.12833` (copied from `results/cp0_splits_and_power.json`).

## 2. One-line distinct-3-mer / dinucleotide + GC baseline (Gate 3A)

Calibration on the split-random-intergenic null (200 splits per genome, 5-fold out-of-fold OLS scores, one-sided Mann-Whitney): pooled rate of `p <= 0.05` = **`0.067`** (95% CP `[0.0523, 0.0843]`, one-sided binomial p vs 0.05 = `0.0106`) over `1000` splits. Splits within a genome reuse overlapping window pools, so they are not independent replicates.

| Genome | windows | mean AUC | rate p <= 0.05 |
|---|---:|---:|---:|
| `S_coelicolor_72GC` | 2000 | 0.4937 | 0.07 |
| `E_coli_51GC` | 2000 | 0.4962 | 0.07 |
| `B_subtilis_43GC` | 2000 | 0.4933 | 0.07 |
| `C_difficile_29GC` | 2000 | 0.4929 | 0.04 |
| `M_capricolum_24GC` | 900 | 0.4936 | 0.085 |

On the synthetic planted-hairpin set from the null panel (descriptive): AUC `0.7257`, p `5.48e-22`.

## 3. RNAfold MFE + U-tract baseline (Sub-gates 3B / 3C)

| Rows | N | out-of-fold R² | rotation-null R² mean / q95 | rotation p | SD outcome | SD residual | residual `MDE_80%` o1 / o2 | coef MFE |
|---|---:|---:|---|---:|---:|---:|---|---:|
| Pillar 2A E. coli Rend-seq TE (DEV, thinned) | 1348 | 0.4515 | -0.0052 / 0.0 | 0.005 | 0.3941 | 0.2919 | 0.08407 / 0.25741 | -0.03011 |
| Pillar 2B B. subtilis dTE_NusA (DEV, thinned) | 201 | 0.0754 | -0.0447 / -0.0103 | 0.005 | 0.2067 | 0.1988 | 0.14592 / 0.44482 | -0.00481 |

Pillar 2B is already dropped at `CP0` by its pre-registered abort rule (see `results/cp0_splits_and_power.md`); its row is reported for completeness only.
