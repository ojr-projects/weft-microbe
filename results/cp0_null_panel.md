# CP0 Real-Genome Null Panel & Oracle-Fail Report

- **Written by:** `pilot/cp0_null_panel.py` (parts run: genomes, oracles, realnull)
- **Frozen binary:** `data/weft_target/release/weft` (`weft 1.0.0`)
- **Cell format:** rate [95% Clopper-Pearson]. A hit = at least one test with `p_adj <= 0.05`. weft's max-T is per order, so `o1`/`o2` are the binary's per-order FWER; `any` = o1 or o2.
- **Decision rules** (fixed before the runs; see the script docstring): passing-arm cell `INFLATED` iff one-sided binomial p (H0 rate <= 0.05) < 0.05 / number of cells; oracle arm `FAILS_AS_REQUIRED` iff the CP lower bound > 0.05.

- Part `genomes`: generated `2026-12-02T12:18:56Z`, wall `1258.3s`, workers `10`, reps `400`
- Part `oracles`: generated `2026-12-02T12:23:12Z`, wall `252.7s`, workers `10`, reps `400`
- Part `realnull`: generated `2026-12-02T12:25:23Z`, wall `129.8s`, workers `10`, reps `400`

## 1. Passing arm on 5 null genomes (400 reps/cell; weft n_perm 500, Gate 3A n_perm 400)

**Verdict: `PASS`** — 0 of 129 cells INFLATED at the Bonferroni threshold p < 3.88e-04.

### 1a. Pooled across the 5 genomes

| Mode | N | o1 / pos | o2 / neg | any / two-sided |
|---|---:|---|---|---|
| continuous | 25 | 0.052 [0.043, 0.063] | 0.049 [0.040, 0.059] | 0.098 [0.085, 0.111] |
| continuous | 50 | 0.046 [0.038, 0.057] | 0.047 [0.038, 0.057] | 0.091 [0.079, 0.104] |
| continuous | 100 | 0.051 [0.041, 0.061] | 0.049 [0.040, 0.059] | 0.098 [0.085, 0.111] |
| continuous | 500 | 0.054 [0.044, 0.065] | 0.058 [0.048, 0.069] | 0.110 [0.096, 0.124] |
| continuous | 2000 | 0.050 [0.040, 0.060] | 0.045 [0.037, 0.056] | 0.093 [0.081, 0.107] |
| discrete | 25 | 0.052 [0.043, 0.063] | 0.045 [0.037, 0.056] | 0.097 [0.084, 0.111] |
| discrete | 50 | 0.055 [0.045, 0.066] | 0.053 [0.044, 0.064] | 0.105 [0.092, 0.119] |
| discrete | 100 | 0.051 [0.041, 0.061] | 0.056 [0.046, 0.067] | 0.102 [0.089, 0.116] |
| discrete | 500 | 0.049 [0.040, 0.059] | 0.049 [0.040, 0.059] | 0.097 [0.084, 0.110] |
| discrete | 2000 | 0.052 [0.043, 0.063] | 0.043 [0.034, 0.052] | 0.094 [0.082, 0.108] |
| g3a_genomewide | 100 | 0.044 [0.036, 0.054] | 0.062 [0.052, 0.073] | 0.054 [0.045, 0.065] |
| g3a_genomewide | 500 | 0.043 [0.035, 0.053] | 0.050 [0.040, 0.060] | 0.054 [0.044, 0.065] |
| g3a_genomewide | 2000 | 0.055 [0.045, 0.066] | 0.051 [0.041, 0.061] | 0.053 [0.044, 0.064] |
| g3a_intergenic | 100 | 0.048 [0.039, 0.058] | 0.045 [0.037, 0.056] | 0.049 [0.040, 0.059] |
| g3a_intergenic | 500 | 0.052 [0.043, 0.063] | 0.058 [0.048, 0.069] | 0.055 [0.045, 0.066] |
| g3a_intergenic | 2000 | 0.044 [0.035, 0.056] | 0.056 [0.045, 0.068] | 0.045 [0.035, 0.056] |

### 1b. Per genome (weft: o1 / o2; Gate 3A: positive-direction family)

| Genome | Mode | N=25 | N=50 | N=100 | N=500 | N=2000 |
|---|---|---|---|---|---|---|
| `S_coelicolor_72GC` (GC 0.7212) | continuous | 0.050 / 0.048 | 0.037 / 0.060 | 0.052 / 0.043 | 0.060 / 0.062 | 0.070 / 0.058 |
| `S_coelicolor_72GC` (GC 0.7212) | discrete | 0.045 / 0.048 | 0.050 / 0.058 | 0.043 / 0.062 | 0.052 / 0.037 | 0.035 / 0.043 |
| `S_coelicolor_72GC` (GC 0.7212) | g3a_genomewide | — | — | 0.045 | 0.062 | 0.068 |
| `S_coelicolor_72GC` (GC 0.7212) | g3a_intergenic | — | — | 0.045 | 0.052 | 0.052 |
| `E_coli_51GC` (GC 0.5079) | continuous | 0.048 / 0.043 | 0.052 / 0.037 | 0.072 / 0.050 | 0.060 / 0.075 | 0.052 / 0.045 |
| `E_coli_51GC` (GC 0.5079) | discrete | 0.060 / 0.070 | 0.058 / 0.052 | 0.048 / 0.062 | 0.043 / 0.062 | 0.058 / 0.028 |
| `E_coli_51GC` (GC 0.5079) | g3a_genomewide | — | — | 0.050 | 0.037 | 0.043 |
| `E_coli_51GC` (GC 0.5079) | g3a_intergenic | — | — | 0.043 | 0.055 | 0.052 |
| `B_subtilis_43GC` (GC 0.4351) | continuous | 0.060 / 0.055 | 0.060 / 0.048 | 0.045 / 0.040 | 0.075 / 0.058 | 0.052 / 0.043 |
| `B_subtilis_43GC` (GC 0.4351) | discrete | 0.048 / 0.030 | 0.048 / 0.037 | 0.050 / 0.045 | 0.050 / 0.050 | 0.045 / 0.043 |
| `B_subtilis_43GC` (GC 0.4351) | g3a_genomewide | — | — | 0.052 | 0.030 | 0.068 |
| `B_subtilis_43GC` (GC 0.4351) | g3a_intergenic | — | — | 0.055 | 0.037 | 0.030 |
| `C_difficile_29GC` (GC 0.2906) | continuous | 0.052 / 0.045 | 0.052 / 0.037 | 0.050 / 0.048 | 0.040 / 0.035 | 0.025 / 0.045 |
| `C_difficile_29GC` (GC 0.2906) | discrete | 0.058 / 0.033 | 0.058 / 0.068 | 0.043 / 0.060 | 0.048 / 0.048 | 0.060 / 0.052 |
| `C_difficile_29GC` (GC 0.2906) | g3a_genomewide | — | — | 0.040 | 0.050 | 0.043 |
| `C_difficile_29GC` (GC 0.2906) | g3a_intergenic | — | — | 0.045 | 0.055 | 0.043 |
| `M_capricolum_24GC` (GC 0.2377) | continuous | 0.050 / 0.052 | 0.030 / 0.052 | 0.033 / 0.065 | 0.035 / 0.058 | 0.048 / 0.037 |
| `M_capricolum_24GC` (GC 0.2377) | discrete | 0.052 / 0.048 | 0.062 / 0.050 | 0.070 / 0.048 | 0.052 / 0.045 | 0.065 / 0.048 |
| `M_capricolum_24GC` (GC 0.2377) | g3a_genomewide | — | — | 0.035 | 0.035 | 0.055 |
| `M_capricolum_24GC` (GC 0.2377) | g3a_intergenic | — | — | 0.052 | 0.062 | — |

Available windows per genome (A-centred L=31 / genome-wide L=40 / intergenic L=40): `S_coelicolor_72GC` 119681 / 105230 / 10053; `E_coli_51GC` 66799 / 56154 / 6262; `B_subtilis_43GC` 34284 / 28654 / 2910; `C_difficile_29GC` 61881 / 50944 / 7173; `M_capricolum_24GC` 14698 / 12042 / 900

Note: in this arm y is synthetic N(0,1) (or a random 50:50 label) drawn independently of the windows, so exchangeability holds by construction; it tests the binary on real sequence banks, not the thinning. The thinning is tested in section 3.

## 2. Toggle-off oracle-fails on E. coli MG1655 (400 reps/arm)

Verdict is per order (some per-order CP lower bound > 0.05). The `any` column is the union of two per-order families and has a null rate near 0.10 by construction; its verdict is informational only (see `verdict_any_union` in the JSON).

| Arm | Role | o1 | o2 | any (info) | Verdict (per order) | ROADMAP target (max per-order rate) |
|---|---|---|---|---|---|---|
| `cont_shift|stratified` | passing (safeguard on) | 0.050 [0.031, 0.076] | 0.045 [0.027, 0.070] | 0.085 [0.060, 0.117] | `OK` | — |
| `cont_shift|dropped_strata` | oracle-fail (one safeguard off) | 1.000 [0.991, 1.000] | 0.087 [0.062, 0.120] | 1.000 [0.991, 1.000] | `FAILS_AS_REQUIRED` | > 0.5 → met |
| `cont_shift|no_center_strata` | oracle-fail (one safeguard off) | 0.040 [0.023, 0.064] | 0.070 [0.047, 0.100] | 0.107 [0.079, 0.142] | `DOES_NOT_FAIL` | > 0.5 → **not met** |
| `duplex|collapsed_1row` | passing (safeguard on) | 0.048 [0.029, 0.073] | 0.043 [0.025, 0.067] | 0.090 [0.064, 0.122] | `OK` | — |
| `duplex|duplicated_both_strands` | oracle-fail (one safeguard off) | 0.013 [0.004, 0.029] | 0.163 [0.128, 0.202] | 0.175 [0.139, 0.216] | `FAILS_AS_REQUIRED` | — |
| `disc_imbalance|stratified` | passing (safeguard on) | 0.055 [0.035, 0.082] | 0.035 [0.019, 0.058] | 0.085 [0.060, 0.117] | `OK` | — |
| `disc_imbalance|dropped_strata` | oracle-fail (one safeguard off) | 0.705 [0.658, 0.749] | 0.040 [0.023, 0.064] | 0.723 [0.676, 0.766] | `FAILS_AS_REQUIRED` | > 0.5 → met |
| `dependent|identical_4x_copies` | oracle-fail (one safeguard off) | 1.000 [0.991, 1.000] | 1.000 [0.991, 1.000] | 1.000 [0.991, 1.000] | `FAILS_AS_REQUIRED` | — |
| `dependent|shifted_4x_overlapping` | oracle-fail (one safeguard off) | 0.040 [0.023, 0.064] | 0.033 [0.017, 0.055] | 0.072 [0.049, 0.102] | `DOES_NOT_FAIL` | — |
| `dependent|independent_1x` | passing (safeguard on) | 0.065 [0.043, 0.094] | 0.068 [0.045, 0.097] | 0.130 [0.099, 0.167] | `OK` | — |

Planted strengths:
- `cont_shift`: y = 1.5*(GC_tertile - 1) + N(0,1); N = 1000 A-centred E. coli windows; strata = CDS_frame x GC_tertile x replichore
- `duplex`: one N(0,1) value per GATC duplex (N = 500 duplexes), copied to the + window and the - strand reverse-complement window
- `disc_imbalance`: P(fg) = 0.80 / 0.50 / 0.20 in GC tertile 2 / 1 / 0; N = 1000
- `dependent`: 250 random positions x 4 rows (identical copies, or windows shifted 0/2/4/6 bp) sharing one 50:50 label; comparator = 1000 independent random positions

### Gate 3A synthetic hairpin check (estimator positive control, not a calibration result)

300 E. coli genome-wide L=40 windows with a planted 7-bp stem (WC+GU pairs, GU prob 0.26 per pair) at offsets -30..-25 start, loop 4-6, vs 300 unplanted windows; n_perm 500.

| Windows | Contrast | Δ | p_adj (pos) | p_adj (neg) |
|---|---|---:|---:|---:|
| sense | T_comp | 0.028571 | 0.002 | 1.0 |
| sense | T_gu_ac | 0.00433 | 0.10379 | 0.99202 |
| sense | T_diag | 0.014657 | 0.002 | 1.0 |
| antisense_revcomp_window | T_comp | -0.00112 | 0.7984 | 0.68263 |
| antisense_revcomp_window | T_gu_ac | -0.004335 | 1.0 | 0.12375 |
| antisense_revcomp_window | T_diag | -0.009943 | 1.0 | 0.01597 |
| antisense_inplace_complement | T_comp | 0.017084 | 0.00399 | 1.0 |
| antisense_inplace_complement | T_gu_ac | -0.009407 | 1.0 | 0.002 |
| antisense_inplace_complement | T_diag | 0.010016 | 0.00599 | 1.0 |

revcomp of the whole 40-bp window mirrors offsets o -> -31-o and moves the planted stem out of B_on; the in-place complement keeps the stem at the same anchored offsets.

## 3. Real-outcome circular-shift null on DEV rows (400 reps/arm)

real DEV outcome rotated by a random shift in [M/10, 9M/10] rows along the sorted sites; windows and strata stay in place; 1B uses a random contiguous run of 2000 rows per replicate.

| Arm | Role | rows/rep (avail) | median spacing bp | max order | o1 | o2 | Verdict |
|---|---|---|---:|---:|---|---|---|
| `1A_Psph_ydiff|thinned` | passing (d_thin thinning on) | 1211 (1211) | 3433.5 | 1 | 0.068 [0.045, 0.097] | — | `OK` |
| `1A_Psph_ydiff|unthinned` | dependence oracle (thinning off) | 1353 (1353) | 2994.5 | 1 | 0.050 [0.031, 0.076] | — | `DOES_NOT_FAIL` |
| `1B_Psph_WGA_resid|thinned` | passing (d_thin thinning on) | 2000 (54392) | 103.0 | 2 | 0.065 [0.043, 0.094] | 0.058 [0.037, 0.085] | `OK` |
| `1B_Psph_WGA_resid|unthinned` | dependence oracle (thinning off) | 2000 (1173210) | 3.0 | 2 | 0.037 [0.021, 0.061] | 0.028 [0.014, 0.049] | `DOES_NOT_FAIL` |
| `2A_Ecoli_TE|thinned` | passing (d_thin thinning on) | 1348 (1348) | 1765.0 | 1 | 0.048 [0.029, 0.073] | — | `OK` |
| `2A_Ecoli_TE|unthinned` | dependence oracle (thinning off) | 1696 (1696) | 1252.0 | 1 | 0.058 [0.037, 0.085] | — | `DOES_NOT_FAIL` |
