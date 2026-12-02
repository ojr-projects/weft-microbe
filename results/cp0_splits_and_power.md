# CP0 ACF Thinning, Post-Filter Power (`MDE_80%`) & Locked Split Manifests

- **Generated (UTC):** `2026-12-02T11:57:36Z` | **Elapsed:** `212.89s`

## 1. Post-Filter Sample Size, Empirical ACF (`d_thin`), Variance & `MDE_80%`

| Arm | `d_thin` (bp) | ACF rule met? | Post-Filter `N_dev` | `N_val` | Scan Tier | Empirical SD | `MDE_80%` o1 | `MDE_80%` o2 | o1 / o2 pre-fix formula | CP0 Abort? |
|---|---:|---|---:|---:|---|---:|---:|---:|---|---|
| **1A** (`Psph` `CAGCN6CTC` duplexes, `y_diff`) | 500 | `True` | 1211 | — | `order1_and_1df_only` | 0.0918 | 0.02762 | 0.08432 | 0.02392 / 0.06324 | `False` |
| **1B** (`audit-caller` WGA 9-mer resids) | 100 | `True` | 54392 | 57854 | `order1_order2_order3(min_exp=5)` | 0.12634 | 0.00551 | 0.01709 | 0.00477 / 0.01282 | `False` |
| **2A** (`GSE95211` `Rend-seq` TE, raw) | 250 | `True` | 1348 | 874 | `order1_and_1df_only` | 0.3941 | 0.11351 | 0.34757 | 0.09831 / 0.26067 | `False` |
| **2B** (`GSE154522` `ΔTE_NusA`) | 5000 | `False` | 201 | 88 | `DROP_N_LT_500` | 0.2067 | 0.15176 | 0.4626 | 0.13143 / 0.34695 | `True` |

`ACF rule met?` = some lag `d >= L` in the grid has `|ACF(d)| < 0.05`; if `False`, `d_thin` is the largest grid lag and the arm aborts. `MDE_80%` is analytical (noncentral chi-square, Bonferroni over the arm's test count, uniform base composition); the pre-fix column is Neon's formula, kept for comparison. Arm 2A MDE here uses the raw TE SD; the baseline-residual MDE for Sub-gate 3C is in `results/cp0_baselines.json`.

### ACF estimates (value, pairs, approx. SE = 1/sqrt(pairs))

| Arm | lag 41 | lag 100 | lag 250 | lag 500 | lag 1000 | lag 2500 | lag 5000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1A | -0.13688 (6, ±0.40825) | -0.24864 (15, ±0.2582) | -0.05901 (50, ±0.14142) | 0.01916 (96, ±0.10206) | -0.00022 (181, ±0.07433) | 0.02318 (409, ±0.04945) | -0.02576 (806, ±0.03522) |

| Arm | lag 31 | lag 100 | lag 250 | lag 500 | lag 1000 | lag 2500 | lag 5000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1B | 0.07836 (3975229, ±0.0005) | 0.02947 (12585641, ±0.00028) | 0.02403 (22866382, ±0.00021) | 0.02086 (23118258, ±0.00021) | 0.01648 (22970941, ±0.00021) | 0.01183 (23202166, ±0.00021) | 0.00839 (23333093, ±0.00021) |

| Arm | lag 40 | lag 100 | lag 250 | lag 500 | lag 1000 | lag 2500 | lag 5000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2A | 0.26907 (105, ±0.09759) | -0.22579 (80, ±0.1118) | -0.03689 (114, ±0.09366) | 0.01831 (216, ±0.06804) | -0.07366 (452, ±0.04704) | -0.0986 (966, ±0.03217) | -0.00089 (1861, ±0.02318) |
| 2B | 0.15397 (102, ±0.09901) | 0.22063 (66, ±0.12309) | 0.18152 (226, ±0.06652) | 0.21345 (376, ±0.05157) | 0.16824 (664, ±0.03881) | 0.23229 (1387, ±0.02685) | 0.18565 (2592, ±0.01964) |

## 2. Key `CP0` Diagnostic Checks (Steers 5, 6, 14, 15)

- **Arm 1A PacBio `_SMRT.gff` missingness on `Psph` `CAGCN6CTC` duplexes:** `1211/1211` present (**missingness = `0.0`**); mean WT frac=`0.8883`, mean `y_diff`=`0.8195`, mean `y_ko`=`0.0073`; duplexes with both strands called: `1353/1353`.
- **Arm 2B `d_thin` rule:** satisfied=`False`; unthinned reference `N=828`, `MDE_80%` o1=`0.06304` (not a licensed design: the pre-registered thinning rule has no solution).
- **Arm 1B out-of-strain 9-mer baseline (`k12` fit on `576317` unthinned A-sites, `62090/65536` cells):** out-of-strain $R^2$ on `Psph` WGA = **`0.01354`**, on `DC3000` WGA = **`0.00796`**.
- **Arm 2B `GSE154522` `ΔTE_NusA` vs published `GSE67058_terminators.txt.gz` (`Δ%T`) sanity check (non-vault blocks only):** matched `n=606`, Pearson $r$ = **`0.5062`**.

## 3. SHA256 Split Manifests (`splits/SHA256SUMS.txt`)

- `2c831aec316d9050a808193b3c09167282e2d07e5f199f722aa097720482d4ae  splits/p1_dev_manifest.tsv`
- `12380cfc24294cf2966c5a66b1a422e9277acb2fdf9cef7be9e95a95b705d484  splits/p1_val_dev_manifest.tsv`
- `4049f4976c2c947bf84f9d3660dad9a287682fe3d2ec04a34bea6e47d837b22e  splits/p1_vault_final_manifest.tsv`
- `69be3bde0d53943a92ee7ef0477ca9369d599142edd3391707b1dfbb2ef61490  splits/p2a_dev_manifest.tsv`
- `ff267aad983f7a56ef93aa0f8a47578e4fffc0f18eb92b5ed405a9b37ff236c5  splits/p2a_val_dev_manifest.tsv`
- `68f3bb5e5bf08108129ba217a84501f1750a5c52dff71d6026db5bfc127c6f77  splits/p2a_vault_final_manifest.tsv`
- `9ea87def6a6f367ba16a60b0eeed3ca2bfc2856a40f51130c9a6875cd9c5c39c  splits/p2b_dev_manifest.tsv`
- `6df6a86e11be0d0304ca399afe34a561c404ca97961dd6656708c79ac1eb8ee9  splits/p2b_val_dev_manifest.tsv`
- `0875229b8e0af014e51af7c71142763dca0d43f33187e1226b1f6e366b418360  splits/p2b_vault_final_manifest.tsv`
