# CP0 ACF Thinning, Post-Filter Power (`MDE_80%`) & Locked Split Manifests

- **Generated (UTC):** `2026-12-02T11:18:18Z` | **Elapsed:** `294.69s`

## 1. Post-Filter Sample Size, Empirical ACF (`d_thin`), Variance & `MDE_80%`

| Arm | `d_thin` (bp) | Post-Filter `N_dev` | `N_val` | Scan Tier | Empirical SD | `MDE_80%` (Order 1) | `MDE_80%` (Order 2) | CP0 Abort? |
|---|---:|---:|---:|---|---:|---:|---:|---|
| **1A** (`Psph` `CAGCN6CTC` duplexes) | 100 | 1337 | — | `order1_and_1df_only` | 0.0969 | 0.02403 | 0.06355 | `False` |
| **1B** (`audit-caller` WGA 9-mer resids) | 100 | 54775 | 58274 | `order1_order2_order3(min_exp=5)` | 0.12666 | 0.00477 | 0.01281 | `False` |
| **2A** (`GSE95211` `Rend-seq` TE) | 250 | 1366 | 879 | `order1_and_1df_only` | 0.3945 | 0.09775 | 0.25919 | `False` |
| **2B** (`GSE154522` `ΔTE_NusA`) | 5000 | 202 | 88 | `DROP_N_LT_500` | 0.207 | 0.13125 | 0.34649 | `True` |

## 2. Key `CP0` Diagnostic Checks (Steers 5, 6, 14, 15)

- **Arm 1A PacBio `_SMRT.gff` missingness on `Psph` `CAGCN6CTC` duplexes:** `1336/1337` present (**missingness = `0.0007`**); mean WT frac=`0.9011`, mean `y_diff`=`0.847`, mean `y_ko`=`0.0053`.
- **Arm 1B out-of-strain 9-mer baseline (`k12` fit on `578574` unthinned A-sites, `62119/65536` cells):** out-of-strain $R^2$ on `Psph` WGA = **`0.01346`**, on `DC3000` WGA = **`0.00803`**.
- **Arm 2B `GSE154522` `ΔTE_NusA` vs published `GSE67058_terminators.txt.gz` (`Δ%T`) sanity check (non-vault blocks only):** matched `n=610`, Pearson $r$ = **`0.5042`**.

## 3. SHA256 Split Manifests (`splits/SHA256SUMS.txt`)

- `b460409425afc7e0dffd8ccc2de22f90785c0a85f9e1ca149d2a401aa5dcd7b8  splits/p1_dev_manifest.tsv`
- `cd3cb3f816c58d9121c22b1e97e26c334d50191adb3218a8c6198e021606ef9e  splits/p1_val_dev_manifest.tsv`
- `4049f4976c2c947bf84f9d3660dad9a287682fe3d2ec04a34bea6e47d837b22e  splits/p1_vault_final_manifest.tsv`
- `a5e5489e2948171b7772ec2925d947b01e7876eda58bc9ab46abc554a25e46a6  splits/p2a_dev_manifest.tsv`
- `74db054f98f9a35ee0660336dcb5e065bab3de76d61d7c8999aa0573b1a310f4  splits/p2a_val_dev_manifest.tsv`
- `68f3bb5e5bf08108129ba217a84501f1750a5c52dff71d6026db5bfc127c6f77  splits/p2a_vault_final_manifest.tsv`
- `610ed787c301f3eb81b1a0ab810cf4989297d1611dc16cf8937486b8f1d42a6e  splits/p2b_dev_manifest.tsv`
- `6df6a86e11be0d0304ca399afe34a561c404ca97961dd6656708c79ac1eb8ee9  splits/p2b_val_dev_manifest.tsv`
- `0875229b8e0af014e51af7c71142763dca0d43f33187e1226b1f6e366b418360  splits/p2b_vault_final_manifest.tsv`
