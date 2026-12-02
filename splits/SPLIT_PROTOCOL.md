# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Microbe`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery statistics. **`VAULT_FINAL` MUST remain strictly untouched until `CP3` is explicitly signed off.**
> **First-Line Vault Guard (`AGENTS.md` §2.6):** Every Stage-1/Stage-2 data parser MUST place the `VAULT_FINAL` exclusion guard as the **very first statement** inside its parsing loop.
> **Zero Vault Overlap Rule (Pass 0 & Pass 1 Steer 4):** No species or genomic block assigned to `VAULT_FINAL` in **any** pillar may appear in the `CP0` real-genome null panel or in any pre-`CP3` discovery/tuning/validation run.

---

## 1. Per-Pillar Split Architecture (One Unambiguous Rule per Pillar / Sub-Arm)

### Pillar 1 — Bacterial 6mA Flanking Epistasis & Basecaller Auditing (`Zenodo 15165726`, Strain-Level Holdout)
- **`DEV` (`1,800.24 MB`, 11 files, verified contigs):**
  - `Psph` (*Pseudomonas syringae* pv. *phaseolicola* 1448A, `NC_005773.3` / `GCF_000012205.1` — WT + WGA + `ΔhsdMSR` KO, Dorado & PacBio SMRT; primary Arm 1A strain and Arm 1B `DEV` test strain).
  - `k12` (*Escherichia coli* K-12 MG1655, `NC_000913.3` / `GCF_000005845.2` — WT + WGA Dorado only; Arm 1B out-of-strain 9-mer baseline training strain, excluded from Arm 1A PacBio replication).
  - *(Note: `ecoli` 980-2 was dropped because its header probe showed private assembly contig `ecoli1_980_2_tig00000001_pilon_pilon_pilon` with no verified public FASTA.)*
- **`VAL_DEV` (`610.73 MB`, 4 files, verified contigs):**
  - `DC3000` (*Pseudomonas syringae* pv. *tomato* DC3000, `NC_004578.1` / `GCF_000007805.1` — WT + WGA Dorado + WT PacBio SMRT; Arm 1A secondary replication and Arm 1B held-out `ΔR²` validation).
- **`VAULT_FINAL` (`1,561.36 MB`, 8 files; SEALED UNTIL `CP3` CLEARS — files never opened):**
  - `BC` (WT + WGA Dorado + WT PacBio SMRT)
  - `kp` (WT + WGA Dorado + WT PacBio SMRT)

### Pillar 2A — Cross-Species RNA 3'-End Structure & `RNAfold` Residual Audit (`GEO GSE95211`, Species-Level Holdout, Same `Rend-seq` Assay)
- **`DEV`:** *Escherichia coli* K-12 MG1655 (`GSM2500131`, full genome `NC_000913.3`).
- **`VAL_DEV`:** *Bacillus subtilis* 168 (`GSM2500127`), **strictly restricted to non-vault blocks `block_id % 5 ∈ {0, 1, 2}`** (`block_id = floor(pos / 100_000)` on `NC_000964.3`, with 5-kb boundary buffers `pos % 100_000 ∈ [5_000, 95_000)`) so Pillar 2B's sealed *B. subtilis* `VAULT_FINAL` blocks (`mod 5 ∈ {3, 4}`) are **never** touched in Pillar 2A (Pass 1 Steer 4 fix).
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS — archive `data/geo/GSE95211_RAW.tar` contains the 24 vault-species WIG files, which are NEVER extracted or opened):**
  - *Caulobacter vibrioides* (`GSM2971251`)
  - *Vibrio natriegens* (`GSM2971249`)

### Pillar 2B — NusA-Depletion `Term-seq` Perturbation (`GEO GSE154522` + `GEO GSE67058`, Disjoint Circular-Block Holdout in *B. subtilis* 168)
Sites on `NC_000964.3` are partitioned by **disjoint 100-kb genomic blocks** (`block_id = floor(pos / 100_000)`) with **5-kb exclusion buffers** at every boundary (`pos % 100_000 < 5_000` or `pos % 100_000 >= 95_000` excluded):
- **`DEV`:** `block_id % 5 ∈ {0, 1}` (~40% of genome, less buffers) in `GSE154522` (`WT` vs `dA` coverage + peaks).
- **`VAL_DEV`:** `block_id % 5 == 2` (~20% of genome, less buffers) in `GSE154522`, plus published replication table `GSE67058_terminators.txt.gz` strictly restricted to `block_id % 5 ∈ {0, 1, 2}`.
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** `block_id % 5 ∈ {3, 4}` (~40% of genome) across **both** `GSE154522` and `GSE67058` (and excluded from Pillar 2A `VAL_DEV` above!).

### `CP0` Real-Genome Null Panel (Strict Zero Vault Overlap)
- RefSeq genomes used strictly for null calibration: *S. coelicolor* A3(2) (`GCF_000203835.1`, ~72% GC), *E. coli* K-12 MG1655 (`GCF_000005845.2`, ~51% GC), *B. subtilis* 168 (`GCF_000009045.1`, ~43.5% GC — **restricted to non-vault blocks `mod 5 ∈ {0, 1, 2}`**), *C. difficile* 630 (`GCF_000009205.2`, ~29% GC), and *M. capricolum* (`GCF_000012765.1`, ~24% GC).
- **Vault-Disjointness Check:** Zero overlap in species or *B. subtilis* blocks between `CP0` nulls and any `VAULT_FINAL` entry.

---

## 2. Split Registry & SHA256 Checksums
*(Populated programmatically during `CP0` by `pilot/cp0_write_registry.py`; do not hand-edit the table between the markers.)*

<!-- REGISTRY:BEGIN -->
*Written by `pilot/cp0_write_registry.py` from `results/cp0_splits_and_power.json` (generated `2026-12-02T15:23:02Z`); hashes recomputed and checked against `splits/SHA256SUMS.txt`. `MDE_80%` is analytical, in outcome units, order 1 / order 2. Arm 1A PacBio `_SMRT.gff` missingness on thinned duplexes: `0.0` (`1211/1211` present).*

| Pillar / Arm | Split | Manifest | `d_thin` (bp) | Post-Filter $N$ | SD(y) [σ²(y)] | `MDE_80%` o1 / o2 | Scan tier | CP0 abort rule | SHA256 | Seal Status | Source (JSON) |
|---|---|---|---:|---:|---:|---|---|---|---|---|---|
| **P1 Arm 1A** (`Psph` `CAGCN6CTC` duplexes, `y_diff`) | `DEV` | `splits/p1_dev_manifest.tsv` (arm `1A_Psph_hsdMSR`) | 500 | 1211 | 0.0918 [0.008427] | 0.02762 / 0.08432 | order1_and_1df_only | continue | `2c831aec316d9050a808193b3c09167282e2d07e5f199f722aa097720482d4ae` | `OPEN (CP0)` | `pillar1.arm_1a_Psph_CAGCN6CTC` |
| **P1 Arm 1B** (`Psph` WGA 9-mer residuals) | `DEV` | `splits/p1_dev_manifest.tsv` (arm `1B_Psph_WGA_A`) | 100 | 54392 | 0.12019 [0.0144456] | 0.00524 / 0.01626 | order1_order2_order3(min_exp=5) | continue | `2c831aec316d9050a808193b3c09167282e2d07e5f199f722aa097720482d4ae` | `OPEN (CP0)` | `pillar1.arm_1b_audit_caller_WGA` |
| **P1 Arm 1B** (`DC3000` WGA 9-mer residuals) | `VAL_DEV` | `splits/p1_val_dev_manifest.tsv` | 100 | 57854 | — | — | — | — | `12380cfc24294cf2966c5a66b1a422e9277acb2fdf9cef7be9e95a95b705d484` | `OPEN (CP1+)` | `pillar1.arm_1b_audit_caller_WGA.n_val_thinned` |
| **P1** (strains `BC`, `kp`) | `VAULT_FINAL` | `splits/p1_vault_final_manifest.tsv` (Zenodo keys + MD5 only) | — | not computed (sealed) | — | — | — | — | `4049f4976c2c947bf84f9d3660dad9a287682fe3d2ec04a34bea6e47d837b22e` | **`SEALED (POST-CP3)`** | — |
| **P2A** (`GSE95211` *E. coli* 3'-ends, raw TE) | `DEV` | `splits/p2a_dev_manifest.tsv` | 250 | 1348 | 0.3941 [0.155311] | 0.11351 / 0.34757 | order1_and_1df_only | continue | `69be3bde0d53943a92ee7ef0477ca9369d599142edd3391707b1dfbb2ef61490` | `OPEN (CP0)` | `pillar2a` |
| **P2A** (`GSE95211` *B. subtilis* blocks `mod 5 ∈ {0,1,2}`) | `VAL_DEV` | `splits/p2a_val_dev_manifest.tsv` | 250 | 874 | — | — | — | — | `ff267aad983f7a56ef93aa0f8a47578e4fffc0f18eb92b5ed405a9b37ff236c5` | `OPEN (CP1+)` | `pillar2a.n_val_nonvault_thinned` |
| **P2A** (*C. vibrioides*, *V. natriegens*) | `VAULT_FINAL` | `splits/p2a_vault_final_manifest.tsv` (GSM IDs only) | — | not computed (sealed) | — | — | — | — | `68f3bb5e5bf08108129ba217a84501f1750a5c52dff71d6026db5bfc127c6f77` | **`SEALED (POST-CP3)`** | — |
| **P2B** (`GSE154522` `ΔTE_NusA`, blocks `mod 5 ∈ {0,1}`) | `DEV` | `splits/p2b_dev_manifest.tsv` | 5000 (rule unsatisfied) | 201 | 0.2067 [0.042737] | 0.15176 / 0.4626 | DROP_N_LT_500 | **ABORT (dropped before CP1)** | `9ea87def6a6f367ba16a60b0eeed3ca2bfc2856a40f51130c9a6875cd9c5c39c` | `OPEN (CP0)` | `pillar2b` |
| **P2B** (`GSE154522` `mod 5 == 2`) | `VAL_DEV` | `splits/p2b_val_dev_manifest.tsv` | 5000 | 88 | — | — | — | — | `6df6a86e11be0d0304ca399afe34a561c404ca97961dd6656708c79ac1eb8ee9` | `OPEN (CP1+)` | `pillar2b.n_val_thinned` |
| **P2B** (*B. subtilis* blocks `mod 5 ∈ {3,4}`) | `VAULT_FINAL` | `splits/p2b_vault_final_manifest.tsv` (block rule only) | — | not computed (sealed) | — | — | — | — | `0875229b8e0af014e51af7c71142763dca0d43f33187e1226b1f6e366b418360` | **`SEALED (POST-CP3)`** | — |

Pillar 1 `VAL_DEV` holds Arm 1B rows only: no `DC3000` Type I motif rows for Arm 1A replication were defined in `CP0`.
<!-- REGISTRY:END -->

---

## 3. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
