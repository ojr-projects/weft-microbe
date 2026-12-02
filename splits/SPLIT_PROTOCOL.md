# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Microbe`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery statistics. **`VAULT_FINAL` MUST remain strictly untouched until `CP3` is explicitly signed off.**
> **First-Line Vault Guard (`AGENTS.md` §2.6):** Every Stage-1/Stage-2 data parser MUST place the `VAULT_FINAL` exclusion guard as the **very first statement** inside its parsing loop.
> **Zero Vault Overlap Rule (Pass 0 Steer 4):** No species or genomic block assigned to `VAULT_FINAL` may appear in the `CP0` real-genome null panel or in any pre-`CP3` discovery/tuning run.

---

## 1. Per-Pillar Split Architecture (One Unambiguous Rule per Pillar / Sub-Arm)

### Pillar 1 — Bacterial 6mA Flanking Epistasis & Basecaller Auditing (`Zenodo 15165726`, Strain-Level Holdout)
All six strains share the exact same pre-called ONT R10.4.1 Dorado `.bed` (WT + WGA) and paired PacBio SMRT `.gff` data sources (`10.5281/zenodo.15165726`):
- **`DEV`:**
  - `Psph` (*Pseudomonas syringae* pv. *phaseolicola* 1448A — WT + WGA + `ΔhsdMSR` Type I KO, Dorado & PacBio SMRT)
  - `ecoli` (*Escherichia coli* 980-2 — WT + WGA Dorado, WT PacBio SMRT)
  - `k12` (*Escherichia coli* K-12 — WT + WGA Dorado)
- **`VAL_DEV`:**
  - `DC3000` (*Pseudomonas syringae* pv. *tomato* DC3000 — WT + WGA Dorado, WT PacBio SMRT)
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):**
  - `BC` (*Bacillus cereus* — cross-phylum Gram-positive; WT + WGA Dorado, WT PacBio SMRT)
  - `kp` (*Klebsiella pneumoniae* — WT + WGA Dorado, WT PacBio SMRT)

### Pillar 2A — Cross-Species RNA 3'-End Structure & `RNAfold` Residual Audit (`GEO GSE95211`, Species-Level Holdout, Same `Rend-seq` Assay)
All four species come from the exact same `Rend-seq` assay (`GSE95211_RAW.tar`, Lalanne et al. 2018):
- **`DEV`:** *Escherichia coli* K-12 MG1655 (`GSM2500131`, Gammaproteobacteria, ~51% GC)
- **`VAL_DEV`:** *Bacillus subtilis* 168 (`GSM2500127`, Firmicutes, ~43.5% GC)
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):**
  - *Caulobacter vibrioides* (`GSM2971251`, Alphaproteobacteria, ~67% GC)
  - *Vibrio natriegens* (`GSM2971249`, Gammaproteobacteria)

### Pillar 2B — Factor-Perturbation `WT vs ΔnusA / ΔnusG / Δrho` (`GEO GSE188366` + `GSE154522`, Disjoint Circular-Block Holdout in *B. subtilis* 168)
Because factor-perturbation `Term-seq` (`ΔnusA`, `ΔnusG`, `Δrho`) is a single-species *B. subtilis* 168 experiment, sites are partitioned by **disjoint 100-kb genomic blocks** (`block_id = floor(pos / 100_000)` on `NC_000964.3`) with **5-kb exclusion buffers** at every block boundary (`pos % 100_000 < 5_000` or `pos % 100_000 >= 95_000` excluded) so zero windows cross split boundaries:
- **`DEV`:** `block_id % 5 ∈ {0, 1}` (~40% of genome) in `GSE188366`
- **`VAL_DEV`:** `block_id % 5 == 2` (~20% of genome) in `GSE188366`, plus independent replication cohort `GSE154522` restricted strictly to `block_id % 5 ∈ {0, 1, 2}`
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** `block_id % 5 ∈ {3, 4}` (~40% of genome) across **both** `GSE188366` and `GSE154522` (excluded by line 1 of every parser until `CP3` clears)

### `CP0` Real-Genome Null Panel (Disjoint from All `VAULT_FINAL` Species)
- RefSeq genomes used strictly for null calibration: *Streptomyces coelicolor* A3(2) (`GCF_000203835.1`, ~72% GC), *Escherichia coli* K-12 MG1655 (`GCF_000005845.2`, ~51% GC), *Bacillus subtilis* 168 (`GCF_000009045.1`, ~43.5% GC), *Clostridioides difficile* 630 (`GCF_000009205.2`, ~29% GC), and *Mycoplasma capricolum* ATCC 27343 (`GCF_000012765.1`, ~24% GC).
- **Vault-Disjointness Check:** `{B. cereus, K. pneumoniae, C. vibrioides, V. natriegens}` $\cap$ `{S. coelicolor, E. coli, B. subtilis, C. difficile, M. capricolum}` = $\emptyset$. *(For `B. subtilis` 168 in Pillar 2B, `CP0` null runs on `B. subtilis` either use synthetic-label permutations on non-vault blocks `mod 5 ∈ {0, 1, 2}` or sequence-only RefSeq windows without touching any `GSE188366`/`GSE154522` `VAULT_FINAL` measurements.)*

---

## 2. Split Registry & SHA256 Checksums
*(Exact manifest paths, post-filter $N$, empirical $\sigma^2(y)$, `MDE_80%`, and SHA256 hashes to be populated programmatically by a committed `CP0` script before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Pillar / Arm | Split | Role | Manifest Path | Post-Filter $N$ | `MDE_80%` | Deterministic Rule | SHA256 | Seal Status |
|---|---|---|---|---:|---:|---|---|---|
| **Pillar 1** (6mA, Zenodo `15165726`) | `DEV` | Stage-1 Gate 1 & iteration | `splits/p1_dev_manifest.tsv` *(CP0)* | — | — | Strains `{Psph, ecoli, k12}` | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 1** (6mA, Zenodo `15165726`) | `VAL_DEV` | Internal replication / `audit-caller` $R^2$ | `splits/p1_val_dev_manifest.tsv` *(CP0)* | — | — | Strain `{DC3000}` | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 1** (6mA, Zenodo `15165726`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p1_vault_final_manifest.tsv` *(CP0)* | — | — | Strains `{BC, kp}` | `TBD (CP0)` | **`SEALED (POST-CP3)`** |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `DEV` | Stage-1 Gate 3A/3C & baseline fit | `splits/p2a_dev_manifest.tsv` *(CP0)* | — | — | Species `{E. coli MG1655}` | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `VAL_DEV` | Cross-species `RNAfold` $\Delta R^2$ & rep | `splits/p2a_val_dev_manifest.tsv` *(CP0)* | — | — | Species `{B. subtilis 168}` | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p2a_vault_final_manifest.tsv` *(CP0)* | — | — | Species `{C. vibrioides, V. natriegens}` | `TBD (CP0)` | **`SEALED (POST-CP3)`** |
| **Pillar 2B** (`Term-seq`, `GSE188366`/`GSE154522`) | `DEV` | Stage-1 Gate 3B (`ΔnusA`/`Δrho`) | `splits/p2b_dev_manifest.tsv` *(CP0)* | — | — | 100-kb blocks `mod 5 ∈ {0,1}`, 5-kb buffer | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 2B** (`Term-seq`, `GSE188366`/`GSE154522`) | `VAL_DEV` | Internal & cohort replication | `splits/p2b_val_dev_manifest.tsv` *(CP0)* | — | — | `mod 5 == 2` (`GSE188366`) + `mod 5 ∈ {0,1,2}` (`GSE154522`) | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 2B** (`Term-seq`, `GSE188366`/`GSE154522`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p2b_vault_final_manifest.tsv` *(CP0)* | — | — | 100-kb blocks `mod 5 ∈ {3,4}`, 5-kb buffer | `TBD (CP0)` | **`SEALED (POST-CP3)`** |

---

## 3. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
