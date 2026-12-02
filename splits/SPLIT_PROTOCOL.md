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
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):**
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
*(Populated programmatically during `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Pillar / Arm | Split | Role | Manifest Path | `d_thin` (bp) | Post-Filter $N$ | `MDE_80%` | Deterministic Rule | SHA256 | Seal Status |
|---|---|---|---|---:|---:|---:|---|---|---|
| **Pillar 1** (6mA, Zenodo `15165726`) | `DEV` | Gate 1A (`Psph`) & 1B (`k12`→`Psph`) | `splits/p1_dev_manifest.tsv` *(CP0)* | — | — | — | Strains `{Psph, k12}` | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 1** (6mA, Zenodo `15165726`) | `VAL_DEV` | Gate 1A rep & 1B held-out `ΔR²` | `splits/p1_val_dev_manifest.tsv` *(CP0)* | — | — | — | Strain `{DC3000}` | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 1** (6mA, Zenodo `15165726`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p1_vault_final_manifest.tsv` *(CP0)* | — | — | — | Strains `{BC, kp}` (file list/MD5 only; unopened) | `TBD (CP0)` | **`SEALED (POST-CP3)`** |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `DEV` | Gate 3A & 3C baseline fit | `splits/p2a_dev_manifest.tsv` *(CP0)* | — | — | — | Species `{E. coli MG1655}` | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `VAL_DEV` | Cross-species `RNAfold` `ΔR²` | `splits/p2a_val_dev_manifest.tsv` *(CP0)* | — | — | — | `{B. subtilis 168}` blocks `mod 5 ∈ {0,1,2}` + 5-kb buf | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 2A** (`Rend-seq`, `GSE95211`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p2a_vault_final_manifest.tsv` *(CP0)* | — | — | — | Species `{C. vibrioides, V. natriegens}` | `TBD (CP0)` | **`SEALED (POST-CP3)`** |
| **Pillar 2B** (`Term-seq`, `GSE154522`/`GSE67058`) | `DEV` | Gate 3B (`ΔTE_NusA`) | `splits/p2b_dev_manifest.tsv` *(CP0)* | — | — | — | `NC_000964.3` blocks `mod 5 ∈ {0,1}` + 5-kb buf | `TBD (CP0)` | `OPEN (CP0)` |
| **Pillar 2B** (`Term-seq`, `GSE154522`/`GSE67058`) | `VAL_DEV` | Gate 3B rep & held-out `ΔR²` | `splits/p2b_val_dev_manifest.tsv` *(CP0)* | — | — | — | `mod 5 == 2` (`GSE154522`) + `mod 5 ∈ {0,1,2}` (`GSE67058`) | `TBD (CP0)` | `OPEN (CP1+)` |
| **Pillar 2B** (`Term-seq`, `GSE154522`/`GSE67058`) | `VAULT_FINAL` | Single-shot final confirmation | `splits/p2b_vault_final_manifest.tsv` *(CP0)* | — | — | — | `NC_000964.3` blocks `mod 5 ∈ {3,4}` + 5-kb buf | `TBD (CP0)` | **`SEALED (POST-CP3)`** |

---

## 3. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
