# WEFT-Microbe

**Bacterial Methylation Flanking Epistasis, Basecaller Auditing & Bacterial RNA 3'-End Structure**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 and reconfigured 2026-12-02 following Pass 0 cross-model adversarial audit (`docs/audit/AUDIT_LOG.md`).*

---

## Overview
- **Stage-1 Scope (`CP0`–`CP1`, Post-Pass-0 Reconfiguration):** Two anchored pillars only — **Pillar 1** (Bacterial 6mA flanking epistasis + `audit-caller` pivot) and **Pillar 2** (Bacterial RNA 3'-end structure, `ΔnusA`/`Δrho` perturbation & `RNAfold` residual audit). *(De novo motif-calling F1 and unanchored phage restriction-site avoidance were removed from Stage 1.)*
- **Stage-1 Engine (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` binary (`${WEFT_BIN:-../WEFT/rust/target/release/weft}`, read-only; ZERO Rust forks in Stage 1) + Python extractors enforcing duplex palindrome collapse, 5-kb block thinning, `bact_k50_mask` uniqueness/repeat filtering, and `(CDS_frame × local_GC_bin × replichore)` stratification + O.J.R.-exempted Gate 3 structural contrast permutation driver.
- **Stage-2 Engine (`CP2+`, strictly gated on `CP1` survival):** Shared `weft-core` extensions (`--rc-sym`, `--block-col`, optional `L <= 128`, structural anti-diagonal/clique post-processor) built only for passing pillars.
- **Live-Verified Public Datasets (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json`):**
  - **Pillar 1:** `Zenodo 15165726` (`PRJNA1119015`, 6 strains: Dorado R10.4.1 WT + WGA + `Psph ΔhsdMSR` Type I KO + paired PacBio SMRT).
  - **Pillar 2A (`Rend-seq`):** `GEO GSE95211` (*E. coli*, *B. subtilis*, *C. vibrioides*, *V. natriegens* — same assay across `DEV`/`VAL_DEV`/`VAULT_FINAL`).
  - **Pillar 2B (`Term-seq` Perturbations):** `GEO GSE188366` + `GSE154522` (*B. subtilis* WT vs `ΔnusA`/`ΔnusG`/`Δrho`).
  - **`CP0` Null Genomes:** RefSeq *S. coelicolor* (72% GC), *E. coli* MG1655 (51% GC), *B. subtilis* 168 (43.5% GC), *C. difficile* 630 (29% GC), *M. capricolum* (24% GC) — zero overlap with `VAULT_FINAL` species.
- **Compute Policy:** Stage 1 runs locally (`<= 12T / 1h` ceiling, `< 15 GB` scratch on selective pre-called tables). Any job exceeding local ceilings escalates to an AWS EC2 spot box.

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md)
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **Scientific Blueprint & Gate Specs:** [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Running Audit Log:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (Conditional on Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_microbe_technical_report.pdf`)
2. Development & Process Report (`paper/weft_microbe_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP1`, closes cleanly with an honest 1-page `KILL_REPORT.md`.)*

## License
MIT (see [`LICENSE`](LICENSE)).
