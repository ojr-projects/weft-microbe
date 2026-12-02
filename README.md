# WEFT-Microbe *(Closed at `CP1` — See [`KILL_REPORT.md`](KILL_REPORT.md))*

**Bacterial Methylation Flanking Epistasis, Basecaller Auditing & Bacterial RNA 3'-End Structure**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01, audited across Passes 0–3 (`docs/audit/AUDIT_LOG.md`), and **closed cleanly at `CP1` on 2026-12-02** with zero Stage-2 Rust engineering and `VAULT_FINAL` permanently sealed. See [`KILL_REPORT.md`](KILL_REPORT.md).*

---

## Overview
- **Stage-1 Scope (`CP0`–`CP1`):** Two anchored pillars only — **Pillar 1** (Bacterial 6mA flanking epistasis + `audit-caller` pivot) and **Pillar 2** (Bacterial RNA 3'-end structure, NusA perturbation & `RNAfold` residual audit).
- **Stage-1 Engine (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` binary (`${WEFT_BIN:-data/weft_target/release/weft}`, compiled `--locked` from read-only `../WEFT` @ `587df09`; ZERO Rust forks in Stage 1) + Python extractors enforcing duplex palindrome collapse, ACF-driven spatial thinning (`d_thin`), `bact_k50_mask`, and `(CDS_frame × local_GC_bin × replichore)` stratification + O.J.R.-exempted Gate 3A structural contrast permutation driver.
- **Stage-2 Engine (`CP2+`, strictly gated on `CP1` survival):** Shared `weft-core` extensions (`--rc-sym`, `--block-col`, optional `L <= 128`, structural post-processor) built only for passing pillars.
- **Verified Public Datasets (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.json`):**
  - **Pillar 1:** `Zenodo 15165726` (companion repo `LuBeifang/TGS-comparison-for-bacteria-6mA` links to `PRJNA1119015` / `Dorado 0.5.0`; pore chemistry not stated on the Zenodo record): `DEV` `{Psph, k12}` (`1,800.24 MB`), `VAL_DEV` `{DC3000}` (`610.73 MB`), `VAULT_FINAL` `{BC, kp}` (`1,561.36 MB`, sealed).
  - **Pillar 2A (`Rend-seq`):** `GEO GSE95211` (*E. coli* `DEV`; *B. subtilis* non-vault blocks `VAL_DEV`; *C. vibrioides* + *V. natriegens* `VAULT_FINAL`).
  - **Pillar 2B (`Term-seq` NusA Perturbation):** `GEO GSE154522` (coverage + peaks for `TE` calculation) + `GEO GSE67058` (`GSE67058_terminators.txt.gz` published `Δ%T`), split by disjoint 100-kb blocks on *B. subtilis* 168.
  - **`CP0` Null Genomes:** RefSeq *S. coelicolor* (72% GC), *E. coli* MG1655 (51% GC), *B. subtilis* 168 (43.5% GC, non-vault blocks), *C. difficile* 630 (29% GC), *M. capricolum* (24% GC).
- **Compute Policy:** Stage 1 runs locally (`<= 12T / 1h` ceiling, `< 15 GB` scratch). Any job exceeding local ceilings escalates to an AWS EC2 spot box.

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
