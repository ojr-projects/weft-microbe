# WEFT-Microbe

**Microbiome Epigenomics, Basecaller Auditing, Non-CRISPR Phage Defense Evasion & Bacterial RNA Structure (Home-Turf Flagship)**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 under the cross-model adversarial auditing Meta-Plan (`docs/META_PLAN.md`).*

---

## Overview
- **Portfolio Blueprint Score:** `8.0 / 10` (see [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md))
- **Stage-1 Engine (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` binary + Python `modkit`/`Term-seq`/`DefenseFinder` CDS-frame×GC×replichore extractor (ZERO Rust forks in Stage 1)
- **Stage-2 Engine (`CP2+`, gated on `CP1` survival):** Shared `~/code/weft-core` crate + `L <= 128`, `--rc-sym` duplex palindrome collapse, `--block-col` circular-chromosome perms, small-`N` Tarone guard (orders 1–2), structural clique/anti-diagonal post-processor
- **Primary Public Datasets:** `Nanomotif` benchmark (`PRJEB74343`, Zenodo `10964193`), `MicrobeMod` (`PRJNA1037563`), Tourancheau/Fang Native-vs-WGA `nanodisco`, paired ONT R10.4.1 + PacBio HiFi ZymoBIOMICS + REBASE, `Rend-seq` (`GSE95211`), Storz/Babitzke `Term-seq` (`GSE147611`, `WT vs ΔnusA/Δrho`), *B. thetaiotaomicron*, non-CRISPR `IMG/VR` × `GTDB` × `DefenseFinder`
- **Compute Policy:** Stage 1: Local (`<= 12T / 1h` on pre-called bedMethyl/Rend-seq/Term-seq tables). Stage 2 raw ONT POD5 Dorado re-basecalling or bulk `IMG/VR`×`GTDB` sweeps (`> 15 GB` / GPU): **escalate to AWS spot box**.

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md)
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Running Audit Log:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (If Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_microbe_technical_report.pdf`)
2. Development & Process Report (`paper/weft_microbe_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP1`, closes cleanly with an honest 1-page `KILL_REPORT.md`.)*

## License
MIT (see [`LICENSE`](LICENSE)).
