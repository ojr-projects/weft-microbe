# Master Roadmap & Kill-Gate Registry — `WEFT-Microbe`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** Initial repository scaffold complete (`CP0` not yet started).
> - **AUDIT_DEBT:** `GREEN` (see `AUDIT_STATE.md`).
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` & `/home/oliver/code/WEFT/data/` (check before downloading anything!).
> - **Standing Rule:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

### Post-Chimera `CP0` / `CP1` Restructure (2026-12-01)
- **Avoid 3-Way Sample-Size Collapse on `Rend-seq`/`Term-seq`:** Do **not** chop a single ~3,000-terminator *E. coli* genome into 3 splits (`DEV` ~1,000 would be underpowered in 9-df `L=64`!). Instead: (a) use a tight terminator window (`L <= 40`, `-35..+5`) + **1-df signed `WC+GU` + `GU-vs-AC` RNA-strandedness** contrast, AND (b) use **species-level holdout** (*E. coli* + *B. subtilis* `DEV`/`VAL_DEV` → *B. thetaiotaomicron* + *L. monocytogenes* `VAULT_FINAL`).
- **Anti-Saturation Geometric Gate (Gate 3):** Replace raw "`>= 10` anti-diagonal pairs" with a strict **on-anti-diagonal vs. distance-matched off-anti-diagonal (`WC+GU`) enrichment contrast** + dominant `WC+GU` & `GU > AC` strandedness + 1-line distinct-3-mer/dinucleotide baseline.
- **`CP0` Post-Filter `N`, `MDE_80%` & Live Download Verification:** Verify direct URLs/throughput for `PRJEB74343` / `Zenodo 10964193`, `PRJNA1037563`, `GSE95211`, and Tourancheau WGA in `CP0`, and enforce no vs-background rescue if within-genome `Native vs WGA` or `WT vs ΔnusA` `dd` is null.

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [ ] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL`) **before inspecting any positive discovery data**.
- [ ] Verify shared local references (`/home/oliver/data/weft_shared/`) and stage minimal Stage-1 datasets (`<= 15 GB` local scratch; escalate larger downloads to AWS).
- [ ] Build & run the **real-genome exchangeable null panel + oracle-fail tests**:
  - Anti-HASTUR real bacterial exchangeable null panel across extreme GC (*Streptomyces* 72%, *E. coli* 51%, *B. theta* 43%, *C. difficile*/*Mycoplasma* 25–29%) at every `N ∈ {25, 50, 100, 500, 2000, 20000}` + CDS/intergenic imbalance + 5-kb clustering (unstratified/Wald `z` MUST fail `> 50%`; stratified block-perm MUST hold `FWER <= 0.05` across all `N >= 25`).
- [ ] Benchmark trivial baseline + comparator positive control (`docs/DEV_INSIGHTS.md` §3.5).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. triage before touching real positive data.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only)
- [ ] Execute Stage-1 smoke tests using **Frozen `WEFT v1.0.0` binary + Python `modkit`/`Term-seq`/`DefenseFinder` CDS-frame×GC×replichore extractor (ZERO Rust forks in Stage 1)**:
1. **Gate 1 (MTase Biology vs Basecaller Artifact):** Paired ONT ∩ PacBio ZymoBIOMICS + Native-vs-WGA `dd` (if `>90%` vanishes in WGA, pivot Pillar 1A strictly into `weft-microbe audit-caller`!).
2. **Gate 2 (Partial/Bipartite vs `Nanomotif`/`MicrobeMod`):** 10 dev MAG bins at `10x–20x` / `30–60%` mod.
3. **Gate 3 (`Rend-seq` `GSE95211` + `WT vs ΔnusA` + `RNAfold` audit):** `>= 10` calibrated WC stem pairs where `STREME` finds 0 + clean `ΔnusA` `dd` + `>= 3%` `R²` residual gain.
4. **Gate 4 (Non-CRISPR Phage Evasion `dd`):** Cognate depletion on `Defense+` vs `0` hits on `Defense-`.
- [ ] Evaluate every pre-registered Hard Kill Criterion in `docs/BLUEPRINT.md` honestly (zero moving goalposts!).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO:* Unlock Stage 2 below.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine: **Shared `~/code/weft-core` crate + `L <= 128`, `--rc-sym` duplex palindrome collapse, `--block-col` circular-chromosome perms, small-`N` Tarone guard (orders 1–2), structural clique/anti-diagonal post-processor**.
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; verify zero hard-coded branches and purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL`.
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_microbe_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_microbe_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md` (`CP0` ready).
- **2026-12-01 (Post-Chimera Update):** Added 6 universal `META_PLAN.md` §3.7 safeguards (`CP0` `N`/`MDE_80%`, mappability/repeat/3-mer baselines, anti-saturation geometric gate, live download check, first-line vault guard) + track-specific `CP0`/`CP1` restructures.
