# Audit State & Debt Ledger — `WEFT-Microbe`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-microbe` (`WEFT-Microbe`)
- **Current Checkpoint:** `CP0` — Design Reconfiguration (Pass 0 Fixes), Live Data Verification, 3-Way Splits & Real-Genome Null-Oracle Lock
- **AUDIT_DEBT:** `RED — PASS 0 STEERS OPEN (CP0 reconfiguration applied; DO NOT enter CP1 or run positive discovery until Pass 0 steers & CP0 clear Claude Fable)`
- **Last Audited Commit:** `82c69ba` *(Pass 0 pre-CP0 planning audit — 2026-12-02)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, read-only; `${WEFT_BIN:-../WEFT/rust/target/release/weft}`)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM; `<= 12T / 1h`, `< 15 GB` scratch ceiling; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain strictly untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `0` | `2` | O.J.R. exception granted for the 3 Gate 3 contrasts + perm driver only |
| Core statistical / evaluation LOC added since last audit | `0` | `500` | `pilot/cp0_verify_datasets.py` is data-verification I/O only |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` | Zero positive discovery tables generated |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `12` | `1` | 9 `[BLOCKING]` + 3 `[WORDING]` from Pass 0 (doc reconfig applied; awaiting `CP0` execution & Fable verification) |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | Pass 0 reconfig tightened/downgraded claims only |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning & scope audit | `AUDITED (12 OPEN, 1 WAIVED)` | `82c69ba` | `docs/audit/AUDIT_LOG.md` |
| **`CP0`** | Reconfigured design, live data verification, 3-way splits & real-genome null-oracle lock | `IN_PROGRESS` | — | `docs/audit/HANDOFF_CP0.md` *(pending)* |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Gates 1 & 3 only) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Reconfig Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | CP0 null panel needs block permutation the binary lacks; oracle-fail uses a statistic the tool does not compute | Docs reconfigured (5-kb thinning + duplex collapse on frozen `weft v1.0.0`, toggle-off oracle-fails, all modes); `CP0` null script pending | `OPEN` | — |
| 2 | 0 | `[BLOCKING]` | Dependent rows: both-strand palindromic sites and overlapping windows | Mandated in Stage-1 extractor spec + oracle-fail spec; `CP0` implementation pending | `OPEN` | — |
| 3 | 0 | `[BLOCKING]` | Gate 3 defined twice; its contrasts need their own calibration. **O.J.R.: debt-cap exception granted for the three Gate 3 contrasts and their permutation driver only** | Unified (`L=40`, `-35..+5`), negative controls, held-out `VAL_DEV` `R²`, `BacTermFinder` restricted off training species; `CP0` perm driver & null pending | `OPEN` | — |
| 4 | 0 | `[BLOCKING]` | Split plan contradicts itself; vault species also used pre-CP3 | Unified per-pillar splits (`SPLIT_PROTOCOL.md`), zero vault overlap, same-assay vault species verified; `CP0` hashes, $N$, `MDE_80%` pending | `OPEN` | — |
| 5 | 0 | `[BLOCKING]` | Dataset accessions and descriptions not verified; several wrong | `pilot/cp0_verify_datasets.py` committed & executed (`results/cp0_dataset_verification.json`); docs updated to live-verified datasets | `OPEN` | — |
| 6 | 0 | `[BLOCKING]` | Gate 1 contrast mis-specified and cannot fail | Restated in `weft continuous` with `Psph ΔhsdMSR` KO + PacBio SMRT missed-call controls, explicit units, 9-mer baseline + kill condition for `audit-caller`; `CP0` variance/`MDE_80%` pending | `OPEN` | — |
| 7 | 0 | `[BLOCKING]` | Gate 2 undefined and contradicts positioning | Gate 2 deleted from Stage 1 across all docs (O.J.R. choice A1) | `OPEN` | — |
| 8 | 0 | `[BLOCKING]` | Gate 4 not an anchored problem. **O.J.R.: CRISPR-spacer-derived host labels are permitted**; rest of steer stands | Gate 4 removed from Stage 1 across all docs (O.J.R. choice A1) | `OPEN` | — |
| 9 | 0 | `[WAIVED — O.J.R.]` | No track-level Go / Pivot / Kill rule in `ROADMAP.md` (waived as fussy, 2026-12-02) | Waived; not re-litigated | `WAIVED (O.J.R.)` | — |
| 10 | 0 | `[BLOCKING]` | Mappability safeguard has no bacterial definition | Defined `bact_k50_mask` (50-mer self-uniqueness across both strands + GFF rRNA/tRNA/IS/prophage/repeat mask); `CP0` implementation pending | `OPEN` | — |
| 11 | 0 | `[WORDING]` | Claims ahead of evidence in blueprint / README | Premature claims stripped; hairpin recovery labeled positive control; ungrounded scores removed | `OPEN` | — |
| 12 | 0 | `[WORDING]` | Stage boundaries inconsistent between blueprint and roadmap | `BLUEPRINT.md` §2 & §5 aligned strictly to `ROADMAP.md` `CP0`–`CP4` gates | `OPEN` | — |
| 13 | 0 | `[WORDING]` | Path and housekeeping inconsistencies | Fixed `docs/audit/AUDIT_LOG.md` in `META_PLAN.md`; replaced `/home/oliver/...` with repo-relative / env paths; synced `AUDIT_STATE.md` | `OPEN` | — |
