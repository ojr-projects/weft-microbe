# Audit State & Debt Ledger — `WEFT-Microbe`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-microbe` (`WEFT-Microbe`)
- **Current Checkpoint:** `CP0` — **HALT reached** (completed 2026-12-02 by a Claude Opus stand-in implementer after Neon stopped mid-panel). `docs/audit/HANDOFF_CP0.md` written; named `CP0` commit pending (O.J.R.). NO `CP1` work until Claude Fable audits `CP0`.
- **AUDIT_DEBT:** `RED — HALT & REQUEST AUDIT` (checkpoint reached; estimator, LOC and open-steer triggers also exceeded — see counters; CP1 LOCKED)
- **Last Audited Commit:** `49efa3c` *(Pass 1 pre-CP0 reconfiguration check — 2026-12-02)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, read-only; compiled `--locked` to `${WEFT_BIN:-data/weft_target/release/weft}`)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM; `<= 12T / 1h`, `< 15 GB` scratch ceiling; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain strictly untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `6` (non-exempt) | `2` | **Over cap.** Exempt: 3 Gate 3A contrasts + perm driver (`p_adj_neg` output added). Non-exempt: 9-mer EB lookup; ACF `d_thin` selector; analytical `MDE_80%`; 3-mer/dinucleotide+GC OLS baseline; MFE+U-tract OLS baseline; real-outcome circular-shift null |
| Core statistical / evaluation LOC added since last audit | `2309` | `500` | **Over cap.** Non-blank, non-comment lines in new `pilot/` files; written by `pilot/cp0_loc_count.py` → `results/cp0_loc_count.json` (`core_stat_eval_loc_new`; I/O `io_bookkeeping_loc_new` = 336) |
| Distinct real-data discovery / benchmark tables since last audit | `2` | `3` | Zero discovery tables. Benchmark/baseline: `results/cp0_baselines.md` (9-mer, 3-mer, MFE+U-tract) and the diagnostics block of `results/cp0_splits_and_power.md` (9-mer R², `GSE67058` r) |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `9` | `1` | 9 `[BLOCKING]` steers (Steers 1–6, 10, 14, 15) awaiting `CP0` execution & verification at `HANDOFF_CP0.md`; 5 closed at Pass 1, 1 waived |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | Pass 1 tightened/restricted claims only |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning & scope audit | `AUDITED` | `82c69ba` | `docs/audit/AUDIT_LOG.md` |
| **`Pass 1`** | Pre-`CP0` reconfiguration check (5 closed, 2 new, `CP0` start authorized) | `AUDITED` | `49efa3c` | `docs/audit/AUDIT_LOG.md` |
| **`CP0`** | Live data verification, `bact_k50_mask`, ACF thinning, 3-way splits, null panel & `MDE_80%` | `HALT — AUDIT REQUESTED` (commit pending) | — | `docs/audit/HANDOFF_CP0.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Gates 1 & 3 only) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | CP0 null panel needs block perm / toggle-off oracle-fails / all modes | CP0 run (`results/cp0_null_panel.md`): passing arm OK in 129/129 cells; dropped-strata, duplex-duplication, identical-copy oracles fail; `--no-center-strata` does NOT fail | `OPEN` | — |
| 2 | 0 | `[BLOCKING]` | Dependent rows: both-strand palindromic sites and overlapping windows | Duplex collapse fixed (+11 partner); duplication oracle fails; shifted-overlap and unthinned real-outcome oracles do NOT fail | `OPEN` | — |
| 3 | 0 | `[BLOCKING]` | Gate 3 unified definition, contrast math/null, antisense fix (**O.J.R. debt-cap exception for 3 contrasts + perm driver**) | Driver null run on genome-wide + intergenic splits (no inflated cell); `p_adj_neg` added; antisense window construction for CP1 still undefined | `OPEN` | — |
| 4 | 0 | `[BLOCKING]` | Split plan consistency & zero vault overlap | Hashes, post-filter N, SD/σ², `MDE_80%` in `splits/SPLIT_PROTOCOL.md` §2 (script-written) | `OPEN` | — |
| 5 | 0 | `[BLOCKING]` | Live dataset verification & file-level checks | Extended `pilot/cp0_verify_datasets.py` ran live (headers, contigs, programmatic subset sizes, companion repos); dropped `ecoli` 980-2 & unverified chemistry/journal text | `OPEN` | — |
| 6 | 0 | `[BLOCKING]` | Gate 1 contrast, missed-call control, per-strain rules, Arm 1B anchors & `MDE_80%` abort | Variance/`MDE_80%` measured; Arms 1A/1B pass abort rules; PacBio missingness reported | `OPEN` | — |
| 7 | 0 | `[BLOCKING]` | Gate 2 undefined and contradicts positioning | Gate 2 deleted | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 8 | 0 | `[BLOCKING]` | Gate 4 not an anchored problem (**O.J.R.: CRISPR-spacer host labels permitted**) | Gate 4 removed from Stage 1 | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 9 | 0 | `[WAIVED — O.J.R.]` | No track-level Go / Pivot / Kill rule in `ROADMAP.md` (waived as fussy, 2026-12-02) | Waived; not re-litigated | `WAIVED (O.J.R.)` | — |
| 10 | 0 | `[BLOCKING]` | Bacterial mappability mask & replichore rules | Mask fixed to the pre-registered overlapping-50-mer rule; brute-force check 600/600 (`results/cp0_prep_checks.md`) | `OPEN` | — |
| 11 | 0 | `[WORDING]` | Claims ahead of evidence in blueprint / README | Premature claims stripped | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 12 | 0 | `[WORDING]` | Stage boundaries inconsistent between blueprint and roadmap | Aligned to `CP0`–`CP4` | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 13 | 0 | `[WORDING]` | Path and housekeeping inconsistencies | Fixed log path & repo-relative/env paths | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 14 | 1 | `[BLOCKING]` | 5-kb thinning caps `N` below 2,000 floor; Arm 1B 9-mer fit/test split | ACF measured; rule met for 1A/1B/2A, unmet for 2B (dropped); small-lag ACF estimates have SE up to ±0.41 | `OPEN` | — |
| 15 | 1 | `[BLOCKING]` | Sub-gate 3B lacks coverage in `GSE188366`, unadjusted 3 mutants, no baseline/order spec | `ΔTE_NusA` derived; Sub-gate 3B **dropped at CP0** by abort rule | `OPEN` | — |
