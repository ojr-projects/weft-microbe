# Audit State & Debt Ledger — `WEFT-Microbe`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-microbe` (`WEFT-Microbe`)
- **Current Checkpoint:** `CP1` — **`CLOSED / ARCHIVED AT CP1` (2026-12-02)** (Pass 3 audit completed @ `34cff21`; O.J.R. closed track cleanly via [`KILL_REPORT.md`](KILL_REPORT.md)). **Outcome:** Gate 3 = **HARD KILL**; Arm 1A = **FAIL**; Arm 1B = **PASS by rule, CLOSED** (log-additive G-content scale effect `R² = 0.457` per Pass 3 audit; too niche for Stage-2 Rust engineering).
- **AUDIT_DEBT:** `ARCHIVED — TRACK CLOSED AT CP1` (no Stage-2 work; `CP2`–`CP4` cancelled)
- **Last Audited Commit:** `34cff21` *(Pass 3 `CP1` full kill-gate audit — 2026-12-02)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, read-only; never forked)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM)
- **VAULT_FINAL Status:** `SEALED — NEVER OPENED` *(Permanently unopened for this closed track)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `0` | `2` | `CP0` overrun waived by O.J.R.; `CP1` uses frozen `weft v1.0.0` + exempted Gate 3A driver + existing OLS baselines only |
| Core statistical / evaluation LOC added since last audit | `~850` | `500` | **Over cap** (`pilot/cp1_gate1.py` + `pilot/cp1_gate3.py` orchestration & evaluation; `CP1` halt reached) |
| Distinct real-data discovery / benchmark tables since last audit | `2` | `3` | `results/cp1_gate1.md` (Arms 1A & 1B) and `results/cp1_gate3.md` (Sub-gates 3A & 3C) |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `7` | `1` | Steers 3, 4, 16, 17, 18 addressed in `CP1` code/docs + Steers 5, 6 carried forward from Pass 2 fast audit; awaiting Fable full `CP1` audit |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | Only kill/pivot gate verdicts recorded |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning & scope audit | `AUDITED` | `82c69ba` | `docs/audit/AUDIT_LOG.md` |
| **`Pass 1`** | Pre-`CP0` reconfiguration check (5 closed, 2 new, `CP0` start authorized) | `AUDITED` | `49efa3c` | `docs/audit/AUDIT_LOG.md` |
| **`CP0`** | Live data verification, `bact_k50_mask`, ACF thinning, 3-way splits, null panel & `MDE_80%` | `FAST-AUDITED (Pass 2)` | `b7d2ff0` | `docs/audit/HANDOFF_CP0.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Gate 3 `KILL`; Arm 1A `FAIL`; Arm 1B `PASS` rule, closed) | `AUDITED — CLOSED AT CP1` | `34cff21` | `KILL_REPORT.md` |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `CANCELLED (closed at CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `CANCELLED (closed at CP1)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `CANCELLED (closed at CP1)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | CP0 null panel needs block perm / toggle-off oracle-fails / all modes | Closed at Pass 2; non-failing oracle-arm part `[WAIVED — O.J.R.]` | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 2 | 0 | `[BLOCKING]` | Dependent rows: both-strand palindromic sites and overlapping windows | Closed at Pass 2; shifted-overlap part `[WAIVED — O.J.R.]` | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 3 | 0 | `[BLOCKING]` | Gate 3 unified definition, contrast math/null, antisense fix | Closed at Pass 3 | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 4 | 0 | `[WORDING]` | Split plan consistency & zero vault overlap | Closed at Pass 3 | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 5 | 0 | `[BLOCKING]` | Live dataset verification & file-level checks | Closed at Pass 3 | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 6 | 0 | `[BLOCKING]` | Gate 1 contrast, missed-call control, per-strain rules, Arm 1B anchors & `MDE_80%` abort | Closed at Pass 3 (moot for 1A) | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 7 | 0 | `[BLOCKING]` | Gate 2 undefined and contradicts positioning | Gate 2 deleted | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 8 | 0 | `[BLOCKING]` | Gate 4 not an anchored problem (**O.J.R.: CRISPR-spacer host labels permitted**) | Gate 4 removed from Stage 1 | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 9 | 0 | `[WAIVED — O.J.R.]` | No track-level Go / Pivot / Kill rule in `ROADMAP.md` (waived as fussy, 2026-12-02) | Waived; not re-litigated | `WAIVED (O.J.R.)` | — |
| 10 | 0 | `[BLOCKING]` | Bacterial mappability mask & replichore rules | Accepted (not re-run); track closed at `CP1` | `CLOSED_AT_ARCHIVE` | `34cff21` |
| 11 | 0 | `[WORDING]` | Claims ahead of evidence in blueprint / README | Premature claims stripped | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 12 | 0 | `[WORDING]` | Stage boundaries inconsistent between blueprint and roadmap | Aligned to `CP0`–`CP4` | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 13 | 0 | `[WORDING]` | Path and housekeeping inconsistencies | Fixed log path & repo-relative/env paths | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 14 | 1 | `[BLOCKING]` | 5-kb thinning caps `N` below 2,000 floor; Arm 1B 9-mer fit/test split | Closed at Pass 2 | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 15 | 1 | `[BLOCKING]` | Sub-gate 3B lacks coverage in `GSE188366`, unadjusted 3 mutants, no baseline/order spec | Sub-gate 3B aborted at `CP0`; closed at Pass 2 | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 16 | 2 | `[BLOCKING]` | Arm 1B baseline built on wrong `k12` ref (`NC_000913.3` vs `.2`) | Closed at Pass 3 | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 17 | 2 | `[BLOCKING]` | Scan tiers not enforced in code; 3C/1A wording contradicts order-1 tier | Closed at Pass 3 | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 18 | 2 | `[BLOCKING]` | Any-order FWER ~0.10; Arm 1B untested at deployment `N` and order | Closed at Pass 3 (caveat noted in `KILL_REPORT.md`) | `VERIFIED_CLOSED (Fable)` | `34cff21` |
| 19 | 3 | `[BLOCKING]` | "G×G epistasis" / "222 interactions" not supported (log-additive `R²=0.457`) | Removed epistasis/interaction claims from `KILL_REPORT.md`, `HANDOFF_CP1.md`, `ROADMAP.md`, `AUDIT_STATE.md` | `ADDRESSED_AT_ARCHIVE` | — |
| 20 | 3 | `[BLOCKING]` | Headline `ΔR²=+0.443` overstates gain over simple G-content / log-additive baselines | Qualified alongside log-additive `R²=0.457` and cubic G-count `0.373` in `KILL_REPORT.md`, `HANDOFF_CP1.md`, `ROADMAP.md` | `ADDRESSED_AT_ARCHIVE` | — |
| 21 | 3 | `[BLOCKING]` | Ad-hoc terminal diagnostic numbers (`0.43364`, `+0.0830`, etc.) had no script/JSON | Deleted all ad-hoc numbers from `HANDOFF_CP1.md` and `ROADMAP.md` | `ADDRESSED_AT_ARCHIVE` | — |
| 22 | 3 | `[WORDING]` | Mechanism and generality claims for Arm 1B went past evidence | Restricted strictly to measured *P. syringae* WGA plus-strand A sites in `KILL_REPORT.md` & `HANDOFF_CP1.md` | `ADDRESSED_AT_ARCHIVE` | — |
| 23 | 3 | `[WORDING]` | Report Gate 3 kill as a limit of fixed-offset method, not biology; note 3C cross-species `r` | Incorporated explicitly in `KILL_REPORT.md`, `HANDOFF_CP1.md`, `ROADMAP.md` | `ADDRESSED_AT_ARCHIVE` | — |
| 24 | 3 | `[WORDING]` | Say "chosen `max_order=2`" (not pre-named) and "inconclusive at 50 reps" for Steer 18 null | Updated in `KILL_REPORT.md`, `HANDOFF_CP1.md`, `ROADMAP.md` | `ADDRESSED_AT_ARCHIVE` | — |
