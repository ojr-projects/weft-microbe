# Audit State & Debt Ledger — `WEFT-Microbe`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-microbe` (`WEFT-Microbe`)
- **Current Checkpoint:** `CP1` — **HALT reached (2026-12-02)** (`docs/audit/HANDOFF_CP1.md` written; named `CP1` commit pending O.J.R.). **Outcome:** Gate 3 = **HARD KILL** (`3A FAIL`, `3B ABORTED AT CP0`, `3C FAIL`); Gate 1 = **`PIVOT_PASS_ARM_1B`** (`Arm 1A FAIL` 2/3, `Arm 1B PASS` `ΔR² = +0.443` on Steer 16-fixed baseline). NO `CP2` work until Claude Fable full `CP1` audit + O.J.R. Go/Pivot/Kill sign-off.
- **AUDIT_DEBT:** `RED — HALT & REQUEST AUDIT` (`CP1` checkpoint reached; full audit mode resumes at `HANDOFF_CP1.md`; `CP2` LOCKED)
- **Last Audited Commit:** `b7d2ff0` *(Pass 2 `CP0` fast summary audit — 2026-12-02; O.J.R. waived non-failing oracle-fail arms and `CP0` debt-cap overrun to proceed to `CP1` after resolving Steers 3, 4, 16, 17, 18)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, read-only; compiled `--locked` to `${WEFT_BIN:-data/weft_target/release/weft}`)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM; `<= 12T / 1h`, `< 15 GB` scratch ceiling; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain strictly untouched until `CP3` is signed off!)*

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
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Gate 3 `KILL`; Gate 1 `PIVOT_PASS_ARM_1B`) | `HALT — AUDIT REQUESTED` (commit pending) | — | `docs/audit/HANDOFF_CP1.md` |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls (`audit-caller` only if Go) | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | CP0 null panel needs block perm / toggle-off oracle-fails / all modes | Closed at Pass 2; non-failing oracle-arm part `[WAIVED — O.J.R.]` | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 2 | 0 | `[BLOCKING]` | Dependent rows: both-strand palindromic sites and overlapping windows | Closed at Pass 2; shifted-overlap part `[WAIVED — O.J.R.]` | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 3 | 0 | `[BLOCKING]` | Gate 3 unified definition, contrast math/null, antisense fix (**O.J.R. debt-cap exception for 3 contrasts + perm driver**) | Antisense clause dropped from kill rule pre-`CP1`; matched intergenic bg coded in `pilot/cp1_gate3.py`; Gate 3 KILLED | `OPEN` | — |
| 4 | 0 | `[WORDING]` | Split plan consistency & zero vault overlap (downgraded to `[WORDING]` at Pass 2) | Fixed `GSE95211_RAW.tar` wording ("never extracted or opened") in `ROADMAP.md` & `splits/SPLIT_PROTOCOL.md` | `OPEN` | — |
| 5 | 0 | `[BLOCKING]` | Live dataset verification & file-level checks | Carried forward from Pass 2 to full `CP1` audit | `OPEN` | — |
| 6 | 0 | `[BLOCKING]` | Gate 1 contrast, missed-call control, per-strain rules, Arm 1B anchors & `MDE_80%` abort | Carried forward from Pass 2 to full `CP1` audit; Arm 1A KILLED, Arm 1B PASSED | `OPEN` | — |
| 7 | 0 | `[BLOCKING]` | Gate 2 undefined and contradicts positioning | Gate 2 deleted | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 8 | 0 | `[BLOCKING]` | Gate 4 not an anchored problem (**O.J.R.: CRISPR-spacer host labels permitted**) | Gate 4 removed from Stage 1 | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 9 | 0 | `[WAIVED — O.J.R.]` | No track-level Go / Pivot / Kill rule in `ROADMAP.md` (waived as fussy, 2026-12-02) | Waived; not re-litigated | `WAIVED (O.J.R.)` | — |
| 10 | 0 | `[BLOCKING]` | Bacterial mappability mask & replichore rules | Accepted for now at Pass 2; carried to full `CP1` audit | `OPEN` | — |
| 11 | 0 | `[WORDING]` | Claims ahead of evidence in blueprint / README | Premature claims stripped | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 12 | 0 | `[WORDING]` | Stage boundaries inconsistent between blueprint and roadmap | Aligned to `CP0`–`CP4` | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 13 | 0 | `[WORDING]` | Path and housekeeping inconsistencies | Fixed log path & repo-relative/env paths | `VERIFIED_CLOSED (Fable)` | `49efa3c` |
| 14 | 1 | `[BLOCKING]` | 5-kb thinning caps `N` below 2,000 floor; Arm 1B 9-mer fit/test split | Closed at Pass 2; enforcement moved to Steer 17 | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 15 | 1 | `[BLOCKING]` | Sub-gate 3B lacks coverage in `GSE188366`, unadjusted 3 mutants, no baseline/order spec | Sub-gate 3B aborted at `CP0`; closed (moot) at Pass 2 | `VERIFIED_CLOSED (Fable)` | `b7d2ff0` |
| 16 | 2 | `[BLOCKING]` | Arm 1B baseline built on wrong `k12` ref (`NC_000913.3` vs `.2`) | Fixed to `NC_000913.2` + `>=99.9%` base-match assertions in all Dorado/SMRT loaders; `CP0` P1 re-run (`R²`: `0.1373`/`0.1283`) | `OPEN` | — |
| 17 | 2 | `[BLOCKING]` | Scan tiers not enforced in code; 3C/1A wording contradicts order-1 tier | `enforce_scan_tier()` in `cp1_gate1.py` & `cp1_gate3.py`; `ROADMAP.md`/`BLUEPRINT.md` reworded to order-1 | `OPEN` | — |
| 18 | 2 | `[BLOCKING]` | Any-order FWER ~0.10; Arm 1B untested at deployment `N` and order | Divided `0.05` by `n_orders` (`0.025` for 1B `max_order=2`); ran 50-rep shuffled null at `N=54,392` (union `0.10 [0.033, 0.218]`) | `OPEN` | — |
