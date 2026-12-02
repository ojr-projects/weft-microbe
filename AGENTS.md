# Implementer Charter (`AGENTS.md`) — `weft-microbe`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside `AUDIT_STATE.md` and `ROADMAP.md`.
> This repository is governed strictly by the **WEFT Master Meta-Plan** (`docs/META_PLAN.md`) and `docs/DEV_INSIGHTS.md`.

## 1. Track Identity & Scope
- **Track:** `WEFT-Microbe` — Bacterial Methylation Flanking Epistasis, Basecaller Auditing & Bacterial RNA 3'-End Structure
- **Blueprint:** `docs/BLUEPRINT.md` (competitive landscape, hypotheses, live-verified datasets, & pre-registered kill criteria)
- **Stage-1 Scope (Post-Pass-0 Reconfiguration, 2026-12-02):** Two anchored pillars only — **Gate 1** (6mA flanking epistasis + `audit-caller` pivot) and **Gate 3** (RNA 3'-end structure, `ΔnusA`/`Δrho` perturbation & `RNAfold` residual audit). Former Gates 2 and 4 are removed from Stage 1.
- **Stage-1 Engine Rule (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` binary (`${WEFT_BIN:-data/weft_target/release/weft}`, compiled `--locked` from read-only `../WEFT/rust` @ `587df09`) + Stage-1 Python extractors enforcing duplex palindrome collapse, ACF-driven spatial thinning (`d_thin`), `bact_k50_mask`, and `(CDS_frame × local_GC_bin × replichore)` stratification + O.J.R.-exempted Gate 3A structural contrast permutation driver (ZERO Rust forks in Stage 1).
- **Stage-2 Engine Rule (`CP2+`, ONLY after `CP1` clears):** Shared `weft-core` extensions (`--rc-sym`, `--block-col`, optional `L <= 128`, structural anti-diagonal/clique post-processor) built strictly for surviving pillars.

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR-Cas Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo. *(Per O.J.R. Pass 0 triage, host labels derived from CRISPR spacer matches do not breach this rule if ever used in future work.)*
2. **NEVER Mutate `../WEFT`:** Treat the sibling `WEFT` checkout (`v1.0.0`, commit `587df09`) as a strictly read-only frozen foundation. Invoke `${WEFT_BIN:-../WEFT/rust/target/release/weft}` directly during Stage 1 (if building locally, never alter tracked files in `../WEFT`).
3. **Reuse Shared Local Data (Never Re-Download):** Check `${WEFT_SHARED_DATA:-data/cache}` and any local shared reference cache before re-downloading genomes or datasets. Never commit raw downloads (`data/` is gitignored).
4. **Two-Vault Split Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Lock all three splits per pillar with SHA256 hashes in `splits/SPLIT_PROTOCOL.md` during `CP0`. Ensure zero overlap between `VAULT_FINAL` species/blocks and `CP0` nulls or pre-`CP3` discovery. **NEVER touch `VAULT_FINAL` for any reason until `CP3` is explicitly signed off.**
5. **Real-Genome Nulls Only:** Never claim calibration from synthetic/Markov nulls drawn from the method's own model. Every null panel MUST include **oracle-fail checks using the same `weft` binary with one safeguard toggled off** (`--no-center-strata`, dropped strata, `--factorial-pooled`, or uncollapsed/unthinned dependent rows), run in every mode used by Stage-1 gates on deployment-shaped units.
6. **Zero Hard-Coded Results & Committed Regenerating Scripts:** Every headline metric, table, diagnostic, and figure MUST be written programmatically by a committed runnable script (never quote ad-hoc terminal checks in handoffs!). Put the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
7. **Post-Chimera `CP0` Power, Mappability & Throughput Lock (`docs/META_PLAN.md` §3.7):** Before leaving `CP0`, (a) verify live download URLs, contents, sizes & transfer speeds via a committed script (`pilot/cp0_verify_datasets.py`); (b) compute exact post-filter `DEV` sample size $N_{\text{dev}}$, empirical $\sigma^2(y)$, and `MDE_80%` (avoid double-disjoint splitting unless $N_{\text{dev}} \ge 10{,}000$; never run blind 9-df whole-matrix scans at $N_{\text{dev}} < 2{,}000$); (c) enforce the bacterial mappability & repeat mask **`bact_k50_mask`** (exact 50-mer self-uniqueness across both strands + GFF exclusion of rRNA/tRNA/tmRNA/mobile_element/repeat_region/transposase/IS) in `CP0` for every vs-background arm; (d) run trivial baselines (9-mer empirical-Bayes lookup on `k12` WGA for Gate 1B; 1-line distinct-3-mer/dinucleotide + GC baseline and `RNAfold` MFE + U-tract for Gate 3) alongside WEFT in `CP1`; (e) require **on-structure vs. distance-matched off-structure enrichment** + dominant symmetry class (`WC+GU`, `GU > AC`) + negative controls for any geometric claim; and (f) **never** rescue a null within-study contrast using vs-background hits.

## 3. Cross-Model Adversarial Audit & `AUDIT_DEBT` Hard-Halt Law
You are the **Implementer (Gemini Neon)**. External read-only audits are performed by **Claude Fable**, orchestrated manually by **O.J.R.**

Check `AUDIT_STATE.md` before doing anything. You MUST flip **`AUDIT_DEBT` to `RED — HALT & REQUEST AUDIT`** and **STOP ADVANCING** immediately if **ANY** of these triggers fires:
1. A mandatory Checkpoint (`CP0`, `CP1`, `CP2`, `CP3`, or `CP4`) is reached; OR
2. Since the last audited commit hash, you have accumulated:
   - **`>= 2`** new statistical estimators / test modes *(O.J.R. Pass 0 exception: the three Gate 3 contrasts and their permutation driver are exempted from this cap; nothing else is exempted)*, OR
   - **`> 500` LOC** of core statistical / evaluation code, OR
   - **`>= 3`** distinct real-data discovery / benchmark result tables; OR
3. Any biological or methodological headline claim is added or upgraded in `ROADMAP.md`; OR
4. Any prior steer in `AUDIT_STATE.md` is still `OPEN` (neither `VERIFIED_CLOSED (Fable)` nor `WAIVED (O.J.R.)`).

**When `AUDIT_DEBT = RED`:**
- **FORBIDDEN:** Starting the next phase (`CP1+`), launching new discovery sweeps, building Stage-2 Rust code, or launching paid AWS sweeps.
- **REQUIRED:** (1) Cleanly commit your checkpoint (`git add <explicit paths>` — NEVER `git commit -a`!), (2) update `AUDIT_STATE.md`, (3) write a concise 1-page **`docs/audit/HANDOFF_CP<N>.md`** (commit hash, machine & repo-relative paths, changed + untouched files, claims-to-artifact ledger, oracle-fail proof, known weaknesses, and a **5-line copy-paste prompt for Claude Fable**), and (4) **WAIT for O.J.R. to pass back the audit pass**. Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`, and those tags bind you as written unless O.J.R. has overridden a steer (re-tagged it, or marked it `[WAIVED — O.J.R.]`) in `AUDIT_STATE.md`. Do not wait for O.J.R. to confirm each steer individually, and never treat a steer as waived on your own judgment.

## 4. Compute Ceiling & Mandatory AWS Escalation
- **Local Workstation Hard Ceiling:** Up to **12 CPU threads × 1 hour** locally (`< 12 GB` RAM, `< 15 GB` raw scratch; current checkout runs on macOS 10-core / 16 GB RAM, or WSL2 Ryzen 7900X / RTX 4070 `< 10 GB` VRAM). Never monopolize the local workstation for hours.
- **Escalate to an AWS EC2 Spot Box** (prompting O.J.R. to spin up/attach a box) whenever a job exceeds **12T × 1h**, needs **`> 10 GB` VRAM** or **`> 12 GB` RAM**, or downloads **`> 15 GB`** raw data. Always time 1 small unit first, report recommended instance class + estimated hours, keep all `.pem`/IPs strictly outside the repo (`~/.ssh/` / env vars), and never launch heavy paid AWS batches while `AUDIT_DEBT = RED`.

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.8)
- Never run `pkill -f` / `kill $(pgrep -f ...)` when the pattern matches its own command line; list PIDs with `[p]attern` first.
- Never `git commit -a`. Verify no staged blob exceeds `50 MB` before pushing. Keep local scratch lean (on WSL2, run `sudo fstrim -v /` after deleting multi-GB scratch).

## 6. End-of-Track Deliverables
- **If Killed at `CP1`:** Write a clean, honest 1-page `KILL_REPORT.md` documenting the exact falsification gate and stop.
- **If Surviving Through `CP4`:** Produce the **3-Artifact Release Trio** matching `WEFT v1.0.0`:
  1. Technical Report (`paper/weft_microbe_technical_report.pdf` + TeX/Markdown/tables),
  2. Development & Process Report (`paper/weft_microbe_process_report.pdf` — full Neon ↔ Fable audit account),
  3. Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, also acting as final equation-to-code audit).
