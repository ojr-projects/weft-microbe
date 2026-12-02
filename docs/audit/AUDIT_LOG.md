# Running Cross-Model Adversarial Audit Log — `WEFT-Microbe`

*Maintained by External Auditor (Claude Fable) across Checkpoints `CP0`–`CP4`. Each steer is tagged `[BLOCKING]` or `[WORDING]` by the auditor; the tag stands unless O.J.R. overrides it or marks the steer `[WAIVED — O.J.R.]`.*

---

## Pass 0 — Pre-`CP0` scope and design pre-check (2026-12-02)

**Requested by:** O.J.R., before any `CP0` work starts. There is no `HANDOFF_CP0.md` yet; this pass audits the planning documents only.
**Commit audited:** `weft-microbe` @ `82c69ba`; frozen tool read at `WEFT` @ `587df09`.
**Outcome:** 10 `[BLOCKING]`, 3 `[WORDING]` as logged; after O.J.R. triage (below) 9 `[BLOCKING]`, 3 `[WORDING]`, 1 waived. As written, `CP0` cannot be passed with the frozen binary, three of the four `CP1` gates are undefined or cannot fail, and several dataset descriptions are wrong. None of this needs new science; it needs the plan narrowed and re-stated before the builder starts.

**Evidence marks used below.**
`[code]` = I read it in the Rust source or the repo documents myself.
`[agent-web]` = found and URL-checked by a research subagent in this pass; I did not re-open the URL. The builder must re-verify each of these in a committed `CP0` script before relying on it.
`[inference]` = reasoning or recalled literature, not checked.

### Steers

**Steer 1 `[BLOCKING]` — The `CP0` null-panel pass criterion needs a feature the frozen binary does not have, and its oracle-fail tests a statistic the tool does not compute.**
`ROADMAP.md` requires "stratified block-perm MUST hold `FWER <= 0.05`" under 5-kb clustering and "unstratified/Wald `z` MUST fail". `--block-col` is listed as Stage-2 work, and `rust/src` contains no block, cluster, circular-shift or Wald code at all (search of all nine source files returns nothing) `[code]`. All three modes permute single rows within strata (`perm.rs:540-547`, `1214-1220`) `[code]`.
Required before `CP0` starts: (a) restate the passing arm as something Stage 1 can actually run: either the binary's row-level permutation on rows that have been made exchangeable (see Steer 2), or a declared Python block-permutation driver, which then counts against the debt counters and must itself pass the panel; (b) define each oracle-fail as the *same binary with one safeguard switched off* (stratum column dropped, `--factorial-pooled`, `--no-center-strata`, or dependent rows left in), not a separate Wald statistic; (c) run the panel in every mode a gate uses (`continuous` and `factorial`, not only two-sample `discrete`) and on deployment-shaped units (motif-anchored sites with real per-site values permuted), not only tiled random windows.

**Steer 2 `[BLOCKING]` — Dependent rows: palindromic sites read on both strands and overlapping windows.**
The binary pushes rows as given, with no de-duplication and no reverse-complement collapse (`io.rs`, readers) `[code]`. `BLUEPRINT.md` §2B.2 itself says duplicated strands "violate permutation independence", yet §5 runs the gates on unmodified `v1.0.0`. Required: the Stage-1 extractor must collapse each palindromic site to one row per duplex and thin overlapping windows, this must be written into the `CP0` design, and the null panel must include an oracle-fail showing that leaving duplicated/overlapping rows in inflates the error rate.

**Steer 3 `[BLOCKING]` — Gate 3 has two contradictory definitions, and its contrasts cannot be calibrated from the binary's outputs.**
The post-Chimera block in `ROADMAP.md` replaces "`>= 10` anti-diagonal pairs" with an on- vs off-anti-diagonal contrast; the `CP1` list in the same file and `BLUEPRINT.md` §5 still carry the old criterion `[code]`. The window is given as `L <= 40` in one place and `-55..+5` in another; the binary asserts `L <= 64` (`pack.rs:55`) `[code]`.
The signed `WC+GU`, `GU-vs-AC` and on/off-diagonal contrasts are not outputs: `--dump-perm-max` writes only the per-order maximum (`io.rs:318-326`), and the built-in Watson–Crick summary is an anti-diagonal mean with no GU term and no p-value (`ipf.rs:357-369`) `[code]`. Each is a new estimator needing its own permutation calibration and null panel; three new estimators exceeds the debt cap of two.
Also: a research subagent's simulation suggests a fixed pair of offsets is a true base pair in only about 7% of 3'-anchored terminator windows, while the pooled band is trivially significant at `N ≈ 1,000` `[inference; script not saved]`. If so, per-pair detection is underpowered and the pooled test cannot fail.
Required: one frozen Gate 3 text in all documents; at most the number of new contrasts the debt cap allows (or an explicit O.J.R. exception); the gate contrast defined as complementary vs composition-matched non-complementary pairs at the same offsets, with antisense-strand and random-intergenic windows as negatives that must fail; "`STREME` finds 0" and "0 hits on WT-vs-WT" removed as pass conditions or backed by a power statement; "held-out `R²`" given a named held-out set and model (the binary reports in-sample values only). Any `BacTermFinder` residual audit must use only species outside that tool's training data, which reportedly includes the *E. coli* and *B. subtilis* sets planned for development `[agent-web]`.

**Steer 4 `[BLOCKING]` — The split plan contradicts itself and seals a species the plan also uses.**
`SPLIT_PROTOCOL.md` prescribes species-level holdout for Rend-seq/Term-seq and, a few lines later, odd/even 50-kb blocks for the same data. How *E. coli* and *B. subtilis* divide between `DEV` and `VAL_DEV` is not stated. *B. thetaiotaomicron* is a `VAULT_FINAL` species but also appears in the `CP0` null panel and in the blueprint's cross-phylum discovery contrasts `[code]`. No dataset is named for *L. monocytogenes*; a subagent found no Term-seq or Rend-seq for *B. thetaiotaomicron*, and only Term-seq (a different assay from the development data) for *L. monocytogenes* `[agent-web, search not exhaustive]`.
Required: one split rule per pillar with a separate registry row each; no species in both the vault and any pre-`CP3` analysis; vault data that exists, is the same assay as development data, and is live-verified; post-filter `N` per split and `MDE_80%` reported at `CP0`.

**Steer 5 `[BLOCKING]` — The "Verified Accessions" list is not verified.**
Reported by subagents `[agent-web]`: `GSE147611` is an *E. coli* RNET-seq study of σ70 pausing, not Term-seq; `GSE95211` holds WT, RNase mutants and one *B. subtilis* rho sample as WIG files, with no nusA mutant and no termination-efficiency table; the WT/nusA/rho Term-seq is a separate *B. subtilis*-only set (`GSE188366`) with no accession in our documents; the ZymoBIOMICS panel has no *Mycoplasma*, *Clostridium* or *Streptomyces* and spans roughly 33–66% GC, not 25–72%; the Tourancheau/Fang native-vs-WGA data is R9 chemistry needing raw-signal re-processing; `PRJEB74343` is mostly raw runs of 135–219 GB with no WGA library; `PRJNA1037563` exposes assemblies, with reads only in a 213 GB bucket. `ROADMAP.md`'s live-verification list also omits several datasets the gates depend on `[code]`.
Required: `CP0` must include a committed script that checks every dataset any gate uses (accession resolves, content matches the description, file form, size, transfer rate), and the blueprint heading and descriptions must be corrected to what that script finds. Candidate replacement to verify: Zenodo `15165726` (per-site 6mA calls for native and WGA in six strains, a Type I knockout, and PacBio files; chemistry not stated on the page) `[agent-web]`.

**Steer 6 `[BLOCKING]` — Gate 1 does not cancel what it claims to cancel, and it has no outcome that kills anything.**
WGA DNA is about 0% modified, so a native-vs-WGA contrast can only remove context-dependent false positives; context-dependent missed calls at truly methylated sites look identical to weaker methylation and are invisible in WGA `[inference]`. `weft factorial` accepts only 0/1 `cond` and `group` (`io.rs:149-150`) `[code]`, and a native-vs-WGA 2×2 has a near-empty "WGA, methylated" cell, so the `dd` named in the gate is degenerate; the workable form is `continuous` on per-site values. Per-site variance may also be small: Dam methylates nearly every `GATC` `[inference]`.
The gate cannot fail: survival in WGA counts as biology, and disappearance triggers a pivot to `audit-caller`, which has no kill criterion. "`r > 0.5`" and "`> 90%` vanishes" have no stated units or denominator.
Required: restate the contrast in a mode the binary supports; name the control for missed calls (fully methylated DNA, a methyltransferase knockout, or sign replication on the second platform); report the per-site variance and `MDE_80%` at `CP0` before any discovery run; define every threshold's units; give `audit-caller` its own pre-registered baseline (a 9-mer lookup table is the obvious one) and kill condition.

**Steer 7 `[BLOCKING]` — Gate 2 is undefined and contradicts the blueprint's own positioning.**
`BLUEPRINT.md` §1A says not to compete on de novo motif calling; Gate 2 is a motif-calling F1 comparison against `Nanomotif`, with no definition of how the tool produces an F1, truth taken from the comparator's own full-depth calls, and read-level downsampling of inputs far beyond the 15 GB local budget `[code + agent-web for sizes]`. Required: delete the gate, or replace it with a defined downstream question that fits Stage 1.

**Steer 8 `[BLOCKING]` — Gate 4 (phage defence evasion) is not an anchored problem and should not enter Stage 1 as written.**
Restriction-site avoidance is a genome-wide count question; the independent unit is the phage genome, so permuting window labels calibrates nothing relevant `[inference]`. This is the unanchored regime `DEV_INSIGHTS.md` §0 records as the predecessor's loss. "0 hits on `Defense-`" uses a null as a pass condition. Reported `[agent-web]`: `DefenseFinder` outputs system type and gene hits but no recognition sequence; only 7.2% of IMG/VR v4 viral genomes have any host lineage; 40.4% of its high-confidence host links come from CRISPR spacer matches; a 2018 large-scale study already found avoidance essentially confined to orthodox Type II systems and absent for Type I, against the blueprint's headline claim.
Required: remove Gate 4 from Stage 1, or re-specify it completely (anchor, unit, calibration, power on the control arm, non-CRISPR host evidence only). **Question for O.J.R.:** does using host labels derived from CRISPR spacer matches breach the zero-CRISPR standing rule?

**Steer 9 `[WAIVED — O.J.R.]` (logged by the auditor as `[BLOCKING]`) — There is no track-level Go / Pivot / Kill rule in `ROADMAP.md`.**
"`>= 2/4` gates" appears only in the blueprint scorecard. With a pivot attached to most gates, no stated combination of results ends the track. Required: after Steers 6–8 settle which gates remain, write in `ROADMAP.md` the exact result pattern that means Kill, the pattern that means Go, and which pivots are permitted, before `CP0` closes.

**Steer 10 `[BLOCKING]` — The mappability safeguard has no bacterial definition.**
`META_PLAN.md` §3.7.2 mandates `umap k50 == 1.0`, a human-genome track. Required: state the bacterial substitute at `CP0` (for example, masking rRNA operons, insertion sequences, prophages and any window that is not unique by self-alignment) and apply it to every vs-background arm.

**Steer 11 `[WORDING]` — Claims ahead of evidence in `BLUEPRINT.md` / `README.md`.**
"provably biological", "ONLY WEFT defeats this trap", "NO existing microbial tool can", "first FWER-calibrated", and "all directly neutralized on Days 0–2" are stated before any data. Terminator hairpin recovery is a positive control, not a finding. The portfolio score and "~70–75%" odds have no stated basis. Tighten to what is planned and untested.

**Steer 12 `[WORDING]` — Stage boundaries are inconsistent.**
`BLUEPRINT.md` §2A says the tool "works out-of-the-box" while §2B lists `--rc-sym` and the small-`N` guard as needed for validity; §5 schedules Stage-2 builds and a held-out run on Days 3–5, against `CP2`/`CP3` gating in `ROADMAP.md`. Make the blueprint agree with the roadmap. (On small `N`: max-T permutation should hold the error rate at `N = 25` if rows are exchangeable `[inference]`; the panel in Steer 1 will show it.)

**Steer 13 `[WORDING]` — Housekeeping.**
`META_PLAN.md` gives the audit log path as both `docs/AUDIT_LOG.md` and `docs/audit/AUDIT_LOG.md`. All tool and data paths are absolute `/home/oliver/...`; handoffs should give repo-relative paths or state the machine. `weft-chimera/KILL_REPORT.md`, the cited source of §3.7, is not available to the auditor in this checkout.

### O.J.R. triage of Pass 0 (2026-12-02)

Recorded by the auditor at O.J.R.'s direction. Steers not listed here keep the auditor's tag.

- **Steer 9 → `[WAIVED — O.J.R.]`.** Rationale given: fussy. No track-level Go / Pivot / Kill rule is required in `ROADMAP.md`. Not to be re-raised.
- **Steer 3, debt cap: exception granted.** The three Gate 3 contrasts (signed `WC+GU`, `GU-vs-AC`, on- vs off-anti-diagonal) may be built together although that exceeds the cap of two new estimators. Auditor's reading of the scope: the exception covers these three contrasts and the permutation driver that calibrates them, and nothing else; every other requirement of Steer 3 stands, including that each contrast is calibrated and null-tested.
- **Steer 8, question answered.** Host labels derived from CRISPR spacer matches may be used; this does not breach the zero-CRISPR standing rule. The other grounds of Steer 8 (no anchor, wrong permutation unit, null used as a pass, no recognition motifs, prior art) are unaffected, so the steer stays `[BLOCKING]`.

### Scope declaration

**Read in full by the auditor:** `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md`, `docs/audit/AUDIT_LOG.md`, `splits/SPLIT_PROTOCOL.md`; in `WEFT`: `README.md` (first 150 lines), `adventures/PORTFOLIO_STATUS.md`, `adventures/06_weft_microbe_epigenomics_rna.md`.
**Read in part:** `WEFT/rust/src/main.rs` (CLI definitions), and targeted lines of `perm.rs`, `io.rs`, `ipf.rs`, `pack.rs` cited above; `docs/DEV_INSIGHTS.md` §0 and §8.1 only.
**Not read:** `.gitignore`, `LICENSE`; the rest of `docs/DEV_INSIGHTS.md`; `WEFT/rust/src/count.rs`, `eb.rs`, `gpd.rs`, `hoeffding.rs`, all Rust tests; all other `WEFT` docs, benchmarks, pilot and paper files; `weft-chimera` (absent).
**Not run:** the `weft` binary (not built in this checkout). No data was downloaded.
**Subagents:** four research subagents (methylation pillar, RNA pillar, phage pillar, binary capability). Their web findings are marked `[agent-web]`; the binary-capability findings I rely on were re-read by me in the source and are marked `[code]`.
