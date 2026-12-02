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

---

## Pass 1 — Pre-`CP0` reconfiguration check (2026-12-02)

**Requested by:** builder prompt relayed by O.J.R.; no `HANDOFF_CP0.md` (this is a design-level re-check before `CP0` execution, not the `CP0` audit).
**Commit audited:** `weft-microbe` @ `49efa3c` (diff from `4e0011d`); `WEFT` @ `587df09`, unchanged.
**Outcome:** 5 Pass 0 steers closed (7, 8, 11, 12, 13). 3 verified at design level and held open only for `CP0` execution evidence (1, 2, 10). 4 remain open with design residuals (3, 4, 5, 6). 2 new `[BLOCKING]` steers (14, 15). Steer 9 waived by O.J.R.; not re-examined.
**May `CP0` execution begin?** Yes for the parts no open item touches: building the frozen binary, fetching null genomes, `bact_k50_mask`, duplex collapse, the `continuous`-mode null panel, and Pillar 1 / 2A split hashes. The Gate 3 permutation driver, anything for Sub-gate 3B, and the thinning rule should not be coded until the document fixes under Steers 3, 14 and 15 are made; all are short text changes. I do not need to re-check those fixes before work starts; I will verify them at `HANDOFF_CP0.md`.

**Two corrections to my own Pass 0 text.** Both were followed faithfully by the builder and both are wrong:
- Steer 3 asked for antisense-strand windows as a negative control that must fail. A Watson–Crick stem is complementary on both strands, so the antisense window keeps the same Watson–Crick enrichment; only G·U pairs change (to A·C). See Steer 3 below.
- Steer 6 listed a methyltransferase knockout as a control for missed calls. Knockout DNA is unmethylated at the motif, like WGA, so it shows false positives and motif specificity, not missed calls at methylated sites. See Steer 6 below.

**Evidence marks.** `[doc]` read in the repo at `49efa3c`. `[live]` I fetched the public record myself in this pass (Zenodo record API and first lines of three development-split files; GEO supplementary file lists and the first lines of one wild-type file). `[inference]` reasoning or recalled biology, not checked.

### Verification of Pass 0 steers

**Steer 1 — design verified; stays `OPEN` until the null panel is run.** The passing arm is now the binary's row-level permutation on collapsed, thinned, stratified rows; oracle-fails are the same binary with one safeguard off; the panel covers every mode a gate uses and deployment-shaped units `[doc]`. Two points for the `CP0` implementation: the duplicated-row oracle must build its null so the dependence is real (assign the value per duplex, then duplicate), and the strength of any planted imbalance must be reported, not tuned silently until the arm fails. The cost of the thinning is raised separately as Steer 14.

**Steer 2 — design verified; stays `OPEN` until the oracle-fail is run.** Duplex collapse and non-overlap are mandated in the extractor spec `[doc]`.

**Steer 3 — `OPEN`; four residuals.**
(a) *Antisense negative control (my error).* `ROADMAP.md` and `BLUEPRINT.md` §5 require antisense windows to fail enrichment, and Sub-gate 3A failing kills Gate 3. As reasoned above, antisense will not fail on complementarity `[inference]`, so the gate as written can kill a correct result. Fix: use antisense only for the strandedness contrast, where the `GU > AC` sign should reverse; keep random-intergenic windows as the negative for enrichment.
(b) *The driver's null is not stated.* Sub-gate 3A is a one-sample claim about terminator windows; there is no label or score to permute. The documents say "permutation-calibrated" without saying what is permuted `[doc]`. State it before coding (for example terminators vs matched intergenic windows as two groups, or within-stratum shuffling of one position across windows).
(c) *The 3A contrast is one sentence naming two different controls* (distance-matched off-diagonal pairs, and non-complementary pairs at the same offsets) `[doc]`. Write the formula, and define which offset pairs count as "on" given that the stem position varies between terminators.
(d) *The three exempted contrasts changed.* O.J.R.'s exception as recorded named signed `WC+GU`, `GU-vs-AC`, and on- vs off-anti-diagonal; the documents now list `WC+GU` on- vs off-diagonal, `GU-vs-AC`, and a composition-matched contrast `[doc]`. Still three, and the third is what Pass 0 asked for, so I read this as within the exception; flagged so O.J.R. can object.
Closed parts: single window `L = 40`; "`STREME` finds 0" and "0 hits" pass rules removed; held-out set named for Sub-gate 3C; `BacTermFinder` excluded. The "22 bacterial species" figure in `BLUEPRINT.md` §1C has no source in the repo.

**Steer 4 — `OPEN`; one residual plus pending `CP0` numbers.** Per-pillar rules, same-assay vault species and null-panel disjointness are now consistent, and the four GSM accessions in `SPLIT_PROTOCOL.md` match the species in the verification output `[doc]`. Residual: Pillar 2A uses the whole *B. subtilis* genome as `VAL_DEV`, including the 100-kb blocks that Pillar 2B seals as `VAULT_FINAL`, which breaks the file's own "Zero Vault Overlap Rule" (same terminator sequences, wild-type efficiency seen before the vault opens) `[doc]`. Restrict Pillar 2A's *B. subtilis* rows to blocks `mod 5 ∈ {0,1,2}` or state and justify an exception. Hashes, post-filter `N` and `MDE_80%` are pending as the builder says.

**Steer 5 — `OPEN`; the script is real but the documents claim more than it checked.**
`pilot/cp0_verify_datasets.py` is committed, its outputs match what I see live, and it correctly identifies `GSE147611` as RNET-seq. It checks existence, organism names, file names, sizes and a 512 KiB speed probe. It does not open any file or establish the following, all of which the documents state as verified:
- *Pore chemistry.* "Dorado R10.4.1" appears in four documents. The Zenodo record has an empty description, no related identifiers and no notes `[live]`; nothing in the script or its output supports R10.4.1. This was the one check Pass 0 asked for on this record. Same for BioProject `PRJNA1119015`, "*Nat Commun* 2025", and the species behind `BC` and `kp`.
- *Subset size.* "~3.4 GB" is not written by the script. The per-file sizes listed in `BLUEPRINT.md` §3 sum to about 4.8 GB (about 3.3 GB without the vault strains) `[doc, my arithmetic]`. A hand-computed number in a "verified" section is the provenance failure `AGENTS.md` §2.6 forbids.
- *Reference sequences.* The `ecoli` files use contig names from a private assembly (`ecoli1_980_2_tig00000001_pilon…`), not a public accession `[live]`. Without that FASTA there are no flanking windows for this strain. `Psph` (`NC_005773.3`) and `k12` (`NC_000913`) are public. The other three strains were not checked.
- *PacBio content.* The `_SMRT.gff` files are `ipdSummary` detections with `IPDRatio`; `frac` appears only in the small `_m6A.gff` call files `[live]`. If undetected positions are absent, the PacBio value is missing exactly where methylation is weak, which matters for the Gate 1A replication test `[inference]`.
- *Sub-gate 3B outcome.* See Steer 15.
Good news from the same probe: the Dorado files are per-site bedMethyl with coverage and fraction `[live]`.
Required: extend the script to record what it can (first lines and column count of one development-split file per type, contig names, a computed subset total), and either find a citable source for chemistry and strain identity or reword the documents to "not stated on the record".

**Steer 6 — `OPEN`; contrast restated correctly, criteria still loose.**
Closed parts: `continuous` mode on a per-site difference; the limits of the WGA contrast are stated plainly; `audit-caller` has a baseline and a kill condition; variance and `MDE_80%` are scheduled for `CP0` `[doc]`.
Residuals: (a) `BLUEPRINT.md` §1B.2 files the knockout under "Missed-Call Controls" (my error, above); it is a specificity control, and cross-platform replication is the only missed-call control in the plan. (b) The Arm 1A pass rule requires hits to attenuate in the `Psph` knockout, which cannot apply to `GATC` hits in `ecoli`; say whether the three hits are counted per strain or in total, and which conditions apply to which strain. `k12` has no PacBio file and cannot contribute to the replication clause `[doc]`. (c) Arm 1B does not say which positions are anchors, and "non-local/higher-order" is undefined; a full 9-mer lookup already contains every interaction inside `-4..+4`, so the natural definition is at least one position outside that window. (d) State what happens if `CP0` finds `MDE_80%` above any plausible effect: the arm is dropped before `CP1`, not run anyway.

**Steer 7 — `VERIFIED_CLOSED (Fable)` @ `49efa3c`.** Gate 2 removed from all Stage-1 text `[doc]`.

**Steer 8 — `VERIFIED_CLOSED (Fable)` @ `49efa3c`.** Gate 4 removed from Stage 1; O.J.R.'s ruling on host labels recorded `[doc]`.

**Steer 10 — design verified; stays `OPEN` until implemented.** `bact_k50_mask` is defined `[doc]`. For the implementation: RefSeq GFFs do not reliably annotate prophages, so say how prophage intervals are obtained or drop the word; and say how "replichore" is assigned for the linear *S. coelicolor* chromosome, plasmids, and the two-chromosome *V. natriegens*.

**Steer 11 — `VERIFIED_CLOSED (Fable)` @ `49efa3c`.** The Pass 0 phrases are gone; hairpin recovery is labelled a positive control; scores and odds removed `[doc]`. The new over-statement ("every accession, file format, size … live-verified") is carried under Steer 5.

**Steer 12 — `VERIFIED_CLOSED (Fable)` @ `49efa3c`.** Blueprint §2 and §5 now follow the roadmap's checkpoints `[doc]`.

**Steer 13 — `VERIFIED_CLOSED (Fable)` @ `49efa3c`.** Log path fixed in `META_PLAN.md`; `/home/oliver` paths replaced in the track documents `[doc]`.

### New steers

**Steer 14 `[BLOCKING]` — 5-kb thinning caps `N` below the plan's own floor.**
"At most one site per 5-kb block" limits any single-genome analysis to genome length ÷ 5 kb: roughly 900–1,200 rows for the *E. coli* and *Pseudomonas* strains, and about 300 for the Pillar 2B `DEV` blocks (40% of a 4.2 Mb genome, less buffers) `[inference, my arithmetic]`. `AGENTS.md` §2.7 forbids blind whole-matrix scans at `N_dev < 2,000`, yet Gates 1A, 1B and 3B are written as open scans over orders 1–3. The fix for Steer 1 has therefore produced the post-filter `N` collapse that `META_PLAN.md` §3.7.1 exists to prevent. The 5-kb figure itself has no measured basis.
Required, in the documents before the extractor is finalised: (a) choose the thinning distance from the measured spatial autocorrelation of the outcome on null or WGA data, with the rule fixed in advance; (b) state what each gate does if thinned `N_dev < 2,000` (a small set of pre-named low-order contrasts, or the arm is dropped); (c) for Arm 1B, say which rows fit the 9-mer baseline and which are tested, since a 262,144-cell table cannot be fitted on thinned rows.

**Steer 15 `[BLOCKING]` — Sub-gate 3B has no outcome variable in its named dataset, and its pass rule is too easy.**
`GSE188366` supplies one file per sample of called 3'-end positions with a height (7,447 rows in the first wild-type replicate) and no read coverage `[live]`. Termination efficiency needs read-through, so `ΔTE` cannot be derived from these files. `GSE154522` does have coverage, but it has no `Δrho` strain and is assigned to `VAL_DEV` `[live + doc]`.
The pass rule is "`>= 1` calibrated interaction" across three perturbations (`ΔnusA`, `Δrho`, `ΔnusG`) with no correction across them, no statement of which orders count, and no baseline `[doc]`. A single-position effect at the U-tract would pass, and weak U-tracts in NusA-dependent terminators are already published `[inference]`.
Required: name the outcome and its source (a published efficiency table, verified by the script, or a defined derivation from data that has coverage); pre-register one primary perturbation or correct across the three; state which orders count; and add the hairpin-energy plus U-tract baseline that Sub-gate 3C already uses.

### Scope declaration

**Read in full:** `ROADMAP.md`, `AUDIT_STATE.md`, `README.md`, `docs/BLUEPRINT.md`, `splits/SPLIT_PROTOCOL.md`, `pilot/cp0_verify_datasets.py`, `results/cp0_dataset_verification.md`; the diffs of `AGENTS.md` and `docs/META_PLAN.md`.
**Read in part:** `results/cp0_dataset_verification.json` (Zenodo file list and metadata fields, GEO series fields, `GSE188366` sample list; RefSeq probe entries not inspected beyond the Markdown table).
**Not read:** unchanged parts of `AGENTS.md` and `docs/META_PLAN.md`; `docs/DEV_INSIGHTS.md`, `CLAUDE.md`, `.gitignore`, `LICENSE`; anything in `WEFT` (unchanged since Pass 0).
**Live checks I ran (read-only, nothing saved in the repo):** Zenodo record `15165726` metadata; first 1.5 KB of `Psph_WT_dorado.bed`, `Psph_WT_SMRT.gff`, `Psph_WT_m6A.gff`, `ecoli_WT_6mA.bed`, `k12_dorado.bed` (all development-split strains); GEO file lists for `GSE188366`, `GSE154522`, `GSE95211`; first lines and row count of `GSM5678284_WT_1_Term-ends.bedgraph.gz`. No vault-strain file was opened. I did not re-run the builder's script (it overwrites committed outputs) and did not run the `weft` binary.
**Not verified by anyone yet:** pore chemistry of the Zenodo calls; reference assemblies for `ecoli`, `DC3000`, `BC`, `kp`; whether a published termination-efficiency table exists for `GSE188366`.

---

## Pass 2 — `CP0` fast summary audit (2026-12-02)

**Requested by:** O.J.R., as a deliberately shortened pass so `CP1` kill gates can run quickly; full audit mode resumes at `CP1`.
**Commit audited:** `weft-microbe` @ `b7d2ff0` (the `CP0` snapshot; `HANDOFF_CP0.md` carries a hash placeholder). Base `49efa3c`; the intermediate `0e70382` was not separately audited.
**Who did what.** `CP0` was started by Neon and completed by a Claude Opus stand-in builder at O.J.R.'s request. This pass was carried out by a separate Claude Opus research subagent under my direction, and I re-ran two of its findings myself. Builder and auditor were therefore the same model family for this checkpoint; the cross-model property of the protocol does not hold for `CP0` and the process report should say so.
**Single question asked:** is there anything in the `CP0` code or results that would make a `CP1` gate verdict wrong or uninterpretable?
**Outcome:** `CP1` may start once Steers 16, 17 and 18 and the open part of Steer 3 are fixed. All four are small. Arm 1A is unaffected and can start immediately.

### O.J.R. triage recorded for this pass (2026-12-02)

- **Non-failing oracle-fail arms: waived by O.J.R.** Rationale given: the likelihood of a high-value biological discovery has dropped, so speed to the `CP1` kill gates takes priority. Covers `--no-center-strata` not failing, shifted overlapping windows not failing, and the unthinned real-outcome null not failing. Not investigated in this pass and not to be re-raised. The corresponding requirements inside Steers 1, 2 and 14 are treated as `[WAIVED — O.J.R.]`.
- **Not yet ruled on by O.J.R.:** the debt-cap overrun reported in `AUDIT_STATE.md` (6 non-exempt new estimators against a cap of 2; 2,309 lines of statistical code against 500), and the use of `VAL_DEV` during `CP0`. My view on the second: reading `VAL_DEV` for row counts, one baseline R² and one sanity correlation is within its stated role and needs no action.

**Evidence marks.** `[me]` I ran or read it myself in this pass. `[agent]` measured by the audit subagent, not repeated by me. `[handoff]` builder's claim, accepted without re-check in this fast pass.

### Prior steers

| Steer | Status after Pass 2 | Basis |
|---|---|---|
| 1 | `VERIFIED_CLOSED (Fable)`, oracle-arm part waived by O.J.R. | Passing arm holds per order: 0 of 129 cells inflated, pooled rates 0.043–0.058 at 2,000 replicates per pooled cell `[me, from JSON]`. Dropped-strata arms fail as required. Note: the passing-arm null assigns random values independent of sequence, so it shows the binary's permutation is valid, not that masking, thinning or strata are needed `[agent]`. |
| 2 | `VERIFIED_CLOSED (Fable)`, overlap part waived by O.J.R. | Duplex collapse implemented; duplicated-strand arm fails as required (0.163) `[agent]`. The +11 strand-partner fix is correct for the motif and the data (702/702) `[agent]`. |
| 3 | `OPEN` `[BLOCKING]` | Driver permutes terminator vs background labels within strata with one max-T over the three contrasts, as pre-registered `[agent]`. **Still open:** the antisense window is undefined, and the two candidate definitions give opposite answers. An in-place complement turns every G·U into A·C, so the sign flip is guaranteed and proves nothing; a true reverse complement moves the stem out of the fixed band and the flip is not detected (p 0.124) `[agent]`. Because Sub-gate 3A failing kills Gate 3, fix the definition, or drop the antisense clause from the kill rule, before any terminator outcome is examined. Matched intergenic background windows for `CP1` are not yet coded. |
| 4 | `OPEN`, downgraded to `[WORDING]` | Registry is script-written and all nine hashes verify; vault manifests hold keys and checksums only `[agent]`. **Residual:** `data/geo/GSE95211_RAW.tar` contains the 24 vault-species track files `[me]`. They were never extracted, but "never downloaded" in the handoff and scripts is false, and the vault check scans file names only so it cannot see inside the tar. Correct the wording. The Pillar 2A / 2B block-overlap point from Pass 1 is moot now that Sub-gate 3B is dropped. |
| 5 | Not re-examined | Deferred to the full `CP1` audit. |
| 6 | `OPEN`, not re-examined except extraction | Deferred to the full `CP1` audit. |
| 10 | Accepted for now | Mask matches brute force on 600 of 600 windows `[handoff]`; not re-run. Guard placement: first statement inside the loop for the wig, bedGraph, peak and null-panel parsers; the Dorado and PacBio loaders check the file name before the loop, not inside it `[agent]`. Acceptable while vault strains are whole files that are not on disk. |
| 14 | `VERIFIED_CLOSED (Fable)` for the rule; enforcement moved to Steer 17 | Thinning distance is chosen by a fixed rule and the abort rule fired honestly. The builder states the autocorrelation estimates rest on 6–114 pairs, so the chosen distances are mostly noise `[handoff]`; accepted under the waiver. |
| 15 | `VERIFIED_CLOSED (Fable)` — moot | Sub-gate 3B abort genuinely triggered: no lag meets the rule and `N_dev` = 201 `[agent]`. 3B does not run at `CP1`. |

### New steers

**Steer 16 `[BLOCKING]` — Arm 1B's baseline is built on the wrong reference genome.**
The `k12` call files are aligned to `NC_000913.2`; `pilot/cp0_splits_and_power.py:238-240` looks them up on `NC_000913.3`. Sampling every 40th row of `k12_dorado.bed`, the called base is the expected one (A on plus, T on minus) in 100% of 49,115 rows on version 2 and 29% on version 3 `[me]`. Sites that are not A are silently dropped, so the 9-mer table is fitted on about 576,000 rows of mostly wrong sequence context `[agent]`. Affected: the 9-mer baseline and its R² (0.01354, 0.00796), Arm 1B residuals, autocorrelation, thinning distance, `MDE_80%`, and the `ΔR² >= 0.01` pass test, which a broken baseline makes easy to pass. The "low `k12` methylation" note in the handoff is the same artefact: on version 2, `GATC` is about 91% methylated on both strands `[agent]`. `Psph` and `DC3000` match their references at 100% `[agent]`; Arm 1A is unaffected.
Required: load version 2 for `k12`, add a called-base-matches-reference assertion to every call-file loader, and re-run the Pillar 1 `CP0` numbers before Arm 1B runs.

**Steer 17 `[BLOCKING]` — Scan tiers are reported but not enforced, and Sub-gate 3C's rule contradicts its tier.**
Arms 1A (`N` 1,211) and 2A (`N` 1,348) are assigned "order 1 and 1-df contrasts only". The tier exists only as a string in the output; nothing in code prevents `CP1` scanning order 2 or 3 `[agent]`. `ROADMAP.md` still words Sub-gate 3C as requiring an "interaction", which an order-1-only scan cannot produce `[agent]`.
Required: have `CP1` code read the tier from the `CP0` output and refuse a wider scan, and reword the 3C (and 1A) pass rules to what the tier allows.

**Steer 18 `[BLOCKING]` — Gate rules that count hits at any order run at about twice the stated error rate.**
The binary calibrates each order separately. Counting a hit at either order gives a null rate of 0.091–0.110 `[me, from JSON]`. Arm 1B scans orders 1–3 at `N` = 54,392, but the null panel never tested order 3 or `N` above 2,000, so its real error rate is unmeasured `[agent]`.
Required: divide the threshold by the number of orders scanned in each gate rule (or name one order in advance), and include a label-shuffled null at deployment `N` and order for Arm 1B in the `CP1` run.

### Scope declaration

**Read by me:** `docs/audit/HANDOFF_CP0.md` in full; `results/cp0_null_panel.json` (pooled passing-arm rates, oracle verdict fields), `results/cp0_splits_and_power.json` (Pillar 2B abort fields), `results/cp0_loc_count.json`; `pilot/cp0_splits_and_power.py` lines 232–242; vault-guard lines by search across `pilot/*.py`. I ran one check on `k12_dorado.bed` against both reference versions and listed the contents of `GSE95211_RAW.tar`.
**Read by the audit subagent:** `HANDOFF_CP0.md`, `ROADMAP.md`, `pilot/gate3a_driver.py` in full; parts of `pilot/cp0_null_panel.py`, `pilot/cp0_splits_and_power.py`, `pilot/cp0_verify_prep.py`, `splits/SPLIT_PROTOCOL.md`, `AUDIT_STATE.md`, and all result JSONs. Its check scripts are outside the repo and not committed.
**Not read by anyone in this pass:** `pilot/bact_prep.py`, `pilot/cp0_baselines.py` (body), `pilot/cp0_write_registry.py`, `pilot/cp0_loc_count.py`, `pilot/cp0_verify_datasets.py` and the `0e70382` document changes, the result Markdown files, `results/superseded_neon_draft/`, the `WEFT` Rust source.
**Not checked:** the ten bug fixes other than the strand-partner fix; the baselines; the mask; Steers 5 and 6. These carry forward to the full `CP1` audit.

---

## Pass 3 — `CP1` kill-gate audit (2026-12-02)

**Requested by:** O.J.R., full audit mode, via `docs/audit/HANDOFF_CP1.md`.
**Commit audited:** `34cff21` (`CP1` snapshot, base `b7d2ff0`). The commit landed while I was reading the working tree; I confirmed afterwards that the files below are byte-identical in the commit. The handoff still carries a hash placeholder. SHA-256 prefixes of what I read: `pilot/cp1_gate1.py` `7f520eb353b3e6a4`, `pilot/cp1_gate3.py` `3d4a83ccc52e0689`, `results/cp1_gate1.json` `ccdc9c4f7c0b875b`, `results/cp1_gate3.json` `ecafb4565f72c6ad`, `docs/audit/HANDOFF_CP1.md` `e3b8bc2351168b3a`. If the commit differs from these, this pass does not cover it.
**Outcome:** the three gate verdicts stand as pre-registered. Gate 3 is killed. Arm 1A fails. Arm 1B passes its rule, and still passes against a fairer baseline, but the handoff's description of what was found is not supported: the "G×G epistasis" is mostly a scale artefact, and the headline gain is mostly a simple G-content effect. 3 new `[BLOCKING]`, 3 new `[WORDING]`.
**On the question put to me (does Arm 1B clear for `CP2`?):** the gate is passed, so the track is not killed by its rule. But `CP2` as defined is a Rust engine build for interaction testing, and this finding does not need one: a 91-parameter additive model on the log scale reproduces most of it. I recommend against starting `CP2` as written. Go / Pivot / Kill is O.J.R.'s call; options are set out at the end.

**Evidence marks.** `[me]` I ran or read it in this pass. `[handoff]` builder's claim, not re-checked. `[inference]` reasoning, not measured.

### Prior steers

| Steer | Status | Basis |
|---|---|---|
| 3 | `VERIFIED_CLOSED (Fable)` | Antisense clause removed from the kill rule and reported descriptively only; matched intergenic background built 1:1 within GC tertile × replichore (`pilot/cp1_gate3.py:162-300`) `[me]`. |
| 4 | `VERIFIED_CLOSED (Fable)` | `ROADMAP.md:33` and `splits/SPLIT_PROTOCOL.md:25` now state that the archive contains the 24 vault-species tracks, unextracted `[me]`. No vault data file exists under `data/` `[me, file search]`. |
| 5 | `VERIFIED_CLOSED (Fable)` | R10.4.1 and journal claims removed; pore chemistry stated as unknown; the private-assembly `ecoli` strain dropped `[me, document search]`. "Dorado 0.5.0" and the BioProject are attributed to a companion repository README that I did not fetch. |
| 6 | `VERIFIED_CLOSED (Fable)` — moot for 1A | Arm 1A failed, so its residual wording points no longer matter. Arm 1B anchors and the "outside `-4..+4`" definition are implemented through the matched-offset list (`pilot/cp1_gate1.py:45`, `485-492`) `[me]`. |
| 10 | Accepted, not verified | The mask was not re-run in any pass. It determines which Arm 1B rows exist. |
| 16 | `VERIFIED_CLOSED (Fable)` | `k12` loads `NC_000913.2` (`pilot/cp0_splits_and_power.py:289-292`); loaders abort below 99.9% reference-base match (`:222`, `:275`) `[me]`. I reproduced the `k12` 9-mer baseline R² on thinned `DC3000` from the cached rows: 0.0737 `[me]`. |
| 17 | `VERIFIED_CLOSED (Fable)` | Both `CP1` scripts read the tier from the `CP0` output and raise on a wider scan (`pilot/cp1_gate1.py:48-63`, `pilot/cp1_gate3.py:62-76`, `:339`) `[me]`. |
| 18 | `VERIFIED_CLOSED (Fable)` with a caveat | Threshold is 0.05 divided by the number of orders scanned `[me]`. The deployment-size null ran, but at 50 replicates it is inconclusive: 5 of 50 at either order (0.10, interval 0.033–0.218), and 0.20 at the unadjusted threshold `[me, from JSON]`. That is not evidence the error rate holds. It does not affect the Arm 1B verdict, whose effects are far beyond any threshold. |

Not examined in any pass: nine of the ten `CP0` bug fixes, the `CP0` baselines script body, `pilot/bact_prep.py`. Most are now moot because the arms they served are dead; the ones Arm 1B depends on (mask, thinning) are listed under Steer 10.

### Gate verdicts

**Gate 3 — `KILL` stands.** Sub-gate 3A requires all three contrasts at `p_adj <= 0.05`; observed 0.086, 0.154, 0.661 `[me, from JSON and results Markdown]`. Sub-gate 3C: three order-1 positions on *E. coli*, held-out `ΔR²` on *B. subtilis* −0.015 against a cut-off of +0.03. Sub-gate 3B was aborted at `CP0`. I read the 3A routine and the contrast code; I did not line-read the 3C routine.

**Gate 1 Arm 1A — `FAIL` stands.** Seven Dorado hits, two meeting the cross-platform and knockout conditions (need three); both are inside the motif's `N6` spacer. The strongest hit (offset +12) persists in the knockout and does not agree with PacBio, which is what a caller artefact looks like `[me, from results Markdown]`. I did not line-read `run_arm_1a`.

**Gate 1 Arm 1B — `PASS` stands by its rule.** 22 order-1 offsets and 222 order-2 pairs replicate on `DC3000`; held-out `ΔR²` 0.443 over the `k12` 9-mer baseline `[me, from JSON]`. The pass does not depend on the weak baseline: with a 9-mer table fitted on `Psph` instead (same species as the test strain), the baseline rises only to 0.113–0.117 and every model below still clears +0.01 by a wide margin `[me]`.

### What Arm 1B actually found (my own check)

Script: `audit_1b.py`, kept outside the repo; it reads only `data/cache/cp0_rows_1b.npz` (`Psph`, `DEV`) and `cp0_rows_1b_val.npz` (`DC3000`, `VAL_DEV`). Every model is fitted on thinned `Psph` rows and scored once on the 57,854 thinned `DC3000` rows. Held-out R²:

| Model (parameters) | On `k12` 9-mer | On `Psph` 9-mer | No 9-mer |
|---|---:|---:|---:|
| 9-mer baseline alone | 0.074 | 0.113 | — |
| + count of G in ±15 nt, linear (1) | 0.263 | 0.278 | 0.206 |
| + count of G, cubic (3) | 0.373 | 0.385 | — |
| + G / GG / GGG composition up- and downstream (10) | 0.340 | 0.363 | 0.251 |
| + additive per-position terms, 22 outer offsets (66) | 0.331 | 0.353 | 0.242 |
| Additive per-position terms, all 30 offsets, raw scale (90) | — | — | 0.320 |
| **Additive per-position terms, all 30 offsets, log scale (90)** | — | — | **0.457** |
| Builder's model: 22 offsets + 249 pairs (2,307) | 0.517 `[handoff]` | — | — |

Reading: the false-positive fraction on unmethylated DNA rises steeply and non-linearly with G content around the site (mean 0.014 at 3 G, 0.051 at 9 G, 0.46 at 15 G in the ±15 window; correlation 0.46) `[me]`. On the raw fraction scale an additive model reaches 0.32–0.35 and the 249 pairs lift it to 0.52. On the log scale an additive model with no pairs at all reaches 0.46. So most of what the pairs contribute is the curvature of a multiplicative response, not coupling between specific positions.

### New steers

**Steer 19 `[BLOCKING]` — "G×G epistasis" and "222 replicated pairwise interactions" are not supported as a finding.**
Evidence in the table above: an interaction-free model on the log scale recovers about three quarters of the gap between the additive raw-scale model and the builder's 2,307-term model. Interactions measured on a raw proportion are expected whenever main effects multiply; `WEFT v1.0.0` itself provides a latent-scale input (`--score-input`) for this reason, and it was not used. What remains after the scale change (0.46 against 0.52) may be real coupling or may be the inner 9-mer context; nothing run so far separates them.
Required before any `CP2` work or any write-up: remove "epistasis" and the interaction count as findings from the handoff, `ROADMAP.md` and `AUDIT_STATE.md`; if Arm 1B continues, re-run it on a latent scale (binomial counts with Fisher weights) against a log-additive per-position baseline, with the pass threshold written down first.

**Steer 20 `[BLOCKING]` — The headline `ΔR² = +0.443` overstates what the method added.**
A single number, the count of G within ±15 nt, gives +0.19 on the same held-out rows, and three polynomial terms in it give about +0.30 `[me]`. The pre-registered baseline was only the 9-mer table, so the pass is valid, but the track's own rule (`AGENTS.md` §2.7d) is that a trivial composition baseline runs alongside. The handoff does this in its weaknesses section and then leads with the larger number everywhere else.
Required: report the gain over the best simple baseline as the headline (by my numbers at most about +0.06 over a log-additive model; the builder's own figure is +0.083 over a composition model), with the +0.443 given as the pre-registered comparison.

**Steer 21 `[BLOCKING]` — Key diagnostic numbers in the handoff and `ROADMAP.md` have no script or result file.**
`0.43364`, `+0.3595`, `+0.0401`, `+0.0830`, the per-strain correlations `0.448` and `0.465`, and the residual quantile `0.73` appear in `HANDOFF_CP1.md` §4.1 (and `+0.0830` in `ROADMAP.md`) but in no file under `results/` and no script under `pilot/` `[me, text search]`. These are the numbers the Stage-2 recommendation rests on. This is the ad-hoc terminal metric failure `AGENTS.md` §2.6 forbids.
Required: commit the script that produces them and its output, or delete them.

**Steer 22 `[WORDING]` — Mechanism and generality claims go past the evidence.**
"A major … failure mode in Dorado 0.5.0 6mA calling", "consistent with motor-protein / helicase-to-pore distance", and "present in all three strains" should be cut back. What was measured: plus-strand A sites only; two strains of one species (*P. syringae*) for fit and test, with `k12` used only to build the baseline; one laboratory's WGA libraries; pore chemistry unknown; no native-DNA or second-platform check at these sites. A library or amplification artefact has not been excluded, and whether this context effect is already documented was not checked `[inference]`.

**Steer 23 `[WORDING]` — The Gate 3 kill must be reported as a limit of the method, not of the biology.**
Sub-gate 3A is a positive control for hairpins known to be there; it missed (`p_adj` 0.086 on the main contrast, with the conjunction of three contrasts required). That says the fixed-offset readout lacks power at 1,348 terminators, as the Pass 0 jitter estimate anticipated. A simple 3-mer baseline separates the same windows from background with AUC 0.72. `KILL_REPORT.md` should say this, and should note that the two strongest 3C positions had similar base effects in both species (r 0.79, 0.73) without improving prediction.

**Steer 24 `[WORDING]` — Two provenance statements cannot be shown.**
"Pre-named `max_order=2`" for Arm 1B: the tier allowed order 3, and the text naming order 2 entered `ROADMAP.md` in the same uncommitted edit as the result `[me, diff against b7d2ff0]`. Say "chosen" unless an earlier record exists. And "consistent with sampling noise" for the deployment-size null should read "inconclusive at 50 replicates" (see Steer 18).

### Options for O.J.R.

1. **Close the track.** `KILL_REPORT.md` for Gate 3 and Arm 1A, with Arm 1B recorded as a side observation (false-positive 6mA calls on amplified DNA rise steeply with nearby G content, beyond the 9-mer window), stated at the strength in Steer 22.
2. **One bounded follow-up before deciding** (my recommendation if Arm 1B is to be kept): the latent-scale re-run in Steer 19, a check of native DNA at non-motif sites in the same strains, and a literature check, all on `DEV` / `VAL_DEV`. No Rust. Then decide.
3. **Proceed to `CP2` as written.** Not recommended: nothing found so far needs the Stage-2 engine.

`DC3000` has now been used to score many models, by the builder and by me in this pass. It is spent as a validation set for Arm 1B; any confirmation would have to be the single vault run on the two sealed strains.

### Scope declaration

**Read in full:** `docs/audit/HANDOFF_CP1.md`, `results/cp1_gate1.md`.
**Read in part:** `pilot/cp1_gate1.py` (lines 44–72, 335–376, 456–628); `pilot/cp1_gate3.py` (lines 196–300 and guard/tier lines by search); `pilot/gate3a_driver.py` (lines 60–120); `pilot/cp0_splits_and_power.py` (lines by search for the reference fix and assertions); `results/cp1_gate3.md` (sections 1–2); `results/cp1_gate1.json` and `results/cp0_splits_and_power.json` (Arm 1B fields); the `ROADMAP.md` diff lines mentioning Arm 1B.
**Not read:** `run_arm_1a`, `run_arm_1b_shuffled_null`, `run_subgate_3c`, `pilot/bact_prep.py`, `pilot/cp0_verify_prep.py`, `pilot/cp0_baselines.py`, the refreshed `CP0` result files other than the fields named, the full diffs of `ROADMAP.md`, `docs/BLUEPRINT.md`, `AUDIT_STATE.md`, `splits/SPLIT_PROTOCOL.md`; anything in `WEFT`.
**Ran:** `audit_1b.py` as described; text searches; a file-name search of `data/` for vault files. I did not run the `weft` binary or re-run the builder's scripts.
**Not verified:** the mask and thinning that select the Arm 1B rows; that `Psph` and `DC3000` share no near-identical regions that would ease transfer (they are the same species); the builder's 0.517.
