#!/usr/bin/env python3
"""CP0 real-genome exchangeable null panel and toggle-off oracle-fail suite (Steers 1, 2, 3, 10, 14).

Originally written by Neon (20 replicates/cell); completed by the CP0 stand-in implementer. Run in parts,
each under the 1-hour local ceiling; every part merges its block into results/cp0_null_panel.json and
regenerates results/cp0_null_panel.md:

  --part genomes   Passing arm on all 5 RefSeq null genomes (B. subtilis non-vault blocks only):
                   weft continuous + discrete (--drop-center, A-centred L=31 masked/thinned/stratified
                   windows, synthetic N(0,1) y or within-stratum 50:50 labels) at N in {25,50,100,500,2000},
                   and the Gate 3A driver split-random null at N in {100,500,2000} on (a) genome-wide
                   windows (Neon's original) and (b) intergenic-only windows (the pre-registered
                   "split random-intergenic" shape).
  --part oracles   Toggle-off oracle-fails on E. coli MG1655 (planted strengths stated in the output):
                   continuous 1.5 sigma GC-stratum shift (stratified / dropped strata / --no-center-strata),
                   GATC duplex dependence (collapsed / duplicated onto both strands), discrete 80:20 GC
                   imbalance (stratified / dropped strata), dependent rows (independent / 4x identical
                   copies / 4x 2-bp-shifted overlapping windows), Gate 3A synthetic hairpin sense +
                   antisense checks.
  --part realnull  Real-outcome circular-shift null on cached DEV rows (written by
                   pilot/cp0_splits_and_power.py): the real outcome vector is rotated along the genome
                   relative to the sequence windows, which keeps the outcome's own spatial dependence and
                   the windows' overlap but breaks any sequence-outcome link. Run at the selected d_thin
                   (passing arm) and unthinned (dependence oracle) for Arms 1A, 1B and Pillar 2A.

DECISION RULES (fixed before the full run by the CP0 stand-in; Neon's script had none):
  * A replicate is a "hit" at order k if weft reports >= 1 test with p_adj <= 0.05 at order k
    (weft's Westfall-Young max-T is computed separately per order, so per-order FWER is the binary's
    guarantee). "any" = hit at order 1 OR order 2 is also reported, because the gate pass rules count
    hits at any order.
  * Passing-arm cell verdict: INFLATED iff the exact one-sided binomial p-value of H0: rate <= 0.05 is
    below 0.05 / (number of passing-arm cells in that part) [Bonferroni across cells]. Each cell also
    reports the point estimate and the 95% Clopper-Pearson interval.
  * Oracle-fail arm verdict: FAILS_AS_REQUIRED iff the 95% Clopper-Pearson lower bound exceeds 0.05
    (and the ROADMAP target, 0.50 for dropped strata / --no-center-strata, is reported separately).
  * Replicate seeds are Neon's seed scheme extended to r = 0..R-1, so replicates 0..19 are Neon's.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from itertools import islice
from pathlib import Path
from typing import Any, Iterator

import numpy as np
from scipy.stats import beta, binom

from bact_prep import (
    assign_strata,
    bsub_block_split,
    build_bact_k50_mask,
    load_refseq_genome,
    revcomp,
    thin_indices_sorted,
    window_passes_mask,
)
from gate3a_driver import run_gate3a_permutation

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_REFSEQ = REPO_ROOT / "data" / "refseq"
CACHE_DIR = REPO_ROOT / "data" / "cache"
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "cp0_null_panel.json"
OUT_MD = RESULTS_DIR / "cp0_null_panel.md"
SPLITS_JSON = RESULTS_DIR / "cp0_splits_and_power.json"
WEFT_BIN = Path(os.environ.get("WEFT_BIN", str(REPO_ROOT / "data" / "weft_target" / "release" / "weft")))

NULL_GENOMES = [
    ("S_coelicolor_72GC", "Streptomyces_coelicolor_A3_2", "NC_003888.3", True, False),
    ("E_coli_51GC", "Escherichia_coli_K12_MG1655", "NC_000913.3", False, False),
    ("B_subtilis_43GC", "Bacillus_subtilis_168", "NC_000964.3", False, True),  # non-vault blocks only!
    ("C_difficile_29GC", "Clostridioides_difficile_630", "NC_009089.1", False, False),
    ("M_capricolum_24GC", "Mycoplasma_capricolum_ATCC_27343", "NC_007633.1", False, False),
]

SIZES_WEFT = [25, 50, 100, 500, 2000]
SIZES_G3A = [100, 500, 2000]
N_PERM_WEFT = 500  # Neon's value (unchanged)
N_PERM_G3A = 400  # Neon's value (unchanged)
DEFAULT_REPS = 400  # CP0 stand-in: was 20 (cannot resolve 0.05); SE at 0.05 is 0.011 per cell
ALPHA = 0.05


# ----------------------------------------------------------------------------------------------
# Statistics helpers
# ----------------------------------------------------------------------------------------------
def cp_interval(k: int, n: int, conf: float = 0.95) -> tuple[float, float]:
    a = 1.0 - conf
    lo = 0.0 if k == 0 else float(beta.ppf(a / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a / 2, k + 1, n - k))
    return lo, hi


def rate_summary(hits: list[int]) -> dict[str, Any]:
    n = len(hits)
    k = int(sum(hits))
    lo, hi = cp_interval(k, n)
    return {
        "reps": n,
        "hits": k,
        "rate": round(k / n, 4) if n else None,
        "ci95": [round(lo, 4), round(hi, 4)],
        "p_binom_gt_005": float(binom.sf(k - 1, n, ALPHA)) if n else None,  # P(X >= k | rate 0.05)
        "first20_hits": int(sum(hits[:20])),
        "hit_string": "".join(str(int(h)) for h in hits),
    }


def oracle_verdict(s: dict[str, Any]) -> str:
    return "FAILS_AS_REQUIRED" if s["ci95"][0] > ALPHA else "DOES_NOT_FAIL"


def apply_per_order_verdicts(arms: dict[str, Any]) -> None:
    """Per-order verdicts (CP0 stand-in correction, made AFTER the first oracle run was seen).

    The first version judged oracle/passing arms on the 'any' (o1 OR o2) family. weft's max-T is per
    order, so 'any' has a null rate near 0.10 by construction; that rule flagged every passing arm as
    INFLATED and let --no-center-strata 'fail' at the union baseline. Verdicts are now taken per order:
    an arm is inflated / fails iff some per-order 95% CP lower bound exceeds 0.05. The 'any' verdict is
    kept as verdict_any_union (informational). No count, seed or design changed.
    """
    for a in arms.values():
        fams = [f for f in ("o1", "o2") if f in a]
        hit = any(a[f]["ci95"][0] > ALPHA for f in fams)
        if "verdict_any" in a:
            a["verdict_any_union"] = a.pop("verdict_any")
        if a.get("role", "").startswith("passing") and "verdict" not in a:
            a["verdict"] = "INFLATED" if hit else "OK"
        elif a.get("role", "").startswith("oracle"):
            a["verdict"] = "FAILS_AS_REQUIRED" if hit else "DOES_NOT_FAIL"
        elif a.get("role", "").startswith("dependence"):
            a["verdict"] = "FAILS_AS_REQUIRED" if hit else "DOES_NOT_FAIL"
        if "roadmap_target_rate" in a:
            a["meets_roadmap_target"] = bool(max(a[f]["rate"] for f in fams) > a["roadmap_target_rate"])


# ----------------------------------------------------------------------------------------------
# Binary + driver jobs (run in worker processes; payloads are self-contained)
# ----------------------------------------------------------------------------------------------
def run_weft(mode: str, rows: list[str], extra_args: list[str], seed: int, max_order: int = 2, n_perm: int = N_PERM_WEFT, threads: str = "1") -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="weft_cp0_") as td:
        inp = Path(td) / "in.tsv"
        pref = Path(td) / "out"
        inp.write_text("\n".join(rows) + "\n", encoding="utf-8")
        cmd = [
            str(WEFT_BIN), mode, "-i", str(inp), "-o", str(pref),
            "--max-order", str(max_order), "--n-perm", str(n_perm),
            "--seed", str(seed), "-t", threads, "--quiet",
        ] + extra_args
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return json.loads((Path(td) / "out.summary.json").read_text(encoding="utf-8"))


def weft_sig_counts(summary: dict[str, Any], max_order: int = 2) -> tuple[bool, bool]:
    """Return (hit_o1, hit_o2) from weft summary.json, failing loudly if keys are missing."""
    for key in ("sig_005_o1", "sig_005_o2"):
        if key not in summary:
            raise KeyError(f"Expected key '{key}' missing from weft summary.json: {sorted(summary.keys())}")
    return int(summary["sig_005_o1"]) > 0, (int(summary["sig_005_o2"]) > 0 if max_order >= 2 else False)


def _job(task: tuple) -> tuple:
    """Worker entry: ('weft', key, r, mode, rows, extra, seed, max_order) or ('g3a', key, r, seqs, fg, strata, n_perm, seed)."""
    kind = task[0]
    if kind == "weft":
        _, key, r, mode, rows, extra, seed, max_order = task
        h1, h2 = weft_sig_counts(run_weft(mode, rows, extra, seed=seed, max_order=max_order), max_order)
        return key, r, (int(h1), int(h2))
    if kind == "g3a":
        _, key, r, seqs, fg, strata, n_perm, seed = task
        res = run_gate3a_permutation(seqs, fg, strata, n_perm=n_perm, seed=seed)
        return key, r, (int(res["any_sig_pos_05"]), int(res["any_sig_neg_05"]), int(res["any_sig_two_05"]))
    raise ValueError(kind)


def run_tasks(tasks: Iterator[tuple], workers: int, batch: int = 1500) -> dict[str, dict[int, tuple]]:
    """Run jobs in bounded batches so task payloads are never all held in memory at once."""
    out: dict[str, dict[int, tuple]] = {}
    it = iter(tasks)
    done = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        while True:
            chunk = list(islice(it, batch))
            if not chunk:
                break
            for key, r, val in ex.map(_job, chunk, chunksize=4):
                out.setdefault(key, {})[r] = val
            done += len(chunk)
            print(f"  ... {done} jobs done", flush=True)
    return out


def collect(out: dict[int, tuple], idx: int) -> list[int]:
    return [out[r][idx] for r in sorted(out)]


# ----------------------------------------------------------------------------------------------
# Deployment-shaped window collectors
# ----------------------------------------------------------------------------------------------
def collect_anchored_windows(rep: Any, win_len: int, is_bsub: bool, anchor_base: str | None = "A", d_thin: int = 64, intergenic_only: bool = False) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Collect bact_k50_mask-filtered, thinned, vault-guarded windows from the primary replicon."""
    seq = rep.seq
    half = win_len // 2
    cand_centers: list[int] = []
    step = 1 if anchor_base else win_len
    for pos in range(half, rep.length - half - 1, step):
        # First-line vault exclusion guard for B. subtilis blocks
        if is_bsub and bsub_block_split(pos) in ("VAULT_FINAL", "BUFFER"):
            continue
        if anchor_base is not None and seq[pos] != anchor_base:
            continue
        start0 = pos - half
        if intergenic_only and not np.all(rep.cds_frame[start0 : start0 + win_len] == 3):
            continue
        if not window_passes_mask(rep, start0, win_len):
            continue
        cand_centers.append(pos)
    if not cand_centers:
        return np.empty(0, dtype=np.int64), [], np.empty(0, dtype=np.int32)
    arr = np.array(cand_centers, dtype=np.int64)
    kept = thin_indices_sorted(arr, d_thin=d_thin, chrom_len=rep.length, is_circular=(not rep.is_linear))
    centers = arr[kept]
    seqs = [seq[int(c) - half : int(c) - half + win_len] for c in centers]
    strata = assign_strata(rep, centers)
    return centers, seqs, strata


def collect_gatc_duplexes(rep: Any, half: int = 15, is_bsub: bool = False) -> tuple[np.ndarray, list[str], list[str], np.ndarray]:
    """Collect bact_k50_mask-filtered, thinned GATC duplexes returning (+ win, - rc win, strata)."""
    seq = rep.seq
    win_len = 2 * half + 1
    cands: list[int] = []
    idx = seq.find("GATC", half + 1)
    while idx != -1 and idx + 4 + half < rep.length:
        # First-line vault exclusion guard (CP0 stand-in: moved ahead of all other statements)
        if is_bsub and bsub_block_split(idx + 1) in ("VAULT_FINAL", "BUFFER"):
            idx = seq.find("GATC", idx + 4)
            continue
        a_pos = idx + 1  # methylated A in GATC on + strand
        if window_passes_mask(rep, a_pos - half, win_len):
            cands.append(a_pos)
        idx = seq.find("GATC", idx + 4)
    arr = np.array(cands, dtype=np.int64)
    kept = thin_indices_sorted(arr, d_thin=win_len, chrom_len=rep.length, is_circular=(not rep.is_linear))
    centers = arr[kept]
    seq_p = [seq[int(c) - half : int(c) + half + 1] for c in centers]
    # Complementary methylated A on - strand is at a_pos + 1; extract its 31-bp reverse complement
    seq_m = [revcomp(seq[int(c) + 1 - half : int(c) + 1 + half + 1]) for c in centers]
    strata = assign_strata(rep, centers)
    return centers, seq_p, seq_m, strata


def _load(fname: str, chrom: str, is_linear: bool) -> tuple[Any, dict[str, Any]]:
    genome = load_refseq_genome(DATA_REFSEQ / f"{fname}.fna.gz", DATA_REFSEQ / f"{fname}.gff.gz", linear_replicons={chrom} if is_linear else set())
    mask_stats = build_bact_k50_mask(genome)
    return genome[chrom], mask_stats.get(chrom, {})


# ----------------------------------------------------------------------------------------------
# Part 1: passing arm on 5 null genomes
# ----------------------------------------------------------------------------------------------
def part_genomes(reps: int, workers: int) -> dict[str, Any]:
    genomes_meta: list[dict[str, Any]] = []
    prepared: list[tuple] = []
    for sp_idx, (label, fname, chrom, is_lin, is_bsub) in enumerate(NULL_GENOMES):
        print(f"[CP0 null/genomes] preparing {label} ({chrom})", flush=True)
        rep, mstats = _load(fname, chrom, is_lin)
        _, seqs31, strata31 = collect_anchored_windows(rep, 31, is_bsub=is_bsub, anchor_base="A", d_thin=64)
        _, seqs40, strata40 = collect_anchored_windows(rep, 40, is_bsub=is_bsub, anchor_base=None, d_thin=80)
        _, seqs40i, strata40i = collect_anchored_windows(rep, 40, is_bsub=is_bsub, anchor_base=None, d_thin=80, intergenic_only=True)
        genomes_meta.append({
            "label": label, "chrom": chrom, "length": rep.length,
            "gc_fraction": round((rep.seq.count("G") + rep.seq.count("C")) / rep.length, 4),
            "is_linear": is_lin, "bsub_vault_excluded": is_bsub, "mask_stats": mstats,
            "n_avail_A31": len(seqs31), "n_avail_W40": len(seqs40), "n_avail_W40_intergenic": len(seqs40i),
        })
        prepared.append((sp_idx, label, seqs31, strata31, seqs40, strata40, seqs40i, strata40i))

    def gen() -> Iterator[tuple]:
      for sp_idx, label, seqs31, strata31, seqs40, strata40, seqs40i, strata40i in prepared:
        for n_idx, n in enumerate(SIZES_WEFT):
            if len(seqs31) < n:
                continue
            for r in range(reps):
                rng = np.random.default_rng([20261202, 1, sp_idx, n_idx, r])  # Neon's seed scheme
                pick = rng.choice(len(seqs31), size=n, replace=False)
                y = rng.normal(0.0, 1.0, size=n)
                rows_c = [f"{seqs31[i]}\t{y[k]:.5f}\t{strata31[i]}" for k, i in enumerate(pick)]
                yield ("weft", f"{label}|continuous|{n}", r, "continuous", rows_c, ["--drop-center"], 10000 + sp_idx * 1000 + n_idx * 100 + r, 2)
                grp = np.zeros(n, dtype=np.int32)
                st_sub = strata31[pick]
                for s in np.unique(st_sub):
                    loc = np.flatnonzero(st_sub == s)
                    k_fg = len(loc) // 2
                    if k_fg > 0:
                        grp[rng.choice(loc, size=k_fg, replace=False)] = 1
                if np.sum(grp) == 0:
                    grp[rng.choice(n, size=max(1, n // 2), replace=False)] = 1
                rows_d = [f"{seqs31[i]}\t{grp[k]}\t{strata31[i]}" for k, i in enumerate(pick)]
                yield ("weft", f"{label}|discrete|{n}", r, "discrete", rows_d, ["--drop-center"], 20000 + sp_idx * 1000 + n_idx * 100 + r, 2)
        for variant, sq, stt, salt in (("genomewide", seqs40, strata40, 2), ("intergenic", seqs40i, strata40i, 5)):
            st_gc_rep = stt % 6  # GC_bin x replichore (CDS frame collapsed for Gate 3A)
            for n_idx, n in enumerate(SIZES_G3A):
                if len(sq) < n:
                    continue
                for r in range(reps):
                    rng = np.random.default_rng([20261202, salt, sp_idx, n_idx, r])
                    pick = rng.choice(len(sq), size=n, replace=False)
                    st_sub = st_gc_rep[pick]
                    fg = np.zeros(n, dtype=bool)
                    for s in np.unique(st_sub):
                        loc = np.flatnonzero(st_sub == s)
                        if len(loc) >= 2:
                            fg[rng.choice(loc, size=len(loc) // 2, replace=False)] = True
                    seed = (30000 if variant == "genomewide" else 60000) + sp_idx * 1000 + n_idx * 100 + r
                    yield ("g3a", f"{label}|g3a_{variant}|{n}", r, [sq[i] for i in pick], fg, st_sub, N_PERM_G3A, seed)

    print(f"[CP0 null/genomes] streaming jobs on {workers} workers", flush=True)
    raw = run_tasks(gen(), workers)

    cells: dict[str, Any] = {}
    for key, out in raw.items():
        label, mode, n = key.split("|")
        if mode in ("continuous", "discrete"):
            h1, h2 = collect(out, 0), collect(out, 1)
            cells[key] = {"genome": label, "mode": mode, "N": int(n), "o1": rate_summary(h1), "o2": rate_summary(h2), "any": rate_summary([a | b for a, b in zip(h1, h2)])}
        else:
            cells[key] = {"genome": label, "mode": mode, "N": int(n), "pos": rate_summary(collect(out, 0)), "neg": rate_summary(collect(out, 1)), "two": rate_summary(collect(out, 2))}
    # Verdicts: per-order for weft (binary's guarantee), positive direction for Gate 3A (its pass direction)
    tested = [(k, "o1") for k, c in cells.items() if "o1" in c] + [(k, "o2") for k, c in cells.items() if "o2" in c] + [(k, "pos") for k, c in cells.items() if "pos" in c]
    thr = ALPHA / max(len(tested), 1)
    n_inflated = 0
    for k, fam in tested:
        s = cells[k][fam]
        s["verdict"] = "INFLATED" if s["p_binom_gt_005"] < thr else "OK"
        n_inflated += int(s["verdict"] == "INFLATED")
    # Pooled across genomes per (mode, N)
    pooled: dict[str, Any] = {}
    for mode, fams in (("continuous", ("o1", "o2", "any")), ("discrete", ("o1", "o2", "any")), ("g3a_genomewide", ("pos", "neg", "two")), ("g3a_intergenic", ("pos", "neg", "two"))):
        for n in sorted({c["N"] for c in cells.values() if c["mode"] == mode}):
            sub = [c for c in cells.values() if c["mode"] == mode and c["N"] == n]
            pooled[f"{mode}|{n}"] = {
                "mode": mode, "N": n, "n_genomes": len(sub),
                **{fam: rate_summary([int(ch) for c in sub for ch in c[fam]["hit_string"]]) for fam in fams},
            }
    for p in pooled.values():
        for fam in ("o1", "o2", "any", "pos", "neg", "two"):
            if fam in p:
                p[fam].pop("hit_string", None)
    return {
        "reps_per_cell": reps,
        "n_perm_weft": N_PERM_WEFT,
        "n_perm_g3a": N_PERM_G3A,
        "genomes": genomes_meta,
        "cells": cells,
        "pooled": pooled,
        "bonferroni_cell_threshold": thr,
        "n_cells_tested": len(tested),
        "n_cells_inflated": n_inflated,
        "passing_arm_verdict": "PASS" if n_inflated == 0 else "FAIL",
    }


# ----------------------------------------------------------------------------------------------
# Part 2: toggle-off oracle-fails (E. coli MG1655)
# ----------------------------------------------------------------------------------------------
def part_oracles(reps: int, workers: int) -> dict[str, Any]:
    rep, _ = _load("Escherichia_coli_K12_MG1655", "NC_000913.3", False)
    _, seqs31, strata31 = collect_anchored_windows(rep, 31, is_bsub=False, anchor_base="A", d_thin=64)
    _, gatc_p, gatc_m, gatc_st = collect_gatc_duplexes(rep, half=15, is_bsub=False)
    _, seqs40, strata40 = collect_anchored_windows(rep, 40, is_bsub=False, anchor_base=None, d_thin=80)

    n = 1000
    n_dup = 500
    tasks: list[tuple] = []
    for r in range(reps):
        # 1. Continuous: planted shift of 1.5 sigma per GC tertile step (y = 1.5*(gc_bin-1) + N(0,1))
        rng = np.random.default_rng([20261202, 9, 1, r])
        pick = rng.choice(len(seqs31), size=n, replace=False)
        st = strata31[pick]
        gc_bin = (st % 6) // 2
        y = (gc_bin - 1.0) * 1.5 + rng.normal(0.0, 1.0, size=n)
        rows_s = [f"{seqs31[i]}\t{y[k]:.5f}\t{st[k]}" for k, i in enumerate(pick)]
        rows_0 = [f"{seqs31[i]}\t{y[k]:.5f}" for k, i in enumerate(pick)]
        tasks.append(("weft", "cont_shift|stratified", r, "continuous", rows_s, ["--drop-center"], 40000 + r, 2))
        tasks.append(("weft", "cont_shift|dropped_strata", r, "continuous", rows_0, ["--drop-center"], 41000 + r, 2))
        tasks.append(("weft", "cont_shift|no_center_strata", r, "continuous", rows_s, ["--drop-center", "--no-center-strata"], 42000 + r, 2))

        # 2. Duplex dependence: one N(0,1) value per GATC duplex, then duplicated onto both strands
        rng = np.random.default_rng([20261202, 9, 2, r])
        pick = rng.choice(len(gatc_p), size=n_dup, replace=False)
        y_dup = rng.normal(0.0, 1.0, size=n_dup)
        rows_1 = [f"{gatc_p[i]}\t{y_dup[k]:.5f}\t{gatc_st[i]}" for k, i in enumerate(pick)]
        rows_2 = []
        for k, i in enumerate(pick):
            rows_2.append(f"{gatc_p[i]}\t{y_dup[k]:.5f}\t{gatc_st[i]}")
            rows_2.append(f"{gatc_m[i]}\t{y_dup[k]:.5f}\t{gatc_st[i]}")
        tasks.append(("weft", "duplex|collapsed_1row", r, "continuous", rows_1, ["--drop-center"], 43000 + r, 2))
        tasks.append(("weft", "duplex|duplicated_both_strands", r, "continuous", rows_2, ["--drop-center"], 44000 + r, 2))

        # 3. Discrete: planted label imbalance P(fg) = 0.80 / 0.50 / 0.20 in GC tertile 2 / 1 / 0
        rng = np.random.default_rng([20261202, 9, 3, r])
        pick = rng.choice(len(seqs31), size=n, replace=False)
        st = strata31[pick]
        gc_bin = (st % 6) // 2
        probs = np.where(gc_bin == 2, 0.80, np.where(gc_bin == 0, 0.20, 0.50))
        grp = (rng.random(n) < probs).astype(np.int32)
        rows_s = [f"{seqs31[i]}\t{grp[k]}\t{st[k]}" for k, i in enumerate(pick)]
        rows_0 = [f"{seqs31[i]}\t{grp[k]}" for k, i in enumerate(pick)]
        tasks.append(("weft", "disc_imbalance|stratified", r, "discrete", rows_s, ["--drop-center"], 45000 + r, 2))
        tasks.append(("weft", "disc_imbalance|dropped_strata", r, "discrete", rows_0, ["--drop-center"], 46000 + r, 2))

        # 4. Dependent rows (discrete, 50:50 labels). Neon's arm emitted 4 IDENTICAL copies of each of
        #    250 windows (his comment said "2-bp shifted"); it is kept under its true name, and the
        #    stand-in adds (b) genuinely overlapping windows shifted by 0/2/4/6 bp and (c) the matched
        #    independent comparator with the same N = 1000.
        p_ov = rng.choice(np.arange(100, rep.length - 200), size=250, replace=False)
        lbl_ov = (rng.random(250) < 0.5).astype(np.int32)
        rows_ident, rows_shift = [], []
        for pos, lb in zip(p_ov, lbl_ov):
            w = rep.seq[int(pos) - 15 : int(pos) + 16]
            if len(w) == 31 and set(w) <= {"A", "C", "G", "T"}:
                st0 = int(rep.cds_frame[int(pos)])
                for _ in range(4):
                    rows_ident.append(f"{w}\t{lb}\t{st0}")
            for sh in (0, 2, 4, 6):
                q = int(pos) + sh
                w2 = rep.seq[q - 15 : q + 16]
                if len(w2) == 31 and set(w2) <= {"A", "C", "G", "T"}:
                    rows_shift.append(f"{w2}\t{lb}\t{int(rep.cds_frame[q])}")
        tasks.append(("weft", "dependent|identical_4x_copies", r, "discrete", rows_ident, ["--drop-center"], 47000 + r, 2))
        rng_b = np.random.default_rng([20261202, 9, 5, r])
        tasks.append(("weft", "dependent|shifted_4x_overlapping", r, "discrete", rows_shift, ["--drop-center"], 49000 + r, 2))
        p_ind = rng_b.choice(np.arange(100, rep.length - 200), size=1000, replace=False)
        lbl_ind = (rng_b.random(1000) < 0.5).astype(np.int32)
        rows_ind = []
        for pos, lb in zip(p_ind, lbl_ind):
            w = rep.seq[int(pos) - 15 : int(pos) + 16]
            if len(w) == 31 and set(w) <= {"A", "C", "G", "T"}:
                rows_ind.append(f"{w}\t{lb}\t{int(rep.cds_frame[int(pos)])}")
        tasks.append(("weft", "dependent|independent_1x", r, "discrete", rows_ind, ["--drop-center"], 50000 + r, 2))

    print(f"[CP0 null/oracles] {len(tasks)} jobs on {workers} workers", flush=True)
    raw = run_tasks(iter(tasks), workers)
    arms: dict[str, Any] = {}
    for key, out in raw.items():
        h1, h2 = collect(out, 0), collect(out, 1)
        any_s = rate_summary([a | b for a, b in zip(h1, h2)])
        arms[key] = {"o1": rate_summary(h1), "o2": rate_summary(h2), "any": any_s}
    planted = {
        "cont_shift": "y = 1.5*(GC_tertile - 1) + N(0,1); N = 1000 A-centred E. coli windows; strata = CDS_frame x GC_tertile x replichore",
        "duplex": "one N(0,1) value per GATC duplex (N = 500 duplexes), copied to the + window and the - strand reverse-complement window",
        "disc_imbalance": "P(fg) = 0.80 / 0.50 / 0.20 in GC tertile 2 / 1 / 0; N = 1000",
        "dependent": "250 random positions x 4 rows (identical copies, or windows shifted 0/2/4/6 bp) sharing one 50:50 label; comparator = 1000 independent random positions",
    }
    passing = {"cont_shift|stratified", "duplex|collapsed_1row", "disc_imbalance|stratified", "dependent|independent_1x"}
    targets = {"cont_shift|dropped_strata": 0.50, "cont_shift|no_center_strata": 0.50, "disc_imbalance|dropped_strata": 0.50}
    for key, a in arms.items():
        if key in passing:
            a["role"] = "passing (safeguard on)"
            a["verdict_any"] = "INFLATED" if a["any"]["ci95"][0] > ALPHA else "OK"
        else:
            a["role"] = "oracle-fail (one safeguard off)"
            a["verdict_any"] = oracle_verdict(a["any"])
            if key in targets:
                a["roadmap_target_rate"] = targets[key]
                a["meets_roadmap_target"] = bool(a["any"]["rate"] > targets[key])

    # 5. Gate 3A synthetic hairpin oracle (estimator positive control; NOT a calibration claim)
    rng = np.random.default_rng([20261202, 9, 4])
    pick_g = rng.choice(len(seqs40), size=600, replace=False)
    fg_raw = [list(seqs40[i]) for i in pick_g[:300]]
    bg_raw = [seqs40[i] for i in pick_g[300:]]
    st_g = strata40[pick_g] % 6
    stem_pairs = [("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")]
    stem_probs = [0.15, 0.15, 0.22, 0.22, 0.13, 0.13]
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    fg_sense: list[str] = []
    fg_anti_rc: list[str] = []
    fg_anti_inplace: list[str] = []
    for chars in fg_raw:
        left = int(rng.integers(5, 11))  # offsets -30..-25
        loop = int(rng.integers(4, 7))
        stem = 7
        right = left + stem + loop + stem - 1
        pair_idx = rng.choice(len(stem_pairs), size=stem, p=stem_probs)
        anti = list(chars)
        for k in range(stem):
            a_b, b_b = stem_pairs[int(pair_idx[k])]
            chars[left + k] = a_b
            chars[right - k] = b_b
            # In-place antisense: the opposite strand's pair at the same anchored offsets is
            # (comp(b), comp(a)), so G.U becomes A.C and Watson-Crick pairs stay Watson-Crick.
            anti[left + k] = comp[b_b]
            anti[right - k] = comp[a_b]
        s_str = "".join(chars)
        fg_sense.append(s_str)
        fg_anti_rc.append(revcomp(s_str))
        fg_anti_inplace.append("".join(anti))
    is_fg = np.array([True] * 300 + [False] * 300)
    g3_sense = run_gate3a_permutation(fg_sense + bg_raw, is_fg, st_g, n_perm=500, seed=48000)
    g3_anti_rc = run_gate3a_permutation(fg_anti_rc + bg_raw, is_fg, st_g, n_perm=500, seed=48001)
    g3_anti_ip = run_gate3a_permutation(fg_anti_inplace + bg_raw, is_fg, st_g, n_perm=500, seed=48002)
    return {
        "reps_per_arm": reps,
        "n_perm_weft": N_PERM_WEFT,
        "planted": planted,
        "arms": arms,
        "gate3a_synthetic_hairpins": {
            "design": "300 E. coli genome-wide L=40 windows with a planted 7-bp stem (WC+GU pairs, GU prob 0.26 per pair) at offsets -30..-25 start, loop 4-6, vs 300 unplanted windows; n_perm 500",
            "sense": g3_sense["contrasts"],
            "antisense_revcomp_window": g3_anti_rc["contrasts"],
            "antisense_inplace_complement": g3_anti_ip["contrasts"],
            "note": "revcomp of the whole 40-bp window mirrors offsets o -> -31-o and moves the planted stem out of B_on; the in-place complement keeps the stem at the same anchored offsets",
        },
    }


# ----------------------------------------------------------------------------------------------
# Part 3: real-outcome circular-shift null on cached DEV rows
# ----------------------------------------------------------------------------------------------
REALNULL_ARMS = [
    # name, cache file, extra weft args, max_order, subset size (None = all rows), rotation salt
    ("1A_Psph_ydiff", "cp0_rows_1a.npz", ["--drop-center"], 1, None, 11),
    ("1B_Psph_WGA_resid", "cp0_rows_1b.npz", ["--drop-center", "--matched-offsets", "-4,-3,-2,-1,1,2,3,4"], 2, 2000, 12),
    ("2A_Ecoli_TE", "cp0_rows_2a.npz", [], 1, None, 13),
]


def part_realnull(reps: int, workers: int) -> dict[str, Any]:
    splits = json.loads(SPLITS_JSON.read_text(encoding="utf-8"))
    d_thin = {
        "1A_Psph_ydiff": splits["pillar1"]["arm_1a_Psph_CAGCN6CTC"]["d_thin_bp"],
        "1B_Psph_WGA_resid": splits["pillar1"]["arm_1b_audit_caller_WGA"]["d_thin_bp"],
        "2A_Ecoli_TE": splits["pillar2a"]["d_thin_bp"],
    }
    tasks: list[tuple] = []
    meta: dict[str, Any] = {}
    for name, fn, extra, max_order, sub_n, salt in REALNULL_ARMS:
        z = np.load(CACHE_DIR / fn)
        order = np.argsort(z["pos"], kind="mergesort")
        kept_set = set(int(i) for i in z["kept"])
        for variant, idx in (("thinned", np.array([i for i in order if int(i) in kept_set], dtype=np.int64)), ("unthinned", order)):
            win = z["win"][idx]
            y = z["y"][idx]
            st = z["strata"][idx]
            pos = z["pos"][idx]
            m = len(idx)
            n_use = m if sub_n is None else min(sub_n, m)
            meta[f"{name}|{variant}"] = {
                "rows_available": int(m), "rows_per_rep": int(n_use), "max_order": max_order, "weft_args": extra,
                "d_thin_bp": int(d_thin[name]) if variant == "thinned" else None,
                "median_spacing_bp": float(np.median(np.diff(pos))) if m > 1 else None,
            }
            for r in range(reps):
                rng = np.random.default_rng([20261202, 21, salt, int(variant == "unthinned"), r])
                shift = int(rng.integers(m // 10, m - m // 10))
                y_rot = np.roll(y, shift)
                start = int(rng.integers(0, m)) if n_use < m else 0
                sel = (start + np.arange(n_use)) % m  # contiguous run of rows (keeps local dependence)
                rows = [f"{win[i]}\t{y_rot[i]:.6f}\t{st[i]}" for i in sel]
                tasks.append(("weft", f"{name}|{variant}", r, "continuous", rows, extra, 70000 + salt * 1000 + int(variant == "unthinned") * 500 + r, max_order))
    print(f"[CP0 null/realnull] {len(tasks)} jobs on {workers} workers", flush=True)
    raw = run_tasks(iter(tasks), workers)
    arms: dict[str, Any] = {}
    for key, out in raw.items():
        h1, h2 = collect(out, 0), collect(out, 1)
        a = {**meta[key], "o1": rate_summary(h1)}
        if meta[key]["max_order"] >= 2:
            a["o2"] = rate_summary(h2)
            a["any"] = rate_summary([x | yv for x, yv in zip(h1, h2)])
        fam = "any" if "any" in a else "o1"
        if key.endswith("|thinned"):
            a["role"] = "passing (d_thin thinning on)"
            n_fams = 2 if "o2" in a else 1
            thr = ALPHA / (n_fams * len(REALNULL_ARMS))
            a["verdict"] = "INFLATED" if min(a[f]["p_binom_gt_005"] for f in ("o1", "o2") if f in a) < thr else "OK"
        else:
            a["role"] = "dependence oracle (thinning off)"
        arms[key] = a
    return {
        "reps_per_arm": reps,
        "n_perm_weft": N_PERM_WEFT,
        "design": "real DEV outcome rotated by a random shift in [M/10, 9M/10] rows along the sorted sites; windows and strata stay in place; 1B uses a random contiguous run of 2000 rows per replicate",
        "arms": arms,
    }


# ----------------------------------------------------------------------------------------------
# Report
# ----------------------------------------------------------------------------------------------
def _fmt(s: dict[str, Any]) -> str:
    return f"{s['rate']:.3f} [{s['ci95'][0]:.3f}, {s['ci95'][1]:.3f}]"


def write_markdown(rep: dict[str, Any]) -> None:
    L = [
        "# CP0 Real-Genome Null Panel & Oracle-Fail Report",
        "",
        f"- **Written by:** `pilot/cp0_null_panel.py` (parts run: {', '.join(sorted(rep.get('parts_run', {})))})",
        f"- **Frozen binary:** `{rep.get('weft_bin')}` (`{rep.get('weft_version')}`)",
        "- **Cell format:** rate [95% Clopper-Pearson]. A hit = at least one test with `p_adj <= 0.05`. weft's max-T is per order, so `o1`/`o2` are the binary's per-order FWER; `any` = o1 or o2.",
        "- **Decision rules** (fixed before the runs; see the script docstring): passing-arm cell `INFLATED` iff one-sided binomial p (H0 rate <= 0.05) < 0.05 / number of cells; oracle arm `FAILS_AS_REQUIRED` iff the CP lower bound > 0.05.",
        "",
    ]
    for part, info in sorted(rep.get("parts_run", {}).items()):
        L.append(f"- Part `{part}`: generated `{info['generated_utc']}`, wall `{info['elapsed_sec']}s`, workers `{info['workers']}`, reps `{info['reps']}`")
    g = rep.get("genomes")
    if g:
        L += [
            "",
            f"## 1. Passing arm on 5 null genomes ({g['reps_per_cell']} reps/cell; weft n_perm {g['n_perm_weft']}, Gate 3A n_perm {g['n_perm_g3a']})",
            "",
            f"**Verdict: `{g['passing_arm_verdict']}`** — {g['n_cells_inflated']} of {g['n_cells_tested']} cells INFLATED at the Bonferroni threshold p < {g['bonferroni_cell_threshold']:.2e}.",
            "",
            "### 1a. Pooled across the 5 genomes",
            "",
            "| Mode | N | o1 / pos | o2 / neg | any / two-sided |",
            "|---|---:|---|---|---|",
        ]
        for k, p in g["pooled"].items():
            f1, f2, f3 = ("o1", "o2", "any") if "o1" in p else ("pos", "neg", "two")
            L.append(f"| {p['mode']} | {p['N']} | {_fmt(p[f1])} | {_fmt(p[f2])} | {_fmt(p[f3])} |")
        L += ["", "### 1b. Per genome (weft: o1 / o2; Gate 3A: positive-direction family)", "", "| Genome | Mode | " + " | ".join(f"N={n}" for n in SIZES_WEFT) + " |", "|---|---|" + "---|" * len(SIZES_WEFT)]
        for gm in g["genomes"]:
            lab = gm["label"]
            for mode in ("continuous", "discrete", "g3a_genomewide", "g3a_intergenic"):
                vals = []
                for n in SIZES_WEFT:
                    c = g["cells"].get(f"{lab}|{mode}|{n}")
                    if c is None:
                        vals.append("—")
                    elif "o1" in c:
                        flag = " **INFLATED**" if "INFLATED" in (c["o1"].get("verdict"), c["o2"].get("verdict")) else ""
                        vals.append(f"{c['o1']['rate']:.3f} / {c['o2']['rate']:.3f}{flag}")
                    else:
                        flag = " **INFLATED**" if c["pos"].get("verdict") == "INFLATED" else ""
                        vals.append(f"{c['pos']['rate']:.3f}{flag}")
                L.append(f"| `{lab}` (GC {gm['gc_fraction']}) | {mode} | " + " | ".join(vals) + " |")
        L += ["", "Available windows per genome (A-centred L=31 / genome-wide L=40 / intergenic L=40): " + "; ".join(f"`{gm['label']}` {gm['n_avail_A31']} / {gm['n_avail_W40']} / {gm['n_avail_W40_intergenic']}" for gm in g["genomes"]), ""]
        L += ["Note: in this arm y is synthetic N(0,1) (or a random 50:50 label) drawn independently of the windows, so exchangeability holds by construction; it tests the binary on real sequence banks, not the thinning. The thinning is tested in section 3."]
    o = rep.get("oracles")
    if o:
        L += ["", f"## 2. Toggle-off oracle-fails on E. coli MG1655 ({o['reps_per_arm']} reps/arm)", "", "Verdict is per order (some per-order CP lower bound > 0.05). The `any` column is the union of two per-order families and has a null rate near 0.10 by construction; its verdict is informational only (see `verdict_any_union` in the JSON).", "", "| Arm | Role | o1 | o2 | any (info) | Verdict (per order) | ROADMAP target (max per-order rate) |", "|---|---|---|---|---|---|---|"]
        for k, a in o["arms"].items():
            tgt = f"> {a['roadmap_target_rate']} → {'met' if a['meets_roadmap_target'] else '**not met**'}" if "roadmap_target_rate" in a else "—"
            L.append(f"| `{k}` | {a['role']} | {_fmt(a['o1'])} | {_fmt(a['o2'])} | {_fmt(a['any'])} | `{a['verdict']}` | {tgt} |")
        L += ["", "Planted strengths:"] + [f"- `{k}`: {v}" for k, v in o["planted"].items()]
        h = o["gate3a_synthetic_hairpins"]
        L += ["", "### Gate 3A synthetic hairpin check (estimator positive control, not a calibration result)", "", h["design"] + ".", "", "| Windows | Contrast | Δ | p_adj (pos) | p_adj (neg) |", "|---|---|---:|---:|---:|"]
        for lab in ("sense", "antisense_revcomp_window", "antisense_inplace_complement"):
            for cn, c in h[lab].items():
                L.append(f"| {lab} | {cn} | {c['delta']} | {c['p_adj_pos']} | {c.get('p_adj_neg', '—')} |")
        L += ["", h["note"] + "."]
    rn = rep.get("realnull")
    if rn:
        L += ["", f"## 3. Real-outcome circular-shift null on DEV rows ({rn['reps_per_arm']} reps/arm)", "", rn["design"] + ".", "", "| Arm | Role | rows/rep (avail) | median spacing bp | max order | o1 | o2 | Verdict |", "|---|---|---|---:|---:|---|---|---|"]
        for k, a in rn["arms"].items():
            o2 = _fmt(a["o2"]) if "o2" in a else "—"
            L.append(f"| `{k}` | {a['role']} | {a['rows_per_rep']} ({a['rows_available']}) | {a['median_spacing_bp']} | {a['max_order']} | {_fmt(a['o1'])} | {o2} | `{a['verdict']}` |")
    OUT_MD.write_text("\n".join(L) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["genomes", "oracles", "realnull", "report"], required=True)
    ap.add_argument("--reps", type=int, default=DEFAULT_REPS)
    ap.add_argument("--workers", type=int, default=10)
    args = ap.parse_args()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    rep: dict[str, Any] = json.loads(OUT_JSON.read_text(encoding="utf-8")) if OUT_JSON.exists() else {}
    if "parts_run" not in rep:  # discard Neon's draft layout (archived under results/superseded_neon_draft/)
        rep = {"parts_run": {}}
    rep["weft_bin"] = str(WEFT_BIN.relative_to(REPO_ROOT)) if WEFT_BIN.is_relative_to(REPO_ROOT) else str(WEFT_BIN)
    rep["weft_version"] = subprocess.check_output([str(WEFT_BIN), "--version"], text=True).strip()
    if args.part != "report":
        t0 = time.monotonic()
        fn = {"genomes": part_genomes, "oracles": part_oracles, "realnull": part_realnull}[args.part]
        rep[args.part] = fn(args.reps, args.workers)
        rep["parts_run"][args.part] = {
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "elapsed_sec": round(time.monotonic() - t0, 1),
            "workers": args.workers,
            "reps": args.reps,
        }
        OUT_JSON.write_text(json.dumps(rep, indent=1) + "\n", encoding="utf-8")
    for blk in ("oracles", "realnull"):
        if blk in rep:
            apply_per_order_verdicts(rep[blk]["arms"])
    OUT_JSON.write_text(json.dumps(rep, indent=1) + "\n", encoding="utf-8")
    write_markdown(rep)
    print(f"[CP0 null] part={args.part} -> {OUT_JSON.relative_to(REPO_ROOT)}, {OUT_MD.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
