#!/usr/bin/env python3
"""CP1 Gate 3: Bacterial RNA 3'-End Structure (Sub-gate 3A) & RNAfold Residual Audit (Sub-gate 3C).

Sub-gate 3B (Pillar 2B NusA perturbation) was ABORTED at CP0 by its pre-registered abort rule
(ACF rule unsatisfied across lags up to 5 kb; thinned N_dev = 201 < 500) and is NOT run here.

Enforces Pass 2 audit steers:
  - Steer 3: Matched random intergenic background on NC_000913.2 (bact_k50_mask, d_thin=250,
    excluding +/-100 bp around called Rend-seq 3'-ends, 1:1 matched per local_GC_tertile x replichore).
    Antisense sign-reversal clause dropped from kill rule before examining terminator outcomes;
    mirrored-band symmetry reported descriptively only.
  - Steer 4 / Vault guard: B. subtilis VAL_DEV rows verified non-vault (mod 5 in {0,1,2}, outside
    5-kb buffers) and matched row-for-row against SHA256-locked splits/p2a_{dev,val_dev}_manifest.tsv.
    VAULT_FINAL species (C. vibrioides, V. natriegens) are never extracted or opened.
  - Steer 17: Reads scan_tier from results/cp0_splits_and_power.json and enforces max_order <= 1
    under 'order1_and_1df_only'.
  - Steer 18: Per-order Bonferroni alpha = 0.05 / n_orders (0.05 for order-1-only Sub-gate 3C).

Writes:
  - results/cp1_gate3.json
  - results/cp1_gate3.md
"""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, pearsonr

from bact_prep import (
    assign_replichore,
    bsub_block_split,
    build_bact_k50_mask,
    local_gc_fraction,
    revcomp,
    thin_indices_sorted,
    window_passes_mask,
)
from cp0_baselines import feat_3mer_dinuc_gc, feat_mfe_utract, kfold_oof, oof_r2
from cp0_splits_and_power import load_nc000913_2
from gate3a_driver import OFFSETS as G3A_OFFSETS, run_gate3a_permutation

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
CACHE_DIR = DATA_DIR / "cache"
SPLITS_DIR = REPO_ROOT / "splits"
RESULTS_DIR = REPO_ROOT / "results"
WEFT_BIN = Path(os.environ.get("WEFT_BIN", str(DATA_DIR / "weft_target/release/weft")))

BASES = ("A", "C", "G", "T")
BASE_TO_IDX = {b: i for i, b in enumerate(BASES)}


def enforce_scan_tier(tier: str, requested_order: int) -> int:
    """Steer 17 enforcement: refuse any scan wider than the CP0-locked scan_tier."""
    if tier == "DROP_N_LT_500":
        raise RuntimeError(f"Steer 17 guard: arm aborted at CP0 (scan_tier={tier}).")
    if tier == "order1_and_1df_only":
        if requested_order > 1:
            raise RuntimeError(f"Steer 17 violation: requested max_order={requested_order} under tier={tier}.")
        return 1
    if tier == "order1_order2":
        if requested_order > 2:
            raise RuntimeError(f"Steer 17 violation: requested max_order={requested_order} under tier={tier}.")
        return requested_order
    if tier == "order1_order2_order3(min_exp=5)":
        if requested_order > 3:
            raise RuntimeError(f"Steer 17 violation: requested max_order={requested_order} under tier={tier}.")
        return requested_order
    raise ValueError(f"Unknown scan_tier: {tier}")


def verify_manifest_match(manifest_path: Path, pos: np.ndarray, strand: np.ndarray, is_bsub: bool = False) -> None:
    """Verify cached rows match the SHA256-locked manifest row-for-row and contain zero vault positions."""
    lines = manifest_path.read_text(encoding="utf-8").splitlines()[1:]
    m_pos = np.array([int(ln.split("\t")[1]) for ln in lines], dtype=np.int64)
    m_str = np.array([ln.split("\t")[2] for ln in lines])
    if len(m_pos) != len(pos) or not np.array_equal(m_pos, pos) or not np.array_equal(m_str, strand):
        raise AssertionError(f"Manifest mismatch against {manifest_path.name}: {len(m_pos)} vs {len(pos)}")
    if is_bsub:
        bad = [int(p) for p in pos if bsub_block_split(int(p)) in ("VAULT_FINAL", "BUFFER")]
        if bad:
            raise RuntimeError(f"VAULT_FINAL guard failed: {len(bad)} forbidden B. subtilis positions found!")


def run_weft_continuous(
    wins: list[str],
    y: np.ndarray,
    strata: np.ndarray,
    max_order: int,
    n_perm: int,
    seed: int,
    offsets: list[int],
    threads: int = 10,
) -> dict[str, Any]:
    """Run frozen WEFT v1.0.0 binary in continuous mode and parse summary + order1 TSV."""
    if not WEFT_BIN.exists():
        raise FileNotFoundError(f"Frozen WEFT binary not found at {WEFT_BIN}")
    with tempfile.TemporaryDirectory(prefix="cp1_g3_") as td:
        tdp = Path(td)
        in_tsv = tdp / "in.tsv"
        out_pref = tdp / "out"
        with in_tsv.open("wt", encoding="utf-8") as fh:
            for w, yv, st in zip(wins, y, strata):
                fh.write(f"{w}\t{yv:.8f}\t{int(st)}\n")
        cmd = [
            str(WEFT_BIN),
            "continuous",
            "--input",
            str(in_tsv),
            "--output-prefix",
            str(out_pref),
            "--max-order",
            str(max_order),
            "--n-perm",
            str(n_perm),
            "--seed",
            str(seed),
            "--threads",
            str(threads),
            "--offsets",
            ",".join(str(o) for o in offsets),
            "--quiet",
        ]
        t0 = time.monotonic()
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        elapsed = round(time.monotonic() - t0, 2)
        summary = json.loads((tdp / "out.summary.json").read_text(encoding="utf-8"))
        o1_rows: list[dict[str, Any]] = []
        o1_path = tdp / "out.order1.tsv"
        if o1_path.exists():
            lines = o1_path.read_text(encoding="utf-8").splitlines()
            hdr = lines[0].split("\t")
            for ln in lines[1:]:
                if not ln.strip():
                    continue
                parts = ln.split("\t")
                row: dict[str, Any] = {}
                for k, v in zip(hdr, parts):
                    try:
                        row[k] = int(v) if k in ("pos_idx", "offset", "excluded") else float(v)
                    except ValueError:
                        row[k] = v
                o1_rows.append(row)
        return {
            "elapsed_sec": elapsed,
            "cmd": cmd,
            "summary": summary,
            "order1": o1_rows,
            "stderr": res.stderr.strip(),
        }


def build_matched_intergenic_ecoli(
    fg_pos: np.ndarray,
    all_ec_peaks_pos: np.ndarray,
    d_thin: int,
    seed: int = 20261202,
) -> tuple[list[str], np.ndarray, np.ndarray, dict[str, Any]]:
    """Build bact_k50_mask-passing, d_thin-thinned, non-overlapping intergenic L=40 background on NC_000913.2,
    matched 1:1 to fg terminators within (local_GC_tertile x replichore) strata.
    """
    g_ec = load_nc000913_2()
    build_bact_k50_mask(g_ec)
    rep = g_ec["NC_000913.2"]
    n = rep.length

    # Compute fg GC tertile boundaries & 6 strata (local_GC_bin x replichore)
    fg_gcs = np.array([local_gc_fraction(rep.seq, int(p)) for p in fg_pos], dtype=np.float64)
    q1, q2 = np.quantile(fg_gcs, [1.0 / 3.0, 2.0 / 3.0])
    fg_gc_bin = np.where(fg_gcs <= q1, 0, np.where(fg_gcs <= q2, 1, 2)).astype(np.int32)
    fg_repl = np.array([assign_replichore(rep, int(p)) for p in fg_pos], dtype=np.int32)
    fg_strata = (fg_gc_bin * 2 + fg_repl).astype(np.int64)

    # Mark exclusion zone +/- 100 bp around ALL called E. coli Rend-seq peaks (even unthinned)
    excl = np.zeros(n, dtype=bool)
    for p in all_ec_peaks_pos:
        lo = max(0, int(p) - 100)
        hi = min(n, int(p) + 101)
        excl[lo:hi] = True

    # Collect all mask-passing intergenic anchors (step 10 bp before d_thin thinning for dense coverage)
    cand_pos: list[int] = []
    for p0 in range(60, n - 60, 10):
        if excl[p0] or rep.cds_frame[p0] != 3:
            continue
        # Check mask for both possible orientations so strand assignment is mask-neutral
        if window_passes_mask(rep, p0 - 35, 40) and window_passes_mask(rep, p0 - 4, 40):
            cand_pos.append(p0)

    cand_arr = np.array(cand_pos, dtype=np.int64)
    kept_idx = thin_indices_sorted(cand_arr, d_thin=d_thin, chrom_len=n, is_circular=True)
    bg_pool_pos = cand_arr[kept_idx]

    rng = np.random.default_rng(seed)
    bg_pool_strands = np.where(rng.random(len(bg_pool_pos)) < 0.5, "+", "-")
    bg_pool_gcs = np.array([local_gc_fraction(rep.seq, int(p)) for p in bg_pool_pos], dtype=np.float64)
    bg_pool_gc_bin = np.where(bg_pool_gcs <= q1, 0, np.where(bg_pool_gcs <= q2, 1, 2)).astype(np.int32)
    bg_pool_repl = np.array([assign_replichore(rep, int(p)) for p in bg_pool_pos], dtype=np.int32)
    bg_pool_strata = (bg_pool_gc_bin * 2 + bg_pool_repl).astype(np.int64)

    # Sample 1:1 matched background per stratum (up to stratum availability)
    picked_pos: list[int] = []
    picked_wins: list[str] = []
    picked_strata: list[int] = []
    stratum_counts: dict[str, dict[str, int]] = {}
    for s in range(6):
        n_fg_s = int(np.sum(fg_strata == s))
        avail_idx = np.flatnonzero(bg_pool_strata == s)
        take = min(n_fg_s, len(avail_idx))
        chosen = rng.choice(avail_idx, size=take, replace=False) if take > 0 else np.empty(0, dtype=np.int64)
        for idx in chosen:
            p0 = int(bg_pool_pos[idx])
            st = str(bg_pool_strands[idx])
            w = rep.seq[p0 - 35 : p0 + 5] if st == "+" else revcomp(rep.seq[p0 - 4 : p0 + 36])
            picked_pos.append(p0)
            picked_wins.append(w)
            picked_strata.append(s)
        stratum_counts[str(s)] = {"n_fg": n_fg_s, "n_bg_avail": int(len(avail_idx)), "n_bg_picked": int(take)}

    meta = {
        "d_thin_bp": d_thin,
        "gc_tertile_edges": [round(float(q1), 4), round(float(q2), 4)],
        "n_bg_pool_thinned": int(len(bg_pool_pos)),
        "n_bg_matched": int(len(picked_wins)),
        "stratum_counts": stratum_counts,
    }
    return picked_wins, np.array(picked_strata, dtype=np.int64), fg_strata, meta


def run_subgate_3a(
    ec_wins: list[str],
    ec_pos: np.ndarray,
    all_ec_pos: np.ndarray,
    d_thin: int,
) -> dict[str, Any]:
    """Sub-gate 3A: Positive control — anchored RNA hairpin geometry vs matched intergenic windows."""
    print("[CP1 3A] Building matched E. coli intergenic background and running Gate 3A permutations...", flush=True)
    bg_wins, bg_strata, fg_strata, bg_meta = build_matched_intergenic_ecoli(ec_pos, all_ec_pos, d_thin=d_thin)

    # 1. Primary sense terminators vs matched intergenic
    all_seqs = list(ec_wins) + list(bg_wins)
    is_fg = np.array([True] * len(ec_wins) + [False] * len(bg_wins), dtype=bool)
    strata_both = np.concatenate([fg_strata, bg_strata])
    sense_res = run_gate3a_permutation(all_seqs, is_fg, strata_both, n_perm=1000, seed=271828)

    # 2. Split random-intergenic negative control (50/50 within stratum)
    rng_neg = np.random.default_rng(20261202)
    neg_fg = np.zeros(len(bg_wins), dtype=bool)
    for s in np.unique(bg_strata):
        loc = np.flatnonzero(bg_strata == s)
        if len(loc) >= 2:
            neg_fg[rng_neg.choice(loc, size=len(loc) // 2, replace=False)] = True
    split_neg_res = run_gate3a_permutation(list(bg_wins), neg_fg, bg_strata, n_perm=1000, seed=271829)

    # 3. 1-line distinct-3-mer / dinucleotide + GC baseline on sense vs matched intergenic
    x_3m = feat_3mer_dinuc_gc(all_seqs)
    y_bin = is_fg.astype(np.float64)
    pred_3m = kfold_oof(x_3m, y_bin, np.random.default_rng(20261203))
    u_3m = mannwhitneyu(pred_3m[is_fg], pred_3m[~is_fg], alternative="greater")
    auc_3m = float(u_3m.statistic) / (float(np.sum(is_fg)) * float(np.sum(~is_fg)))

    # 4. Descriptive estimator-symmetry check ONLY (not part of pass/fail rule per Pass 2 Steer 3)
    # In-place complement maps G-U -> C-A identically, verifying strand sign-sensitivity of T_gu_ac.
    _comp = str.maketrans("ACGT", "TGCA")
    anti_inplace = [w.translate(_comp) for w in ec_wins]
    anti_desc_res = run_gate3a_permutation(anti_inplace + list(bg_wins), is_fg, strata_both, n_perm=400, seed=271830)

    c = sense_res["contrasts"]
    sense_all_pass = all(c[k]["p_adj_pos"] <= 0.05 for k in ("T_comp", "T_gu_ac", "T_diag"))
    split_neg_pass = not bool(split_neg_res["any_sig_pos_05"])
    passed = bool(sense_all_pass and split_neg_pass)

    return {
        "background_meta": bg_meta,
        "sense_vs_intergenic": sense_res,
        "split_intergenic_neg_control": split_neg_res,
        "baseline_3mer_dinuc_gc": {
            "oof_auc": round(auc_3m, 4),
            "p_mannwhitney": float(u_3m.pvalue),
        },
        "antisense_inplace_descriptive_only": {
            "note": "Removed from kill rule per Pass 2 Steer 3 (in-place complement mathematically negates GU-AC); reported descriptively only.",
            "contrasts": anti_desc_res["contrasts"],
        },
        "criteria": {
            "sense_all_3_p_adj_pos_le_005": sense_all_pass,
            "split_intergenic_neg_p_adj_pos_gt_005": split_neg_pass,
        },
        "passed": passed,
    }


def onehot_offsets(wins: list[str], offsets: list[int]) -> np.ndarray:
    """Build 3-column (drop-'T' reference) one-hot matrix per offset in [-35, +4]."""
    n = len(wins)
    if not offsets:
        return np.zeros((n, 0), dtype=np.float64)
    cols = []
    for off in offsets:
        idx = off + 35
        mat = np.zeros((n, 3), dtype=np.float64)
        for i, w in enumerate(wins):
            b = BASE_TO_IDX.get(w[idx], 3)
            if b < 3:
                mat[i, b] = 1.0
        cols.append(mat)
    return np.hstack(cols)


def offset_base_effects(wins: list[str], resid: np.ndarray, offset: int) -> dict[str, float]:
    """Centered mean residual per base A/C/G/T at a given offset."""
    idx = offset + 35
    mu = float(np.mean(resid))
    out: dict[str, float] = {}
    for b in BASES:
        vals = [resid[i] for i, w in enumerate(wins) if w[idx] == b]
        out[b] = round(float(np.mean(vals) - mu), 5) if vals else 0.0
    return out


def run_subgate_3c(
    scan_tier_2a: str,
    ec_wins: list[str],
    ec_te: np.ndarray,
    ec_strata: np.ndarray,
    bs_wins: list[str],
    bs_te: np.ndarray,
) -> dict[str, Any]:
    """Sub-gate 3C: RNAfold MFE + U-tract residual audit (E. coli DEV -> B. subtilis VAL_DEV)."""
    max_order = enforce_scan_tier(scan_tier_2a, requested_order=1)
    alpha_per_order = 0.05 / max_order  # 0.05 for order-1-only (Steer 18)

    print(f"[CP1 3C] Computing RNAfold MFE + U-tract features (DEV N={len(ec_wins)}, VAL_DEV N={len(bs_wins)})...", flush=True)
    x_ec = feat_mfe_utract(np.array(ec_wins))
    x_bs = feat_mfe_utract(np.array(bs_wins))

    # 5-fold OOF baseline residuals on DEV (matching cp0_baselines.py seed)
    rng = np.random.default_rng([20261202, 41, len("Pillar 2A E. coli Rend-seq TE (DEV, thinned)")])
    pred_oof_ec = kfold_oof(x_ec, ec_te, rng)
    r2_base_ec_oof = oof_r2(ec_te, pred_oof_ec)
    resid_ec_oof = ec_te - pred_oof_ec

    # Full-DEV OLS baseline -> strictly held-out VAL_DEV prediction
    xd_ec = np.column_stack([np.ones(len(ec_te)), x_ec])
    xd_bs = np.column_stack([np.ones(len(bs_te)), x_bs])
    beta_base, *_ = np.linalg.lstsq(xd_ec, ec_te, rcond=None)
    pred_base_bs = xd_bs @ beta_base
    r2_base_bs = oof_r2(bs_te, pred_base_bs)
    resid_bs = bs_te - pred_base_bs

    # Also compute mean-recalibrated VAL_DEV baseline (sensitivity in case mean TE shifts across species)
    intercept_shift = float(np.mean(bs_te - pred_base_bs))
    r2_base_bs_recentered = oof_r2(bs_te, pred_base_bs + intercept_shift)

    # Run frozen weft continuous --max-order 1 on DEV OOF residuals
    offsets_40 = [int(o) for o in G3A_OFFSETS]
    print("[CP1 3C] Running frozen weft continuous (--max-order 1, 5000 perms) on E. coli DEV residuals...", flush=True)
    weft_res = run_weft_continuous(
        wins=ec_wins,
        y=resid_ec_oof,
        strata=ec_strata,
        max_order=max_order,
        n_perm=5000,
        seed=271828,
        offsets=offsets_40,
    )

    o1_active = [r for r in weft_res["order1"] if int(r.get("excluded", 0)) == 0]
    o1_sorted = sorted(o1_active, key=lambda r: (r["p_adj"], r["p_emp"], -r["f1"]))
    sig_rows = [r for r in o1_sorted if float(r["p_adj"]) <= alpha_per_order]
    sig_offsets = [int(r["offset"]) for r in sig_rows]

    # Evaluate strictly held-out Delta R^2 on B. subtilis VAL_DEV using E. coli DEV-fitted weights ONLY
    if sig_offsets:
        oh_ec = onehot_offsets(ec_wins, sig_offsets)
        oh_bs = onehot_offsets(bs_wins, sig_offsets)

        # Primary: joint OLS (MFE+U-tract + sig_offsets) fitted strictly on E. coli DEV
        x_full_ec = np.column_stack([xd_ec, oh_ec])
        x_full_bs = np.column_stack([xd_bs, oh_bs])
        beta_full, *_ = np.linalg.lstsq(x_full_ec, ec_te, rcond=None)
        pred_full_bs = x_full_bs @ beta_full
        r2_full_bs = oof_r2(bs_te, pred_full_bs)
        delta_r2_val_joint = r2_full_bs - r2_base_bs
        r2_full_bs_rec = oof_r2(bs_te, pred_full_bs + float(np.mean(bs_te - pred_full_bs)))
        delta_r2_val_recentered = r2_full_bs_rec - r2_base_bs_recentered

        # Stage-2 residual-only OLS fitted on E. coli OOF residuals
        x_res_ec = np.column_stack([np.ones(len(ec_te)), oh_ec])
        x_res_bs = np.column_stack([np.ones(len(bs_te)), oh_bs])
        beta_res, *_ = np.linalg.lstsq(x_res_ec, resid_ec_oof, rcond=None)
        pred_stage2_bs = pred_base_bs + (x_res_bs @ beta_res)
        r2_stage2_bs = oof_r2(bs_te, pred_stage2_bs)
        delta_r2_val_stage2 = r2_stage2_bs - r2_base_bs

        # Cross-species base-effect replication per significant offset
        sig_details = []
        for r in sig_rows:
            off = int(r["offset"])
            eff_ec = offset_base_effects(ec_wins, resid_ec_oof, off)
            eff_bs = offset_base_effects(bs_wins, resid_bs, off)
            v_ec = np.array([eff_ec[b] for b in BASES])
            v_bs = np.array([eff_bs[b] for b in BASES])
            corr = float(pearsonr(v_ec, v_bs)[0]) if (np.std(v_ec) > 0 and np.std(v_bs) > 0) else 0.0
            sig_details.append({
                "offset": off,
                "f1": r.get("f1"),
                "r2_1": r.get("r2_1"),
                "p_emp": r.get("p_emp"),
                "p_adj": r.get("p_adj"),
                "ecoli_dev_base_effects": eff_ec,
                "bsub_val_base_effects": eff_bs,
                "cross_species_effect_r": round(corr, 4),
            })
    else:
        r2_full_bs = r2_base_bs
        delta_r2_val_joint = 0.0
        delta_r2_val_recentered = 0.0
        r2_stage2_bs = r2_base_bs
        delta_r2_val_stage2 = 0.0
        sig_details = []

    # Sensitivity check: extended baseline (MFE + U-tract + 3-mer/dinuc + GC)
    x_ext_ec = np.column_stack([x_ec, feat_3mer_dinuc_gc(ec_wins)[:, :-1]])  # drop duplicate GC col
    pred_ext_ec = kfold_oof(x_ext_ec, ec_te, np.random.default_rng(20261204))
    resid_ext_ec = ec_te - pred_ext_ec
    weft_ext = run_weft_continuous(
        wins=ec_wins,
        y=resid_ext_ec,
        strata=ec_strata,
        max_order=max_order,
        n_perm=2000,
        seed=271829,
        offsets=offsets_40,
    )
    ext_active = [r for r in weft_ext["order1"] if int(r.get("excluded", 0)) == 0]
    ext_sig = [r for r in sorted(ext_active, key=lambda r: (r["p_adj"], r["p_emp"], -r["f1"])) if float(r["p_adj"]) <= alpha_per_order]

    passed = bool(len(sig_offsets) >= 1 and delta_r2_val_joint >= 0.03)
    return {
        "scan_tier_enforced": scan_tier_2a,
        "max_order_enforced": max_order,
        "alpha_per_order": alpha_per_order,
        "n_dev": int(len(ec_wins)),
        "n_val_nonvault": int(len(bs_wins)),
        "baseline_ecoli_dev_oof_r2": round(r2_base_ec_oof, 5),
        "baseline_bsub_val_r2": round(r2_base_bs, 5),
        "baseline_bsub_val_r2_recentered": round(r2_base_bs_recentered, 5),
        "weft_dev_elapsed_sec": weft_res["elapsed_sec"],
        "weft_dev_min_p_adj": float(o1_sorted[0]["p_adj"]) if o1_sorted else 1.0,
        "n_sig_offsets_dev": len(sig_offsets),
        "sig_offsets_dev": sig_offsets,
        "sig_details": sig_details,
        "top10_order1_dev": o1_sorted[:10],
        "heldout_val_bsub": {
            "r2_base": round(r2_base_bs, 5),
            "r2_full_joint_dev_fit": round(r2_full_bs, 5),
            "delta_r2_joint": round(delta_r2_val_joint, 5),
            "delta_r2_recentered": round(delta_r2_val_recentered, 5),
            "r2_stage2_resid_fit": round(r2_stage2_bs, 5),
            "delta_r2_stage2": round(delta_r2_val_stage2, 5),
        },
        "sensitivity_extended_3mer_baseline": {
            "oof_r2_ecoli_dev": round(oof_r2(ec_te, pred_ext_ec), 5),
            "n_sig_offsets_dev": len(ext_sig),
            "sig_offsets_dev": [int(r["offset"]) for r in ext_sig],
            "min_p_adj": float(min(r["p_adj"] for r in weft_ext["order1"])) if weft_ext["order1"] else 1.0,
        },
        "criteria": {
            "n_sig_dev_ge_1": len(sig_offsets) >= 1,
            "heldout_delta_r2_ge_003": delta_r2_val_joint >= 0.03,
        },
        "passed": passed,
    }


def write_markdown(rep: dict[str, Any]) -> None:
    g3a = rep["subgate_3a"]
    g3c = rep["subgate_3c"]
    md = [
        "# CP1 Gate 3 Report — Bacterial RNA 3'-End Structure & `RNAfold` Residual Audit",
        "",
        f"- **Generated (UTC):** `{rep['generated_utc']}` | **Elapsed:** `{rep['elapsed_sec']}s` | **Frozen binary:** `{rep['weft_bin']}`",
        f"- **Overall Gate 3 Verdict:** **`{rep['gate3_verdict']}`**",
        f"  - Sub-gate 3A (Positive Control): **`{'PASS' if g3a['passed'] else 'FAIL'}`**",
        "  - Sub-gate 3B (NusA Perturbation): **`ABORTED AT CP0`** (ACF rule unsatisfied; thinned `N_dev = 201 < 500`)",
        f"  - Sub-gate 3C (`RNAfold` Residual Audit, `order1_and_1df_only`): **`{'PASS' if g3c['passed'] else 'FAIL'}`**",
        "",
        "## 1. Sub-gate 3A — Anchored RNA Hairpin Geometry (`GSE95211` *E. coli* `DEV`, `L = 40`)",
        "",
        f"Matched intergenic background: `N_bg = {g3a['background_meta']['n_bg_matched']}` vs `N_fg = {g3a['sense_vs_intergenic']['n_fg']}` (from `{g3a['background_meta']['n_bg_pool_thinned']}` thinned mask-passing intergenic windows excluding `±100 bp` of peaks; 1:1 matched on `local_GC_tertile × replichore`).",
        "",
        "| Run | Contrast | fg | bg | Δ | z_perm | p_raw (pos) | p_adj (pos) |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for label, block in (("Sense vs Intergenic", g3a["sense_vs_intergenic"]), ("Split Intergenic (Neg Control)", g3a["split_intergenic_neg_control"])):
        for cname in ("T_comp", "T_gu_ac", "T_diag"):
            c = block["contrasts"][cname]
            md.append(f"| {label} | `{cname}` | {c['fg']} | {c['bg']} | {c['delta']} | {c['z_perm']} | {c['p_raw_pos']} | **{c['p_adj_pos']}** |")
    b3m = g3a["baseline_3mer_dinuc_gc"]
    anti = g3a["antisense_inplace_descriptive_only"]["contrasts"]["T_gu_ac"]
    md += [
        "",
        f"- **1-line 3-mer/dinucleotide + GC baseline (5-fold OOF):** AUC = `{b3m['oof_auc']}`, Mann–Whitney `p = {b3m['p_mannwhitney']:.3e}`.",
        f"- **Descriptive estimator-symmetry check (in-place complement, NOT in kill rule per Steer 3):** `T_gu_ac` Δ = `{anti['delta']}`, `p_adj_neg = {anti['p_adj_neg']}`.",
        "",
        "## 2. Sub-gate 3C — `RNAfold` MFE + U-Tract Residual Audit (*E. coli* `DEV` → *B. subtilis* `VAL_DEV`)",
        "",
        f"- **Enforced Tier (Steer 17/18):** `{g3c['scan_tier_enforced']}` → `--max-order {g3c['max_order_enforced']}`, `alpha = {g3c['alpha_per_order']}`.",
        f"- **Baseline MFE + U-tract + GC OLS:** *E. coli* `DEV` (`N = {g3c['n_dev']}`) 5-fold OOF $R^2$ = `{g3c['baseline_ecoli_dev_oof_r2']}`; *B. subtilis* `VAL_DEV` (`N = {g3c['n_val_nonvault']}`, non-vault blocks only) held-out baseline $R^2$ = `{g3c['baseline_bsub_val_r2']}` (recentered: `{g3c['baseline_bsub_val_r2_recentered']}`).",
        f"- **WEFT continuous (`DEV` residuals, 5,000 perms):** `{g3c['n_sig_offsets_dev']}` significant offset(s) at `p_adj <= {g3c['alpha_per_order']}` (min `p_adj = {g3c['weft_dev_min_p_adj']}`): `{g3c['sig_offsets_dev']}`.",
        f"- **Strictly held-out *B. subtilis* `VAL_DEV` $\\Delta R^2$:** joint = **`{g3c['heldout_val_bsub']['delta_r2_joint']}`** (pass cutoff `>= 0.03`), recentered = `{g3c['heldout_val_bsub']['delta_r2_recentered']}`, stage-2 residual = `{g3c['heldout_val_bsub']['delta_r2_stage2']}`.",
        f"- **Sensitivity (extended MFE + U-tract + 3-mer/dinuc + GC baseline, DEV OOF $R^2 = {g3c['sensitivity_extended_3mer_baseline']['oof_r2_ecoli_dev']}$):** `{g3c['sensitivity_extended_3mer_baseline']['n_sig_offsets_dev']}` sig offset(s) `{g3c['sensitivity_extended_3mer_baseline']['sig_offsets_dev']}` (min `p_adj = {g3c['sensitivity_extended_3mer_baseline']['min_p_adj']}`).",
        "",
        "### Top 10 Order-1 Positions on *E. coli* `DEV` MFE + U-Tract Residuals",
        "",
        "| Offset | f1 | r2_1 | p_emp | p_adj |",
        "|---:|---:|---:|---:|---:|",
    ]
    for r in g3c["top10_order1_dev"]:
        md.append(f"| {r['offset']} | {r.get('f1'):.4f} | {r.get('r2_1'):.5f} | {r.get('p_emp'):.5g} | {r.get('p_adj'):.5g} |")
    if g3c["sig_details"]:
        md += [
            "",
            "### Significant Offsets: Cross-Species Base Effects (*E. coli* `DEV` vs *B. subtilis* `VAL_DEV`)",
            "",
            "| Offset | p_adj (DEV) | E. coli effects (A / C / G / T) | B. subtilis effects (A / C / G / T) | Cross-species r |",
            "|---:|---:|---|---|---:|",
        ]
        for d in g3c["sig_details"]:
            ec_s = " / ".join(f"{d['ecoli_dev_base_effects'][b]:+.4f}" for b in BASES)
            bs_s = " / ".join(f"{d['bsub_val_base_effects'][b]:+.4f}" for b in BASES)
            md.append(f"| {d['offset']} | {d['p_adj']} | `{ec_s}` | `{bs_s}` | {d['cross_species_effect_r']} |")
    md.append("")
    (RESULTS_DIR / "cp1_gate3.md").write_text("\n".join(md), encoding="utf-8")


def main() -> None:
    t0 = time.monotonic()
    cp0 = json.loads((RESULTS_DIR / "cp0_splits_and_power.json").read_text(encoding="utf-8"))
    p2a = cp0["pillar2a"]
    if p2a["abort_triggered"]:
        raise RuntimeError("Pillar 2A was aborted at CP0.")
    if not cp0["pillar2b"]["abort_triggered"]:
        raise RuntimeError("Unexpected: Pillar 2B abort flag is False.")

    z_dev = np.load(CACHE_DIR / "cp0_rows_2a.npz")
    kept_dev = z_dev["kept"]
    ec_pos = z_dev["pos"][kept_dev]
    ec_strand = z_dev["strand"][kept_dev]
    ec_te = z_dev["y"][kept_dev]
    ec_wins = [str(w) for w in z_dev["win"][kept_dev]]
    ec_strata = z_dev["strata"][kept_dev]
    verify_manifest_match(SPLITS_DIR / "p2a_dev_manifest.tsv", ec_pos, ec_strand, is_bsub=False)

    z_val = np.load(CACHE_DIR / "cp0_rows_2a_val.npz")
    kept_val = z_val["kept"]
    bs_pos = z_val["pos"][kept_val]
    bs_strand = z_val["strand"][kept_val]
    bs_te = z_val["y"][kept_val]
    bs_wins = [str(w) for w in z_val["win"][kept_val]]
    verify_manifest_match(SPLITS_DIR / "p2a_val_dev_manifest.tsv", bs_pos, bs_strand, is_bsub=True)

    g3a = run_subgate_3a(ec_wins, ec_pos, z_dev["pos"], d_thin=int(p2a["d_thin_bp"]))
    g3c = run_subgate_3c(p2a["scan_tier"], ec_wins, ec_te, ec_strata, bs_wins, bs_te)

    gate3_pass = bool(g3a["passed"] and g3c["passed"])
    rep = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "weft_bin": str(WEFT_BIN),
        "subgate_3a": g3a,
        "subgate_3b": {"status": "ABORTED_AT_CP0", "reason": "ACF rule unsatisfied; thinned N_dev=201 < 500"},
        "subgate_3c": g3c,
        "gate3_verdict": "PASS" if gate3_pass else "KILL",
    }
    (RESULTS_DIR / "cp1_gate3.json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    write_markdown(rep)
    print(f"[CP1 Gate 3] Done in {rep['elapsed_sec']}s -> Verdict: {rep['gate3_verdict']} (3A={'PASS' if g3a['passed'] else 'FAIL'}, 3C={'PASS' if g3c['passed'] else 'FAIL'})")


if __name__ == "__main__":
    main()
