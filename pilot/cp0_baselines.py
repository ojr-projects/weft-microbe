#!/usr/bin/env python3
"""CP0 trivial-baseline verification (ROADMAP CP0 checklist item 6; AGENTS.md section 2.7(d)).

Written by the CP0 stand-in implementer. No WEFT discovery contrast is run here. Three baselines:

  1. 9-mer empirical-Bayes lookup (Arm 1B): fitted by pilot/cp0_splits_and_power.py on all unthinned
     k12 WGA A-sites; its out-of-strain R^2 is copied here from results/cp0_splits_and_power.json.
  2. One-line distinct-3-mer / dinucleotide + GC baseline (Gate 3A): ordinary least squares on
     [number of distinct 3-mers, 16 dinucleotide frequencies, GC fraction] predicting the group label,
     5-fold out-of-fold AUC. Verified for calibration on the Gate 3A split-random-intergenic null
     (5 RefSeq null genomes, intergenic L=40 windows, random within-stratum halves; 200 splits per
     genome): the rate of one-sided Mann-Whitney p <= 0.05 on out-of-fold scores should be ~0.05.
     Also reported on the synthetic planted-hairpin set (descriptive only).
  3. RNAfold MFE + U-tract baseline (Sub-gates 3B / 3C): features = ViennaRNA MFE of offsets [-35, 0],
     U count in [-8, 0], longest U run in [-12, +4], GC fraction. OLS, 5-fold out-of-fold R^2 on the
     thinned DEV rows only (Pillar 2A E. coli TE; Pillar 2B dTE_NusA), the out-of-fold residual SD, the
     residual-based MDE_80% (same formula as cp0_splits_and_power.py), and a circular-shift null of the
     out-of-fold R^2 (200 rotations of the outcome along the genome). VAL_DEV rows are not touched.

Writes results/cp0_baselines.json and results/cp0_baselines.md.
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import RNA
from scipy.stats import beta, binom, mannwhitneyu

from cp0_null_panel import NULL_GENOMES, _load, collect_anchored_windows
from cp0_splits_and_power import mde_pair

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
CACHE_DIR = REPO_ROOT / "data" / "cache"
N_SPLITS_3MER = 200
N_ROT = 200
K_FOLD = 5
_DINUC = [a + b for a in "ACGT" for b in "ACGT"]


def kfold_oof(x: np.ndarray, y: np.ndarray, rng: np.random.Generator, k: int = K_FOLD) -> np.ndarray:
    """Out-of-fold OLS predictions (with intercept)."""
    n = len(y)
    folds = rng.permutation(n) % k
    xd = np.column_stack([np.ones(n), x])
    pred = np.empty(n, dtype=np.float64)
    for f in range(k):
        te = folds == f
        beta_hat, *_ = np.linalg.lstsq(xd[~te], y[~te], rcond=None)
        pred[te] = xd[te] @ beta_hat
    return pred


def oof_r2(y: np.ndarray, pred: np.ndarray) -> float:
    return float(1.0 - np.sum((y - pred) ** 2) / np.sum((y - np.mean(y)) ** 2))


def feat_3mer_dinuc_gc(seqs: list[str]) -> np.ndarray:
    rows = []
    for s in seqs:
        n3 = len({s[i : i + 3] for i in range(len(s) - 2)})
        dn = np.array([sum(1 for i in range(len(s) - 1) if s[i : i + 2] == d) for d in _DINUC], dtype=np.float64) / (len(s) - 1)
        gc = (s.count("G") + s.count("C")) / len(s)
        rows.append(np.concatenate([[n3], dn, [gc]]))
    return np.array(rows)


def longest_run(s: str, ch: str) -> int:
    best = cur = 0
    for c in s:
        cur = cur + 1 if c == ch else 0
        best = max(best, cur)
    return best


def feat_mfe_utract(wins: np.ndarray) -> np.ndarray:
    """Window offsets [-35, +4] -> index 0..39; offset o at index o + 35."""
    rows = []
    for w in wins:
        r = str(w).replace("T", "U")
        _, mfe = RNA.fold(r[0:36])  # offsets -35..0
        u_tract = r[27:36].count("U")  # offsets -8..0
        u_run = longest_run(r[23:40], "U")  # offsets -12..+4
        gc = (r.count("G") + r.count("C")) / len(r)
        rows.append([mfe, u_tract, u_run, gc])
    return np.array(rows, dtype=np.float64)


def baseline_3mer() -> dict[str, Any]:
    out: dict[str, Any] = {"per_genome": {}}
    all_p: list[float] = []
    for sp_idx, (label, fname, chrom, is_lin, is_bsub) in enumerate(NULL_GENOMES):
        rep, _ = _load(fname, chrom, is_lin)
        _, sq, stt = collect_anchored_windows(rep, 40, is_bsub=is_bsub, anchor_base=None, d_thin=80, intergenic_only=True)
        n = min(2000, len(sq))
        st6 = stt % 6
        x_all = feat_3mer_dinuc_gc(sq)  # features once per window; each split indexes rows
        ps, aucs = [], []
        for r in range(N_SPLITS_3MER):
            rng = np.random.default_rng([20261202, 31, sp_idx, r])
            pick = rng.choice(len(sq), size=n, replace=False)
            st_sub = st6[pick]
            fg = np.zeros(n, dtype=bool)
            for s in np.unique(st_sub):
                loc = np.flatnonzero(st_sub == s)
                if len(loc) >= 2:
                    fg[rng.choice(loc, size=len(loc) // 2, replace=False)] = True
            x = x_all[pick]
            pred = kfold_oof(x, fg.astype(np.float64), rng)
            u = mannwhitneyu(pred[fg], pred[~fg], alternative="greater")
            aucs.append(float(u.statistic) / (fg.sum() * (~fg).sum()))
            ps.append(float(u.pvalue))
        all_p += ps
        out["per_genome"][label] = {
            "n_windows": n,
            "n_splits": N_SPLITS_3MER,
            "mean_auc": round(float(np.mean(aucs)), 4),
            "rate_p_le_005": round(float(np.mean(np.array(ps) <= 0.05)), 4),
        }
    k = int(np.sum(np.array(all_p) <= 0.05))
    out["pooled_rate_p_le_005"] = round(k / len(all_p), 4)
    out["pooled_n"] = len(all_p)
    out["pooled_ci95"] = [round(float(beta.ppf(0.025, k, len(all_p) - k + 1)), 4), round(float(beta.ppf(0.975, k + 1, len(all_p) - k)), 4)]
    out["pooled_p_binom_gt_005"] = float(binom.sf(k - 1, len(all_p), 0.05))
    return out


def baseline_3mer_on_synthetic_hairpins() -> dict[str, Any]:
    """Descriptive: does composition alone separate Neon's planted-hairpin windows from unplanted ones?"""
    rep, _ = _load("Escherichia_coli_K12_MG1655", "NC_000913.3", False)
    _, seqs40, _ = collect_anchored_windows(rep, 40, is_bsub=False, anchor_base=None, d_thin=80)
    rng = np.random.default_rng([20261202, 9, 4])  # same construction as cp0_null_panel.py part oracles
    pick_g = rng.choice(len(seqs40), size=600, replace=False)
    fg_raw = [list(seqs40[i]) for i in pick_g[:300]]
    bg_raw = [seqs40[i] for i in pick_g[300:]]
    stem_pairs = [("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")]
    stem_probs = [0.15, 0.15, 0.22, 0.22, 0.13, 0.13]
    fg_sense = []
    for chars in fg_raw:
        left = int(rng.integers(5, 11))
        loop = int(rng.integers(4, 7))
        right = left + 7 + loop + 7 - 1
        pair_idx = rng.choice(len(stem_pairs), size=7, p=stem_probs)
        for k in range(7):
            a_b, b_b = stem_pairs[int(pair_idx[k])]
            chars[left + k] = a_b
            chars[right - k] = b_b
        fg_sense.append("".join(chars))
    y = np.array([1.0] * 300 + [0.0] * 300)
    x = feat_3mer_dinuc_gc(fg_sense + bg_raw)
    pred = kfold_oof(x, y, np.random.default_rng([20261202, 32]))
    u = mannwhitneyu(pred[y == 1], pred[y == 0], alternative="greater")
    return {"auc": round(float(u.statistic) / 90000.0, 4), "p_mannwhitney": float(u.pvalue)}


def baseline_mfe(cache: str, label: str, n_tests_o1: int, n_tests_o2: int) -> dict[str, Any]:
    z = np.load(CACHE_DIR / cache)
    kept = np.sort(z["kept"])
    pos = z["pos"][kept]
    order = np.argsort(pos, kind="mergesort")
    y = z["y"][kept][order]
    wins = z["win"][kept][order]
    x = feat_mfe_utract(wins)
    rng = np.random.default_rng([20261202, 41, len(label)])
    pred = kfold_oof(x, y, rng)
    r2 = oof_r2(y, pred)
    resid = y - pred
    sd_res = float(np.std(resid, ddof=1))
    xd = np.column_stack([np.ones(len(y)), x])
    coef, *_ = np.linalg.lstsq(xd, y, rcond=None)
    m = len(y)
    r2_null = []
    for r in range(N_ROT):
        rr = np.random.default_rng([20261202, 42, len(label), r])
        y_rot = np.roll(y, int(rr.integers(m // 10, m - m // 10)))
        r2_null.append(oof_r2(y_rot, kfold_oof(x, y_rot, rr)))
    r2_null_arr = np.array(r2_null)
    return {
        "rows": label,
        "n_dev_thinned": int(m),
        "features": ["mfe_kcal_-35..0", "u_count_-8..0", "longest_u_run_-12..+4", "gc_fraction"],
        "full_fit_coef": {k: round(float(v), 5) for k, v in zip(["intercept", "mfe", "u_count", "u_run", "gc"], coef)},
        "oof_r2": round(r2, 4),
        "rotation_null_oof_r2_mean": round(float(np.mean(r2_null_arr)), 4),
        "rotation_null_oof_r2_q95": round(float(np.quantile(r2_null_arr, 0.95)), 4),
        "rotation_null_p": round(float((1 + np.sum(r2_null_arr >= r2)) / (N_ROT + 1)), 4),
        "sd_outcome": round(float(np.std(y, ddof=1)), 4),
        "sd_oof_residual": round(sd_res, 4),
        "residual_mde": mde_pair(m, sd_res, n_tests_o1, n_tests_o2),
    }


def main() -> None:
    t0 = time.monotonic()
    splits = json.loads((RESULTS_DIR / "cp0_splits_and_power.json").read_text(encoding="utf-8"))
    p1b = splits["pillar1"]["arm_1b_audit_caller_WGA"]
    rep: dict[str, Any] = {
        "ninemer_eb_lookup": {
            "source": "results/cp0_splits_and_power.json -> pillar1.arm_1b_audit_caller_WGA",
            "k12_fit_unthinned_n": p1b["k12_fit_unthinned_n"],
            "k12_occupied_9mers": p1b["k12_occupied_9mers"],
            "out_of_strain_r2_Psph_WGA_DEV": p1b["baseline_9mer_r2_Psph_DEV"],
            "out_of_strain_r2_DC3000_WGA_VAL_DEV": p1b["baseline_9mer_r2_DC3000_VAL"],
        },
    }
    print("[CP0 baselines] 3-mer/dinucleotide + GC on Gate 3A split-random-intergenic null...", flush=True)
    rep["trimer_dinuc_gc_null"] = baseline_3mer()
    rep["trimer_dinuc_gc_synthetic_hairpins"] = baseline_3mer_on_synthetic_hairpins()
    print("[CP0 baselines] RNAfold MFE + U-tract on DEV rows...", flush=True)
    rep["mfe_utract_2A_Ecoli_TE_DEV"] = baseline_mfe("cp0_rows_2a.npz", "Pillar 2A E. coli Rend-seq TE (DEV, thinned)", 40, 780)
    rep["mfe_utract_2B_Bsub_dTE_NusA_DEV"] = baseline_mfe("cp0_rows_2b.npz", "Pillar 2B B. subtilis dTE_NusA (DEV, thinned)", 31, 465)
    rep["viennarna_version"] = RNA.__version__
    rep["generated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rep["elapsed_sec"] = round(time.monotonic() - t0, 1)
    (RESULTS_DIR / "cp0_baselines.json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")

    t3 = rep["trimer_dinuc_gc_null"]
    md = [
        "# CP0 Trivial-Baseline Verification",
        "",
        f"- **Written by:** `pilot/cp0_baselines.py` | generated `{rep['generated_utc']}` | wall `{rep['elapsed_sec']}s` | ViennaRNA `{rep['viennarna_version']}`",
        "- No WEFT discovery contrast is run. Pillar 2 baselines use thinned `DEV` rows only.",
        "",
        "## 1. 9-mer empirical-Bayes lookup (Arm 1B)",
        "",
        f"Fitted on `{rep['ninemer_eb_lookup']['k12_fit_unthinned_n']}` unthinned `k12` WGA A-sites (`{rep['ninemer_eb_lookup']['k12_occupied_9mers']}/65536` cells). Out-of-strain R² on `Psph` WGA (`DEV`) = `{rep['ninemer_eb_lookup']['out_of_strain_r2_Psph_WGA_DEV']}`; on `DC3000` WGA (`VAL_DEV`) = `{rep['ninemer_eb_lookup']['out_of_strain_r2_DC3000_WGA_VAL_DEV']}` (copied from `results/cp0_splits_and_power.json`).",
        "",
        "## 2. One-line distinct-3-mer / dinucleotide + GC baseline (Gate 3A)",
        "",
        f"Calibration on the split-random-intergenic null ({N_SPLITS_3MER} splits per genome, 5-fold out-of-fold OLS scores, one-sided Mann-Whitney): pooled rate of `p <= 0.05` = **`{t3['pooled_rate_p_le_005']}`** (95% CP `{t3['pooled_ci95']}`, one-sided binomial p vs 0.05 = `{t3['pooled_p_binom_gt_005']:.3g}`) over `{t3['pooled_n']}` splits. Splits within a genome reuse overlapping window pools, so they are not independent replicates.",
        "",
        "| Genome | windows | mean AUC | rate p <= 0.05 |",
        "|---|---:|---:|---:|",
    ]
    for g, v in t3["per_genome"].items():
        md.append(f"| `{g}` | {v['n_windows']} | {v['mean_auc']} | {v['rate_p_le_005']} |")
    sh = rep["trimer_dinuc_gc_synthetic_hairpins"]
    md += ["", f"On the synthetic planted-hairpin set from the null panel (descriptive): AUC `{sh['auc']}`, p `{sh['p_mannwhitney']:.3g}`.", "", "## 3. RNAfold MFE + U-tract baseline (Sub-gates 3B / 3C)", "", "| Rows | N | out-of-fold R² | rotation-null R² mean / q95 | rotation p | SD outcome | SD residual | residual `MDE_80%` o1 / o2 | coef MFE |", "|---|---:|---:|---|---:|---:|---:|---|---:|"]
    for k in ("mfe_utract_2A_Ecoli_TE_DEV", "mfe_utract_2B_Bsub_dTE_NusA_DEV"):
        b = rep[k]
        md.append(f"| {b['rows']} | {b['n_dev_thinned']} | {b['oof_r2']} | {b['rotation_null_oof_r2_mean']} / {b['rotation_null_oof_r2_q95']} | {b['rotation_null_p']} | {b['sd_outcome']} | {b['sd_oof_residual']} | {b['residual_mde']['mde_80_order1']} / {b['residual_mde']['mde_80_order2']} | {b['full_fit_coef']['mfe']} |")
    md += ["", "Pillar 2B is already dropped at `CP0` by its pre-registered abort rule (see `results/cp0_splits_and_power.md`); its row is reported for completeness only."]
    (RESULTS_DIR / "cp0_baselines.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[CP0 baselines] done in {rep['elapsed_sec']}s")


if __name__ == "__main__":
    main()
