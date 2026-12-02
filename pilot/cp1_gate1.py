#!/usr/bin/env python3
"""CP1 Gate 1: Bacterial 6mA Flanking Modulation (Arm 1A) & audit-caller Pivot (Arm 1B).

Enforces Pass 2 audit steers:
  - Steer 16: Uses k12 9-mer empirical-Bayes baseline fitted on NC_000913.2 (re-run CP0 cache
    verified against SHA256-locked splits/p1_{dev,val_dev}_manifest.tsv).
  - Steer 17: Reads scan_tier from results/cp0_splits_and_power.json and enforces max_order in code:
      Arm 1A ('order1_and_1df_only') -> max_order = 1
      Arm 1B ('order1_order2_order3(min_exp=5)') -> pre-named max_order = 2 (fast, calibrated)
  - Steer 18: Divides FWER 0.05 by number of orders scanned (alpha=0.05 for Arm 1A;
    alpha=0.025 per order for Arm 1B) AND runs a 50-replicate within-stratum label-shuffled null
    at full deployment N (54,392) and max_order=2 for Arm 1B.
  - Vault guard: VAULT_FINAL strains (BC, kp) are never touched.

Writes:
  - results/cp1_gate1.json
  - results/cp1_gate1.md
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
from scipy.stats import beta as beta_dist, pearsonr

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
CACHE_DIR = DATA_DIR / "cache"
SPLITS_DIR = REPO_ROOT / "splits"
RESULTS_DIR = REPO_ROOT / "results"
WEFT_BIN = Path(os.environ.get("WEFT_BIN", str(DATA_DIR / "weft_target/release/weft")))

BASES = ("A", "C", "G", "T")
BASE_TO_IDX = {b: i for i, b in enumerate(BASES)}
ARM1A_SPACER_OFFSETS = {3, 4, 5, 6, 7, 8}
ARM1A_LOCKED_OFFSETS = (-1, 1, 2, 9, 10, 11)  # invariant bases of C[A]GCNNNNNNCTC (0 dropped by --drop-center)
ARM1B_MATCHED_OFFSETS = (-4, -3, -2, -1, 1, 2, 3, 4)


def enforce_scan_tier(tier: str, requested_order: int) -> int:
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


def verify_p1_manifest(manifest_path: Path, arm_tag: str, pos: np.ndarray, strand: np.ndarray) -> None:
    lines = [ln for ln in manifest_path.read_text(encoding="utf-8").splitlines()[1:] if ln.startswith(arm_tag + "\t")]
    m_pos = np.array([int(ln.split("\t")[2]) for ln in lines], dtype=np.int64)
    m_str = np.array([ln.split("\t")[3] for ln in lines])
    if len(m_pos) != len(pos) or not np.array_equal(m_pos, pos) or not np.array_equal(m_str, strand):
        raise AssertionError(f"Manifest mismatch for {arm_tag} in {manifest_path.name}: {len(m_pos)} vs {len(pos)}")


def parse_tsv(path: Path, int_cols: set[str]) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) <= 1:
        return []
    hdr = lines[0].split("\t")
    rows: list[dict[str, Any]] = []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        parts = ln.split("\t")
        row: dict[str, Any] = {}
        for k, v in zip(hdr, parts):
            if k in int_cols:
                row[k] = int(v)
            elif k == "int_resid_16":
                row[k] = [float(x) for x in v.split(",")]
            else:
                try:
                    row[k] = float(v)
                except ValueError:
                    row[k] = v
        rows.append(row)
    return rows


def run_weft_continuous(
    wins: list[str] | np.ndarray,
    y: np.ndarray,
    strata: np.ndarray,
    max_order: int,
    n_perm: int,
    seed: int,
    drop_center: bool = True,
    exclude_offsets: tuple[int, ...] = (),
    matched_offsets: tuple[int, ...] = (),
    threads: int = 10,
) -> dict[str, Any]:
    if not WEFT_BIN.exists():
        raise FileNotFoundError(f"Frozen WEFT binary not found at {WEFT_BIN}")
    with tempfile.TemporaryDirectory(prefix="cp1_g1_") as td:
        tdp = Path(td)
        in_tsv = tdp / "in.tsv"
        out_pref = tdp / "out"
        with in_tsv.open("wt", encoding="utf-8") as fh:
            for w, yv, st in zip(wins, y, strata):
                fh.write(f"{w}\t{float(yv):.8f}\t{int(st)}\n")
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
            "--quiet",
        ]
        if drop_center:
            cmd.append("--drop-center")
        if exclude_offsets:
            cmd += ["--exclude-offsets", ",".join(str(o) for o in exclude_offsets)]
        if matched_offsets:
            cmd += ["--matched-offsets", ",".join(str(o) for o in matched_offsets)]
        t0 = time.monotonic()
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        elapsed = round(time.monotonic() - t0, 2)
        summary = json.loads((tdp / "out.summary.json").read_text(encoding="utf-8"))
        o1 = parse_tsv(tdp / "out.order1.tsv", {"pos_idx", "offset", "excluded"})
        o2 = parse_tsv(tdp / "out.order2.tsv", {"i", "j", "off1", "off2", "df_int", "excluded"}) if max_order >= 2 else []
        return {"elapsed_sec": elapsed, "summary": summary, "order1": o1, "order2": o2}


def within_stratum_centered(y: np.ndarray, strata: np.ndarray) -> np.ndarray:
    yc = y.astype(np.float64).copy()
    for s in np.unique(strata):
        m = strata == s
        yc[m] -= np.mean(yc[m])
    return yc


def base_effect_vector(wins: np.ndarray, y: np.ndarray, strata: np.ndarray, offset: int, center_idx: int) -> np.ndarray:
    """Within-stratum centered 4-base effect vector [A, C, G, T], zero-mean across present bases."""
    yc = within_stratum_centered(y, strata)
    idx = center_idx + offset
    chars = np.array([str(w)[idx] for w in wins])
    vec = np.zeros(4, dtype=np.float64)
    present = np.zeros(4, dtype=bool)
    for bi, b in enumerate(BASES):
        m = chars == b
        if np.any(m):
            vec[bi] = float(np.mean(yc[m]))
            present[bi] = True
    if np.any(present):
        vec[present] -= np.mean(vec[present])
    return vec


def run_arm_1a(cp0_p1a: dict[str, Any]) -> dict[str, Any]:
    if cp0_p1a["abort_triggered"]:
        raise RuntimeError("Arm 1A aborted at CP0.")
    max_order = enforce_scan_tier(cp0_p1a["scan_tier"], requested_order=1)
    alpha = 0.05 / max_order

    z = np.load(CACHE_DIR / "cp0_rows_1a.npz")
    kept = z["kept"]
    pos = z["pos"][kept]
    strand = z["strand"][kept]
    verify_p1_manifest(SPLITS_DIR / "p1_dev_manifest.tsv", "1A_Psph_hsdMSR", pos, strand)

    wins = z["win"][kept]
    strata = z["strata"][kept]
    y_diff = z["y"][kept]
    y_ko = z["y_ko"][kept]
    smrt = z["smrt"][kept]

    # Verify locked motif positions really are invariant
    assert all(str(w)[20] == "A" for w in wins), "Arm 1A center base must be A"
    assert not np.any(np.isnan(smrt)), "Unexpected NaN in PacBio SMRT IPDRatio"
    ko_ok = ~np.isnan(y_ko)

    print(f"[CP1 1A] Running weft continuous (--max-order {max_order}, 5000 perms) on Psph N={len(wins)} (Dorado y_diff, KO, PacBio SMRT)...", flush=True)
    res_diff = run_weft_continuous(wins, y_diff, strata, max_order, n_perm=5000, seed=271828, drop_center=True, exclude_offsets=ARM1A_LOCKED_OFFSETS)
    res_ko = run_weft_continuous(wins[ko_ok], y_ko[ko_ok], strata[ko_ok], max_order, n_perm=5000, seed=271829, drop_center=True, exclude_offsets=ARM1A_LOCKED_OFFSETS)
    res_smrt = run_weft_continuous(wins, smrt, strata, max_order, n_perm=5000, seed=271830, drop_center=True, exclude_offsets=ARM1A_LOCKED_OFFSETS)
    res_log_smrt = run_weft_continuous(wins, np.log2(np.maximum(smrt, 1e-6)), strata, max_order, n_perm=5000, seed=271831, drop_center=True, exclude_offsets=ARM1A_LOCKED_OFFSETS)

    diff_map = {int(r["offset"]): r for r in res_diff["order1"] if int(r["excluded"]) == 0}
    ko_map = {int(r["offset"]): r for r in res_ko["order1"] if int(r["excluded"]) == 0}
    smrt_map = {int(r["offset"]): r for r in res_smrt["order1"] if int(r["excluded"]) == 0}
    log_smrt_map = {int(r["offset"]): r for r in res_log_smrt["order1"] if int(r["excluded"]) == 0}

    sorted_diff = sorted(diff_map.values(), key=lambda r: (r["p_adj"], r["p_emp"], -r["f1"]))
    sig_diff = [r for r in sorted_diff if float(r["p_adj"]) <= alpha]

    per_offset_details: list[dict[str, Any]] = []
    qualifying_offsets: list[int] = []
    pooled_diff_vecs: list[np.ndarray] = []
    pooled_smrt_vecs: list[np.ndarray] = []
    pooled_log_smrt_vecs: list[np.ndarray] = []

    for r in sig_diff:
        off = int(r["offset"])
        v_diff = base_effect_vector(wins, y_diff, strata, off, center_idx=20)
        v_ko = base_effect_vector(wins[ko_ok], y_ko[ko_ok], strata[ko_ok], off, center_idx=20)
        v_smrt = base_effect_vector(wins, smrt, strata, off, center_idx=20)
        v_lsmrt = base_effect_vector(wins, np.log2(np.maximum(smrt, 1e-6)), strata, off, center_idx=20)
        pooled_diff_vecs.append(v_diff)
        pooled_smrt_vecs.append(v_smrt)
        pooled_log_smrt_vecs.append(v_lsmrt)

        r_smrt = float(pearsonr(v_diff, v_smrt)[0]) if (np.std(v_diff) > 0 and np.std(v_smrt) > 0) else 0.0
        r_lsmrt = float(pearsonr(v_diff, v_lsmrt)[0]) if (np.std(v_diff) > 0 and np.std(v_lsmrt) > 0) else 0.0
        norm_diff = float(np.linalg.norm(v_diff))
        norm_ko = float(np.linalg.norm(v_ko))
        atten = 1.0 - (norm_ko / max(norm_diff, 1e-12))

        rk = ko_map[off]
        rs = smrt_map[off]
        rls = log_smrt_map[off]

        smrt_ok = bool(float(rs["p_emp"]) <= 0.01 and r_smrt > 0.5)
        ko_pass = bool(atten > 0.80 or float(rk["p_adj"]) > 0.05)
        qualifies = bool(smrt_ok and ko_pass)
        if qualifies:
            qualifying_offsets.append(off)

        per_offset_details.append({
            "offset": off,
            "region": "internal_N6_spacer" if off in ARM1A_SPACER_OFFSETS else "outer_flank",
            "dorado_f1": round(float(r["f1"]), 4),
            "dorado_r2": round(float(r["r2_1"]), 5),
            "dorado_p_emp": float(r["p_emp"]),
            "dorado_p_adj": float(r["p_adj"]),
            "dorado_effects": {b: round(float(v), 5) for b, v in zip(BASES, v_diff)},
            "smrt_f1": round(float(rs["f1"]), 4),
            "smrt_p_emp": float(rs["p_emp"]),
            "smrt_p_adj": float(rs["p_adj"]),
            "smrt_effects": {b: round(float(v), 4) for b, v in zip(BASES, v_smrt)},
            "cross_platform_r_smrt": round(r_smrt, 4),
            "log2_smrt_p_emp": float(rls["p_emp"]),
            "cross_platform_r_log2_smrt": round(r_lsmrt, 4),
            "ko_f1": round(float(rk["f1"]), 4),
            "ko_p_emp": float(rk["p_emp"]),
            "ko_p_adj": float(rk["p_adj"]),
            "ko_attenuation_l2": round(atten, 4),
            "smrt_clause_pass": smrt_ok,
            "ko_clause_pass": ko_pass,
            "qualifies": qualifies,
        })

    pooled_r_smrt = (
        round(float(pearsonr(np.concatenate(pooled_diff_vecs), np.concatenate(pooled_smrt_vecs))[0]), 4)
        if pooled_diff_vecs
        else None
    )
    pooled_r_log_smrt = (
        round(float(pearsonr(np.concatenate(pooled_diff_vecs), np.concatenate(pooled_log_smrt_vecs))[0]), 4)
        if pooled_diff_vecs
        else None
    )
    # Also compute global cross-platform correlation across all 34 variable positions (34*4 = 136 effects)
    all_v_diff = np.concatenate([base_effect_vector(wins, y_diff, strata, o, 20) for o in sorted(diff_map.keys())])
    all_v_smrt = np.concatenate([base_effect_vector(wins, smrt, strata, o, 20) for o in sorted(diff_map.keys())])
    global_34pos_r = round(float(pearsonr(all_v_diff, all_v_smrt)[0]), 4)

    passed = len(qualifying_offsets) >= 3
    return {
        "scan_tier_enforced": cp0_p1a["scan_tier"],
        "max_order_enforced": max_order,
        "alpha_per_order": alpha,
        "n_dev": int(len(wins)),
        "n_ko": int(np.sum(ko_ok)),
        "n_variable_offsets": len(diff_map),
        "n_sig_dorado_ydiff": len(sig_diff),
        "n_sig_ko": sum(1 for r in ko_map.values() if float(r["p_adj"]) <= alpha),
        "n_sig_smrt": sum(1 for r in smrt_map.values() if float(r["p_adj"]) <= alpha),
        "n_sig_log2_smrt": sum(1 for r in log_smrt_map.values() if float(r["p_adj"]) <= alpha),
        "n_qualifying_offsets": len(qualifying_offsets),
        "qualifying_offsets": qualifying_offsets,
        "qualifying_outer_flank_offsets": [o for o in qualifying_offsets if o not in ARM1A_SPACER_OFFSETS],
        "qualifying_spacer_offsets": [o for o in qualifying_offsets if o in ARM1A_SPACER_OFFSETS],
        "pooled_sig_cross_platform_r_smrt": pooled_r_smrt,
        "pooled_sig_cross_platform_r_log2_smrt": pooled_r_log_smrt,
        "global_34pos_cross_platform_r_smrt": global_34pos_r,
        "sig_details": per_offset_details,
        "top10_dorado_ydiff": [
            {
                "offset": int(r["offset"]),
                "region": "internal_N6_spacer" if int(r["offset"]) in ARM1A_SPACER_OFFSETS else "outer_flank",
                "f1": round(float(r["f1"]), 4),
                "r2_1": round(float(r["r2_1"]), 5),
                "p_emp": float(r["p_emp"]),
                "p_adj": float(r["p_adj"]),
                "smrt_p_emp": float(smrt_map[int(r["offset"])]["p_emp"]),
                "smrt_p_adj": float(smrt_map[int(r["offset"])]["p_adj"]),
                "ko_p_adj": float(ko_map[int(r["offset"])]["p_adj"]),
            }
            for r in sorted_diff[:10]
        ],
        "top10_smrt": [
            {
                "offset": int(r["offset"]),
                "region": "internal_N6_spacer" if int(r["offset"]) in ARM1A_SPACER_OFFSETS else "outer_flank",
                "f1": round(float(r["f1"]), 4),
                "p_emp": float(r["p_emp"]),
                "p_adj": float(r["p_adj"]),
            }
            for r in sorted(smrt_map.values(), key=lambda x: (x["p_adj"], x["p_emp"], -x["f1"]))[:10]
        ],
        "passed": passed,
    }


def build_arm1b_design(wins: np.ndarray, sig_o1: list[int], sig_o2: list[tuple[int, int]]) -> np.ndarray:
    """Build deterministic design matrix for discovered Arm 1B terms (center index = 15, L = 31).

    For each offset in sig_o1 or any outer leg of sig_o2: 3 one-hot columns (A, C, G; T ref).
    For each pair (o1, o2) in sig_o2: 9 interaction columns (3 x 3 product).
    """
    n = len(wins)
    raw = np.frombuffer("".join(str(w) for w in wins).encode("ascii"), dtype=np.uint8).reshape(n, 31)
    lut = np.full(256, 3, dtype=np.int8)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3
    codes = lut[raw]  # (n, 31) in {0,1,2,3}

    # Include main effects for all sig_o1 offsets plus any outer leg of sig_o2
    main_offs = sorted(set(sig_o1) | {o for pair in sig_o2 for o in pair if o not in ARM1B_MATCHED_OFFSETS})
    cols: list[np.ndarray] = [np.ones((n, 1), dtype=np.float64)]
    oh_cache: dict[int, np.ndarray] = {}

    def get_oh3(off: int) -> np.ndarray:
        if off not in oh_cache:
            c = codes[:, 15 + off]
            m = np.column_stack([(c == 0).astype(np.float64), (c == 1).astype(np.float64), (c == 2).astype(np.float64)])
            oh_cache[off] = m
        return oh_cache[off]

    for off in main_offs:
        cols.append(get_oh3(off))
    for o1, o2 in sig_o2:
        m1 = get_oh3(o1)
        m2 = get_oh3(o2)
        inter = (m1[:, :, None] * m2[:, None, :]).reshape(n, 9)
        cols.append(inter)
    return np.hstack(cols)


def r2_score(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    ss_res = float(np.sum((y_true - y_pred) ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    return float(1.0 - ss_res / max(ss_tot, 1e-12))


def run_arm_1b_shuffled_null(
    wins: np.ndarray,
    y_resid: np.ndarray,
    strata: np.ndarray,
    max_order: int,
    alpha_per_order: float,
    n_reps: int = 50,
) -> dict[str, Any]:
    """Steer 18 required deployment-N label-shuffled null for Arm 1B at N=54,392 and max_order=2."""
    print(f"[CP1 1B Null] Running {n_reps}-rep within-stratum shuffled null at deployment N={len(wins)}, max_order={max_order}...", flush=True)
    t0 = time.monotonic()
    uniq_s = np.unique(strata)
    stratum_indices = [np.flatnonzero(strata == s) for s in uniq_s]

    hits_o1 = 0
    hits_o2 = 0
    hits_any = 0
    hits_o1_05 = 0
    hits_o2_05 = 0
    hits_any_05 = 0

    for rep in range(n_reps):
        rng = np.random.default_rng([20261202, 1818, rep])
        y_shuf = y_resid.copy()
        for idx in stratum_indices:
            y_shuf[idx] = rng.permutation(y_shuf[idx])
        res = run_weft_continuous(
            wins,
            y_shuf,
            strata,
            max_order=max_order,
            n_perm=500,
            seed=700000 + rep,
            drop_center=True,
            matched_offsets=ARM1B_MATCHED_OFFSETS,
            threads=10,
        )
        o1_p = [float(r["p_adj"]) for r in res["order1"] if int(r["excluded"]) == 0]
        o2_p = [float(r["p_adj"]) for r in res["order2"] if int(r["excluded"]) == 0]
        h1 = any(p <= alpha_per_order for p in o1_p)
        h2 = any(p <= alpha_per_order for p in o2_p)
        hits_o1 += int(h1)
        hits_o2 += int(h2)
        hits_any += int(h1 or h2)
        h1_05 = any(p <= 0.05 for p in o1_p)
        h2_05 = any(p <= 0.05 for p in o2_p)
        hits_o1_05 += int(h1_05)
        hits_o2_05 += int(h2_05)
        hits_any_05 += int(h1_05 or h2_05)

    def _ci(k: int, n: int) -> list[float]:
        lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
        hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
        return [round(lo, 4), round(hi, 4)]

    return {
        "n_rows": int(len(wins)),
        "max_order": max_order,
        "n_reps": n_reps,
        "n_perm_per_rep": 500,
        "alpha_per_order": alpha_per_order,
        "elapsed_sec": round(time.monotonic() - t0, 1),
        "at_bonferroni_alpha": {
            "o1_rate": round(hits_o1 / n_reps, 4),
            "o1_ci95": _ci(hits_o1, n_reps),
            "o2_rate": round(hits_o2 / n_reps, 4),
            "o2_ci95": _ci(hits_o2, n_reps),
            "union_rate": round(hits_any / n_reps, 4),
            "union_ci95": _ci(hits_any, n_reps),
        },
        "at_nominal_005": {
            "o1_rate": round(hits_o1_05 / n_reps, 4),
            "o2_rate": round(hits_o2_05 / n_reps, 4),
            "union_rate": round(hits_any_05 / n_reps, 4),
        },
    }


def run_arm_1b(cp0_p1b: dict[str, Any], max_order_req: int = 2, null_reps: int = 50) -> dict[str, Any]:
    if cp0_p1b["abort_triggered"]:
        raise RuntimeError("Arm 1B aborted at CP0.")
    max_order = enforce_scan_tier(cp0_p1b["scan_tier"], requested_order=max_order_req)
    alpha_per_order = 0.05 / max_order  # 0.025 for max_order=2 (Steer 18)

    z_dev = np.load(CACHE_DIR / "cp0_rows_1b.npz")
    k_dev = z_dev["kept"]
    pos_dev = z_dev["pos"][k_dev]
    verify_p1_manifest(SPLITS_DIR / "p1_dev_manifest.tsv", "1B_Psph_WGA_A", pos_dev, np.full(len(pos_dev), "+"))
    wins_dev = z_dev["win"][k_dev]
    y_res_dev = z_dev["y"][k_dev]
    y_raw_dev = z_dev["y_raw"][k_dev]
    yhat9_dev = z_dev["yhat_9mer"][k_dev]
    strata_dev = z_dev["strata"][k_dev]

    z_val = np.load(CACHE_DIR / "cp0_rows_1b_val.npz")
    k_val = z_val["kept"]
    pos_val = z_val["pos"][k_val]
    verify_p1_manifest(SPLITS_DIR / "p1_val_dev_manifest.tsv", "1B_DC3000_WGA_A", pos_val, np.full(len(pos_val), "+"))
    wins_val = z_val["win"][k_val]
    y_res_val = z_val["y"][k_val]
    y_raw_val = z_val["y_raw"][k_val]
    yhat9_val = z_val["yhat_9mer"][k_val]
    strata_val = z_val["strata"][k_val]

    print(f"[CP1 1B] Running weft continuous (--max-order {max_order}, 2000 perms) on Psph DEV (N={len(wins_dev)}) and DC3000 VAL_DEV (N={len(wins_val)})...", flush=True)
    res_dev = run_weft_continuous(
        wins_dev, y_res_dev, strata_dev, max_order=max_order, n_perm=2000, seed=271828,
        drop_center=True, matched_offsets=ARM1B_MATCHED_OFFSETS,
    )
    res_val = run_weft_continuous(
        wins_val, y_res_val, strata_val, max_order=max_order, n_perm=2000, seed=271829,
        drop_center=True, matched_offsets=ARM1B_MATCHED_OFFSETS,
    )

    o1_dev = [r for r in res_dev["order1"] if int(r["excluded"]) == 0]
    o2_dev = [r for r in res_dev["order2"] if int(r["excluded"]) == 0]
    o1_val_map = {int(r["offset"]): r for r in res_val["order1"] if int(r["excluded"]) == 0}
    o2_val_map = {(int(r["off1"]), int(r["off2"])): r for r in res_val["order2"] if int(r["excluded"]) == 0}

    sig_o1_dev = sorted([r for r in o1_dev if float(r["p_adj"]) <= alpha_per_order], key=lambda r: (r["p_adj"], r["p_emp"], -r["f1"]))
    sig_o2_dev = sorted([r for r in o2_dev if float(r["p_adj"]) <= alpha_per_order], key=lambda r: (r["p_adj"], r["p_emp"], -r["f2"]))

    # Check same-sign replication on DC3000 VAL_DEV
    sig_o1_details = []
    n_o1_rep = 0
    for r in sig_o1_dev:
        off = int(r["offset"])
        v_d = base_effect_vector(wins_dev, y_res_dev, strata_dev, off, center_idx=15)
        v_v = base_effect_vector(wins_val, y_res_val, strata_val, off, center_idx=15)
        corr = float(pearsonr(v_d, v_v)[0]) if (np.std(v_d) > 0 and np.std(v_v) > 0) else 0.0
        rv = o1_val_map[off]
        same_sign = bool(corr > 0.5 and float(rv["p_emp"]) <= 0.05)
        n_o1_rep += int(same_sign)
        sig_o1_details.append({
            "offset": off,
            "dev_f1": round(float(r["f1"]), 3),
            "dev_r2": round(float(r["r2_1"]), 6),
            "dev_p_adj": float(r["p_adj"]),
            "val_f1": round(float(rv["f1"]), 3),
            "val_p_emp": float(rv["p_emp"]),
            "val_p_adj": float(rv["p_adj"]),
            "dev_val_effect_r": round(corr, 4),
            "replicates_same_sign": same_sign,
        })

    sig_o2_details = []
    n_o2_rep = 0
    for r in sig_o2_dev:
        pair = (int(r["off1"]), int(r["off2"]))
        rv = o2_val_map[pair]
        v_d = np.array(r["int_resid_16"], dtype=np.float64)
        v_v = np.array(rv["int_resid_16"], dtype=np.float64)
        corr = float(pearsonr(v_d, v_v)[0]) if (np.std(v_d) > 0 and np.std(v_v) > 0) else 0.0
        same_sign = bool(corr > 0.5 and float(rv["p_emp"]) <= 0.05)
        n_o2_rep += int(same_sign)
        sig_o2_details.append({
            "off1": pair[0],
            "off2": pair[1],
            "pair_type": "bridge(outer,inner)" if (pair[0] in ARM1B_MATCHED_OFFSETS or pair[1] in ARM1B_MATCHED_OFFSETS) else "outer_outer",
            "dev_f2": round(float(r["f2"]), 3),
            "dev_dr2": round(float(r["dr2_2"]), 6),
            "dev_p_adj": float(r["p_adj"]),
            "val_f2": round(float(rv["f2"]), 3),
            "val_p_emp": float(rv["p_emp"]),
            "val_p_adj": float(rv["p_adj"]),
            "dev_val_resid16_r": round(corr, 4),
            "replicates_same_sign": same_sign,
        })

    # Strictly held-out Delta R^2 on DC3000 VAL_DEV using Psph DEV-fitted weights ONLY
    r2_9mer_dev = r2_score(y_raw_dev, yhat9_dev)
    r2_9mer_val = r2_score(y_raw_val, yhat9_val)
    sig_o1_offs = [int(r["offset"]) for r in sig_o1_dev]
    sig_o2_pairs = [(int(r["off1"]), int(r["off2"])) for r in sig_o2_dev]

    if sig_o1_offs or sig_o2_pairs:
        x_dev = build_arm1b_design(wins_dev, sig_o1_offs, sig_o2_pairs)
        x_val = build_arm1b_design(wins_val, sig_o1_offs, sig_o2_pairs)
        # Primary OLS fitted strictly on DEV
        beta_ols, *_ = np.linalg.lstsq(x_dev, y_res_dev, rcond=None)
        rhat_val_ols = x_val @ beta_ols
        r2_tot_val_ols = r2_score(y_raw_val, yhat9_val + rhat_val_ols)
        delta_r2_val_ols = r2_tot_val_ols - r2_9mer_val
        r2_resid_val_ols = r2_score(y_res_val, rhat_val_ols)

        # Order-1 only contribution (ablation: how much comes from outer main effects vs order-2 interactions?)
        if sig_o1_offs:
            x1_dev = build_arm1b_design(wins_dev, sig_o1_offs, [])
            x1_val = build_arm1b_design(wins_val, sig_o1_offs, [])
            b1, *_ = np.linalg.lstsq(x1_dev, y_res_dev, rcond=None)
            delta_r2_val_o1_only = r2_score(y_raw_val, yhat9_val + x1_val @ b1) - r2_9mer_val
        else:
            delta_r2_val_o1_only = 0.0

        # Ridge sensitivity (lambda = 10.0 on non-intercept cols)
        p = x_dev.shape[1]
        pen = np.eye(p, dtype=np.float64) * 10.0
        pen[0, 0] = 0.0
        beta_ridge = np.linalg.solve(x_dev.T @ x_dev + pen, x_dev.T @ y_res_dev)
        delta_r2_val_ridge = r2_score(y_raw_val, yhat9_val + x_val @ beta_ridge) - r2_9mer_val
        n_design_cols = int(p)
    else:
        r2_tot_val_ols = r2_9mer_val
        delta_r2_val_ols = 0.0
        r2_resid_val_ols = 0.0
        delta_r2_val_o1_only = 0.0
        delta_r2_val_ridge = 0.0
        n_design_cols = 0

    # Steer 18 deployment-N label-shuffled null
    null_res = run_arm_1b_shuffled_null(wins_dev, y_res_dev, strata_dev, max_order=max_order, alpha_per_order=alpha_per_order, n_reps=null_reps)

    n_total_rep = n_o1_rep + n_o2_rep
    passed = bool(n_total_rep >= 2 and delta_r2_val_ols >= 0.01)

    return {
        "scan_tier_enforced": cp0_p1b["scan_tier"],
        "max_order_enforced": max_order,
        "alpha_per_order": alpha_per_order,
        "n_dev": int(len(wins_dev)),
        "n_val": int(len(wins_val)),
        "n_tested_o1": len(o1_dev),
        "n_tested_o2": len(o2_dev),
        "n_sig_o1_dev": len(sig_o1_dev),
        "n_sig_o2_dev": len(sig_o2_dev),
        "n_o1_replicated_same_sign": n_o1_rep,
        "n_o2_replicated_same_sign": n_o2_rep,
        "n_total_replicated_same_sign": n_total_rep,
        "baseline_9mer_r2_dev_thinned": round(r2_9mer_dev, 5),
        "baseline_9mer_r2_val_thinned": round(r2_9mer_val, 5),
        "heldout_val_dc3000": {
            "n_design_cols": n_design_cols,
            "r2_9mer": round(r2_9mer_val, 5),
            "r2_total_ols": round(r2_tot_val_ols, 5),
            "delta_r2_ols": round(delta_r2_val_ols, 5),
            "delta_r2_o1_only": round(delta_r2_val_o1_only, 5),
            "delta_r2_ridge10": round(delta_r2_val_ridge, 5),
            "r2_on_residuals_ols": round(r2_resid_val_ols, 5),
        },
        "sig_o1_details": sig_o1_details,
        "top20_sig_o2_details": sig_o2_details[:20],
        "n_sig_o2_bridge": sum(1 for d in sig_o2_details if d["pair_type"] == "bridge(outer,inner)"),
        "n_sig_o2_outer_outer": sum(1 for d in sig_o2_details if d["pair_type"] == "outer_outer"),
        "deployment_n_shuffled_null_steer18": null_res,
        "criteria": {
            "n_replicated_hits_ge_2": n_total_rep >= 2,
            "heldout_delta_r2_ge_001": delta_r2_val_ols >= 0.01,
        },
        "passed": passed,
    }


def write_markdown(rep: dict[str, Any]) -> None:
    a1 = rep["arm_1a"]
    a2 = rep["arm_1b"]
    md = [
        "# CP1 Gate 1 Report — Bacterial 6mA Flanking Modulation (Arm 1A) & `audit-caller` Pivot (Arm 1B)",
        "",
        f"- **Generated (UTC):** `{rep['generated_utc']}` | **Elapsed:** `{rep['elapsed_sec']}s` | **Frozen binary:** `{rep['weft_bin']}`",
        f"- **Overall Gate 1 Verdict:** **`{rep['gate1_verdict']}`**",
        f"  - **Arm 1A (Biological 6mA Flanking, `Psph` `CAGCN6CTC`, `order1_and_1df_only`):** **`{'PASS' if a1['passed'] else 'FAIL'}`** ({a1['n_qualifying_offsets']} qualifying offsets; need `>= 3`)",
        f"  - **Arm 1B (`audit-caller` WGA 9-mer Residuals, `Psph` → `DC3000`, `max_order={a2['max_order_enforced']}`, `alpha={a2['alpha_per_order']}`):** **`{'PASS' if a2['passed'] else 'FAIL'}`** ({a2['n_total_replicated_same_sign']} replicated hits, held-out `ΔR² = {a2['heldout_val_dc3000']['delta_r2_ols']}`; need `>= 2` hits & `ΔR² >= 0.01`)",
        "",
        "## 1. Arm 1A — Biological Flanking Modulation (`Psph` `CAGCN6CTC` Duplexes, `N = 1,211`)",
        "",
        f"- **Enforced Tier (Steer 17/18):** `{a1['scan_tier_enforced']}` → `--max-order {a1['max_order_enforced']}`, `alpha = {a1['alpha_per_order']}` over `{a1['n_variable_offsets']}` variable positions (`[-20..-2, +3..+8, +12..+20]`; 6 locked motif bases `-1,1,2,9,10,11` excluded).",
        f"- **FWER Hits (`p_adj <= 0.05`):** Dorado `y_diff` = **`{a1['n_sig_dorado_ydiff']}`**, PacBio SMRT `IPDRatio` = **`{a1['n_sig_smrt']}`** (`log2`: `{a1['n_sig_log2_smrt']}`), `Psph ΔhsdMSR` KO = **`{a1['n_sig_ko']}`**.",
        f"- **Qualifying Offsets (Dorado `p_adj <= 0.05` & SMRT `p_emp <= 0.01` & `r > 0.5` & KO pass):** **`{a1['n_qualifying_offsets']}`** (`{a1['qualifying_offsets']}`; outer flank: `{a1['qualifying_outer_flank_offsets']}`, internal `N6` spacer: `{a1['qualifying_spacer_offsets']}`).",
        f"- **Cross-Platform Effect-Vector Correlation (`Dorado y_diff` vs `PacBio SMRT IPDRatio`):** pooled across sig offsets `r = {a1['pooled_sig_cross_platform_r_smrt']}` (`log2 SMRT`: `{a1['pooled_sig_cross_platform_r_log2_smrt']}`); across all 34 variable positions (136 base effects) `r = {a1['global_34pos_cross_platform_r_smrt']}`.",
        "",
        "### Top 10 Positions on Dorado `y_diff` (Arm 1A)",
        "",
        "| Offset | Region | Dorado f1 | Dorado r2_1 | Dorado p_adj | SMRT p_emp | SMRT p_adj | KO p_adj |",
        "|---:|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in a1["top10_dorado_ydiff"]:
        md.append(f"| {r['offset']} | `{r['region']}` | {r['f1']} | {r['r2_1']} | {r['p_adj']:.5g} | {r['smrt_p_emp']:.5g} | {r['smrt_p_adj']:.5g} | {r['ko_p_adj']:.5g} |")

    if a1["sig_details"]:
        md += [
            "",
            "### Significant Dorado `y_diff` Offsets: Cross-Platform SMRT & KO Specificity Breakdown",
            "",
            "| Offset | Region | Dorado p_adj | SMRT p_emp | r(Dorado, SMRT) | r(Dorado, log2 SMRT) | KO p_adj | KO atten (L2) | Qualifies? |",
            "|---:|---|---:|---:|---:|---:|---:|---:|---|",
        ]
        for d in a1["sig_details"]:
            md.append(
                f"| {d['offset']} | `{d['region']}` | {d['dorado_p_adj']:.5g} | {d['smrt_p_emp']:.5g} | {d['cross_platform_r_smrt']} | {d['cross_platform_r_log2_smrt']} | {d['ko_p_adj']:.5g} | {d['ko_attenuation_l2']} | **`{d['qualifies']}`** |"
            )

    md += [
        "",
        "## 2. Arm 1B — `audit-caller` Pivot (Out-of-Strain 9-mer Residuals on `Psph` `DEV` → `DC3000` `VAL_DEV`)",
        "",
        f"- **Steer 16 Reference Fix Applied:** 9-mer EB lookup fitted on `1,972,309` `k12` WGA A-sites (`NC_000913.2`). Baseline 9-mer $R^2$ on thinned `Psph` `DEV` (`N = {a2['n_dev']}`) = **`{a2['baseline_9mer_r2_dev_thinned']}`**; on thinned `DC3000` `VAL_DEV` (`N = {a2['n_val']}`) = **`{a2['baseline_9mer_r2_val_thinned']}`**.",
        f"- **Enforced Tier & Steer 18 Threshold:** `{a2['scan_tier_enforced']}` → pre-named `--max-order {a2['max_order_enforced']}`, per-order Bonferroni `alpha = {a2['alpha_per_order']}` (`{a2['n_tested_o1']}` outer order-1 offsets, `{a2['n_tested_o2']}` outer+bridge order-2 pairs).",
        f"- **Discovered Hits on `Psph` `DEV` (`p_adj <= {a2['alpha_per_order']}`):** Order 1 = **`{a2['n_sig_o1_dev']}`** (`{a2['n_o1_replicated_same_sign']}` replicate same-sign on `DC3000`); Order 2 = **`{a2['n_sig_o2_dev']}`** (`{a2['n_sig_o2_bridge']}` bridge, `{a2['n_sig_o2_outer_outer']}` outer-outer; `{a2['n_o2_replicated_same_sign']}` replicate same-sign on `DC3000`).",
        f"- **Strictly Held-Out `DC3000` `VAL_DEV` $\\Delta R^2$ (`{a2['heldout_val_dc3000']['n_design_cols']}` DEV-fitted cols):**",
        f"  - Baseline 9-mer $R^2$ = `{a2['heldout_val_dc3000']['r2_9mer']}` → Combined (9-mer + WEFT OLS) $R^2$ = **`{a2['heldout_val_dc3000']['r2_total_ols']}`** → **`ΔR² = {a2['heldout_val_dc3000']['delta_r2_ols']}`** (pass cutoff `>= 0.01`).",
        f"  - Order-1-only `ΔR²` = `{a2['heldout_val_dc3000']['delta_r2_o1_only']}`; Ridge(`λ=10`) `ΔR²` = `{a2['heldout_val_dc3000']['delta_r2_ridge10']}`; $R^2$ on residuals = `{a2['heldout_val_dc3000']['r2_on_residuals_ols']}`.",
        "",
    ]

    if a2["sig_o1_details"]:
        md += [
            "### Significant Order-1 Outer Offsets (`Psph` `DEV` → `DC3000` `VAL_DEV`)",
            "",
            "| Offset | DEV f1 | DEV r2_1 | DEV p_adj | VAL f1 | VAL p_adj | r(DEV, VAL) | Replicates? |",
            "|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
        for d in a2["sig_o1_details"]:
            md.append(f"| {d['offset']} | {d['dev_f1']} | {d['dev_r2']} | {d['dev_p_adj']:.5g} | {d['val_f1']} | {d['val_p_adj']:.5g} | {d['dev_val_effect_r']} | `{d['replicates_same_sign']}` |")
        md.append("")

    if a2["top20_sig_o2_details"]:
        md += [
            "### Top 20 Significant Order-2 Residual Pairs (`Psph` `DEV` → `DC3000` `VAL_DEV`)",
            "",
            "| Pair | Type | DEV f2 | DEV dr2_2 | DEV p_adj | VAL f2 | VAL p_adj | r(DEV, VAL 16-cell) | Replicates? |",
            "|---|---|---:|---:|---:|---:|---:|---:|---|",
        ]
        for d in a2["top20_sig_o2_details"]:
            md.append(f"| `({d['off1']}, {d['off2']})` | `{d['pair_type']}` | {d['dev_f2']} | {d['dev_dr2']} | {d['dev_p_adj']:.5g} | {d['val_f2']} | {d['val_p_adj']:.5g} | {d['dev_val_resid16_r']} | `{d['replicates_same_sign']}` |")
        md.append("")

    nu = a2["deployment_n_shuffled_null_steer18"]
    b = nu["at_bonferroni_alpha"]
    n05 = nu["at_nominal_005"]
    md += [
        "### Steer 18 Deployment-`N` Label-Shuffled Null (`Psph` `N = 54,392`, `max_order = 2`, `50` reps)",
        "",
        f"- Wall time: `{nu['elapsed_sec']}s` (`{nu['n_perm_per_rep']}` perms/rep).",
        f"- **At Bonferroni `alpha = {nu['alpha_per_order']}` per order:** o1 = `{b['o1_rate']}` `{b['o1_ci95']}`, o2 = `{b['o2_rate']}` `{b['o2_ci95']}`, **union (`o1 ∨ o2`) = `{b['union_rate']}` `{b['union_ci95']}`** (target `<= 0.05`).",
        f"- At unadjusted `0.05` per order (info): o1 = `{n05['o1_rate']}`, o2 = `{n05['o2_rate']}`, union = `{n05['union_rate']}`.",
        "",
    ]
    (RESULTS_DIR / "cp1_gate1.md").write_text("\n".join(md), encoding="utf-8")


def main() -> None:
    t0 = time.monotonic()
    cp0 = json.loads((RESULTS_DIR / "cp0_splits_and_power.json").read_text(encoding="utf-8"))
    p1 = cp0["pillar1"]

    a1 = run_arm_1a(p1["arm_1a_Psph_CAGCN6CTC"])
    a2 = run_arm_1b(p1["arm_1b_audit_caller_WGA"], max_order_req=2, null_reps=50)

    if a1["passed"]:
        verdict = "PASS_ARM_1A"
    elif a2["passed"]:
        verdict = "PIVOT_PASS_ARM_1B"
    else:
        verdict = "KILL"

    rep = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "weft_bin": str(WEFT_BIN),
        "arm_1a": a1,
        "arm_1b": a2,
        "gate1_verdict": verdict,
    }
    (RESULTS_DIR / "cp1_gate1.json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
    write_markdown(rep)
    print(f"[CP1 Gate 1] Done in {rep['elapsed_sec']}s -> Verdict: {verdict} (1A={'PASS' if a1['passed'] else 'FAIL'}, 1B={'PASS' if a2['passed'] else 'FAIL'})")


if __name__ == "__main__":
    main()
