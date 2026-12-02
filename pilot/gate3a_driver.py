#!/usr/bin/env python3
"""Gate 3A structural contrast estimator and Westfall-Young permutation driver.

Covered by O.J.R.'s Pass 0 debt-cap exception (Steer 3): implements ONLY the three
pre-registered Gate 3A contrasts on unified L = 40 windows (offsets [-35, +4],
where 0 is the 3'-OH anchor) and their within-stratum two-group permutation null
(terminators vs bact_k50_mask-matched random intergenic windows).

Exact contrasts (BLUEPRINT.md §5):
  1. T_comp  : Signed (WC+GU) minus non-complementary mismatches (N_mm) on B_on
  2. T_gu_ac : Signed (GU + UG - AC - CA) RNA-strandedness on B_on
  3. T_diag  : On-band (B_on) minus span-matched off-band (B_off) WC+GU excess

Each contrast is evaluated as Delta_T = T(group==1) - T(group==0) under within-stratum
label permutations with Westfall-Young max-T FWER calibration across the 3 contrasts.
"""

from __future__ import annotations

import numpy as np

WIN_LEN = 40
OFFSETS = np.arange(-35, 5, dtype=np.int32)  # [-35 .. +4] inclusive, len == 40

# Base encoding: A=0, C=1, G=2, T/U=3
_LUT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (("A", 0), ("a", 0), ("C", 1), ("c", 1), ("G", 2), ("g", 2), ("T", 3), ("t", 3), ("U", 3), ("u", 3)):
    _LUT[ord(_ch)] = _v

# 4x4 weight matrices W[a, b] applied to marginal-subtracted excess delta_ij(a, b)
W_COMP = np.zeros((4, 4), dtype=np.float64)
for _a, _b in ((0, 3), (3, 0), (1, 2), (2, 1), (2, 3), (3, 2)):  # AU, UA, CG, GC, GU, UG
    W_COMP[_a, _b] = 1.0

W_MM = np.zeros((4, 4), dtype=np.float64)
for _a, _b in ((0, 1), (1, 0), (0, 2), (2, 0), (1, 3), (3, 1)):  # AC, CA, AG, GA, CU, UC
    W_MM[_a, _b] = 1.0

W_COMP_MINUS_MM = W_COMP - W_MM

W_GU_AC = np.zeros((4, 4), dtype=np.float64)
W_GU_AC[2, 3] = 1.0   # G-U
W_GU_AC[3, 2] = 1.0   # U-G
W_GU_AC[0, 1] = -1.0  # A-C
W_GU_AC[1, 0] = -1.0  # C-A


def _build_band_masks() -> tuple[np.ndarray, np.ndarray]:
    """Build exact pair-weight matrices M_on (40x40) and M_off_weighted (40x40)."""
    on_mask = np.zeros((WIN_LEN, WIN_LEN), dtype=bool)
    off_by_d: dict[int, list[tuple[int, int]]] = {d: [] for d in range(5, 25)}
    on_counts_d: dict[int, int] = {d: 0 for d in range(5, 25)}

    for i in range(WIN_LEN):
        oi = int(OFFSETS[i])
        for j in range(i + 1, WIN_LEN):
            oj = int(OFFSETS[j])
            d = oj - oi
            if d < 5 or d > 24:
                continue
            s = oi + oj
            if (-34 <= oi) and (oj <= -8) and (-48 <= s <= -34):
                on_mask[i, j] = True
                on_counts_d[d] += 1
            elif s < -48 or s > -34:
                off_by_d[d].append((i, j))

    n_on = int(np.sum(on_mask))
    m_on = on_mask.astype(np.float64) / max(n_on, 1)

    m_off = np.zeros((WIN_LEN, WIN_LEN), dtype=np.float64)
    w_tot = 0.0
    for d, cnt in on_counts_d.items():
        if cnt == 0 or not off_by_d[d]:
            continue
        wd = cnt / n_on
        w_tot += wd
        per_pair = wd / len(off_by_d[d])
        for i, j in off_by_d[d]:
            m_off[i, j] = per_pair
    if w_tot > 0.0:
        m_off /= w_tot
    return m_on, m_off


M_ON, M_OFF = _build_band_masks()
M_DIAG = M_ON - M_OFF  # (40, 40)


def encode_onehot(seqs: list[str]) -> np.ndarray:
    """Encode N length-40 DNA/RNA strings into float32 matrix X of shape (N, 160)."""
    n = len(seqs)
    if n == 0:
        return np.empty((0, WIN_LEN * 4), dtype=np.float32)
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, WIN_LEN)
    idx = _LUT[raw]
    if np.any(idx >= 4):
        raise ValueError("Gate 3A encoder received non-ACGTU base")
    x = np.zeros((n, WIN_LEN, 4), dtype=np.float32)
    rows = np.arange(n)[:, None]
    cols = np.arange(WIN_LEN)[None, :]
    x[rows, cols, idx] = 1.0
    return x.reshape(n, WIN_LEN * 4)


def _group_contrasts(x: np.ndarray) -> np.ndarray:
    """Compute [T_comp, T_gu_ac, T_diag] for a single group one-hot matrix X (N, 160)."""
    n = x.shape[0]
    if n == 0:
        return np.zeros(3, dtype=np.float64)
    # Empirical joint frequencies P[i, a, j, b] = (X^T X) / N
    p_joint = (x.T @ x).astype(np.float64) / float(n)
    p_marg = x.mean(axis=0, dtype=np.float64)  # (160,)
    delta = (p_joint - np.outer(p_marg, p_marg)).reshape(WIN_LEN, 4, WIN_LEN, 4)

    # Contract base axes with exact 4x4 contrast weights -> (40, 40)
    e_comp_mm = np.einsum("iajb,ab->ij", delta, W_COMP_MINUS_MM)
    e_gu_ac = np.einsum("iajb,ab->ij", delta, W_GU_AC)
    e_comp = np.einsum("iajb,ab->ij", delta, W_COMP)

    t_comp = float(np.sum(e_comp_mm * M_ON))
    t_gu_ac = float(np.sum(e_gu_ac * M_ON))
    t_diag = float(np.sum(e_comp * M_DIAG))
    return np.array([t_comp, t_gu_ac, t_diag], dtype=np.float64)


def run_gate3a_permutation(
    seqs: list[str],
    is_fg: np.ndarray,
    strata: np.ndarray,
    n_perm: int = 1000,
    seed: int = 271828,
) -> dict[str, object]:
    """Run two-group within-stratum Westfall-Young max-T permutation across the 3 Gate 3A contrasts.

    Returns exact observed differences Delta_T = T(fg) - T(bg), one-sided positive p_raw / p_adj,
    one-sided negative p_raw_neg (for antisense GU-vs-AC sign-reversal), and max-T summary.
    """
    x = encode_onehot(seqs)
    fg = np.asarray(is_fg, dtype=bool)
    st = np.asarray(strata, dtype=np.int64)
    if len(fg) != len(seqs) or len(st) != len(seqs):
        raise ValueError("Mismatched input lengths")

    # Pre-group indices by stratum
    uniq_strata = np.unique(st)
    stratum_groups: list[tuple[np.ndarray, int]] = []
    for s in uniq_strata:
        idx = np.flatnonzero(st == s)
        k = int(np.sum(fg[idx]))
        if 0 < k < len(idx):
            stratum_groups.append((idx, k))

    obs_fg = _group_contrasts(x[fg])
    obs_bg = _group_contrasts(x[~fg])
    obs = obs_fg - obs_bg  # shape (3,)

    rng = np.random.default_rng(seed)
    perm_stats = np.empty((n_perm, 3), dtype=np.float64)
    # Fixed fg indices in strata with all-fg or all-bg
    base_fg = fg.copy()
    for b in range(n_perm):
        p_fg = base_fg.copy()
        for idx, k in stratum_groups:
            chosen = rng.choice(idx, size=k, replace=False)
            p_fg[idx] = False
            p_fg[chosen] = True
        perm_stats[b] = _group_contrasts(x[p_fg]) - _group_contrasts(x[~p_fg])

    # Studentize by permutation SD for balanced Westfall-Young max-T across the 3 contrasts
    perm_sd = np.maximum(np.std(perm_stats, axis=0, ddof=1), 1e-12)
    z_obs = obs / perm_sd
    z_perm = perm_stats / perm_sd
    max_pos_perm = np.max(z_perm, axis=1)
    min_neg_perm = np.min(z_perm, axis=1)  # CP0 stand-in addition: one-sided negative max-T (antisense rule)
    max_abs_perm = np.max(np.abs(z_perm), axis=1)

    names = ("T_comp", "T_gu_ac", "T_diag")
    contrasts = {}
    for j, name in enumerate(names):
        p_raw_pos = float((1 + np.sum(perm_stats[:, j] >= obs[j])) / (n_perm + 1))
        p_raw_neg = float((1 + np.sum(perm_stats[:, j] <= obs[j])) / (n_perm + 1))
        p_adj_pos = float((1 + np.sum(max_pos_perm >= z_obs[j])) / (n_perm + 1))
        p_adj_neg = float((1 + np.sum(min_neg_perm <= z_obs[j])) / (n_perm + 1))
        p_adj_two = float((1 + np.sum(max_abs_perm >= abs(z_obs[j]))) / (n_perm + 1))
        contrasts[name] = {
            "fg": round(float(obs_fg[j]), 6),
            "bg": round(float(obs_bg[j]), 6),
            "delta": round(float(obs[j]), 6),
            "z_perm": round(float(z_obs[j]), 4),
            "p_raw_pos": round(p_raw_pos, 5),
            "p_raw_neg": round(p_raw_neg, 5),
            "p_adj_pos": round(p_adj_pos, 5),
            "p_adj_neg": round(p_adj_neg, 5),
            "p_adj_two": round(p_adj_two, 5),
        }

    return {
        "n_fg": int(np.sum(fg)),
        "n_bg": int(np.sum(~fg)),
        "n_perm": int(n_perm),
        "n_active_strata": len(stratum_groups),
        "n_on_pairs": int(np.sum(M_ON > 0)),
        "n_off_pairs": int(np.sum(M_OFF > 0)),
        "contrasts": contrasts,
        "any_sig_pos_05": any(c["p_adj_pos"] <= 0.05 for c in contrasts.values()),
        "any_sig_neg_05": any(c["p_adj_neg"] <= 0.05 for c in contrasts.values()),
        "any_sig_two_05": any(c["p_adj_two"] <= 0.05 for c in contrasts.values()),
    }
