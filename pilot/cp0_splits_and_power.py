#!/usr/bin/env python3
"""CP0 ACF-driven thinning, post-filter N, variance/MDE_80%, PacBio missingness & SHA256 split lock.

VAULT_FINAL GUARD:
  - Pillar 1 VAULT_FINAL files (BC*, kp_*) are NEVER downloaded or opened; their manifest
    records only immutable Zenodo file keys + MD5 checksums from cp0_dataset_verification.json.
  - Pillar 2A VAULT_FINAL species (C. vibrioides, V. natriegens) are NEVER extracted; their
    manifest records only immutable GEO GSM accessions.
  - Pillar 2B (and Pillar 2A B. subtilis) parsers enforce `bsub_block_split(pos0)` exclusion
    of blocks mod 5 in {3, 4} (and 5-kb boundary buffers) as the VERY FIRST statement in every loop.

Writes:
  - splits/p{1,2a,2b}_{dev,val_dev,vault_final}_manifest.tsv
  - splits/SHA256SUMS.txt
  - results/cp0_splits_and_power.json
  - results/cp0_splits_and_power.md
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2, pearsonr

from bact_prep import (
    RepliconMeta,
    assert_not_vault_name,
    bsub_block_split,
    build_bact_k50_mask,
    assign_strata,
    bsub_interval_touches_vault,
    collapse_palindromic_duplexes,
    compute_spatial_acf,
    load_fasta_gz,
    load_refseq_genome,
    revcomp,
    thin_indices_sorted,
    window_passes_mask,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
SPLITS_DIR = REPO_ROOT / "splits"
RESULTS_DIR = REPO_ROOT / "results"
VERIF_JSON = RESULTS_DIR / "cp0_dataset_verification.json"

CACHE_DIR = DATA_DIR / "cache"  # gitignored row-level cache consumed by pilot/cp0_null_panel.py --part realnull

# Pre-registered lag grid d in {L, 100, 250, 500, 1000, 2500, 5000} (ROADMAP Steer 14).
# CP0 stand-in fix: first lag is now the arm's window length L (Neon used 64 for Arm 1A and 32 for Arm 1B).
L_1A = 41  # Psph CAGCN6CTC duplex window [-20, +20]
L_1B = 31  # A-centred [-15, +15]
L_P2 = 40  # Gate 3 unified window [-35, +4]
LAGS_1A = [L_1A, 100, 250, 500, 1000, 2500, 5000]
LAGS_1B = [L_1B, 100, 250, 500, 1000, 2500, 5000]
LAGS_P2 = [L_P2, 100, 250, 500, 1000, 2500, 5000]
_BASE4 = np.full(256, 4, dtype=np.uint8)
for _c, _v in (("A", 0), ("C", 1), ("G", 2), ("T", 3)):
    _BASE4[ord(_c)] = _v


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def select_d_thin(acf_map: dict[int, dict[str, float]], min_lag: int) -> tuple[int, bool]:
    """Pre-registered ACF rule (Steer 14): smallest lag >= min_lag with |ACF| < 0.05.

    Returns (d_thin, rule_satisfied). CP0 stand-in fix: when NO lag in the grid satisfies the rule,
    Neon's version silently returned the largest lag; it now still returns the largest lag (so a
    manifest can be written) but flags rule_satisfied=False, which the callers treat as an abort.
    """
    for lag in sorted(acf_map.keys()):
        if lag < min_lag:
            continue
        if abs(acf_map[lag]["acf"]) < 0.05:
            return int(lag), True
    return int(max(acf_map.keys())), False


def analytical_mde_80(n: int, sigma: float, df: int, n_tests: int, alpha: float = 0.05, legacy: bool = False) -> float | None:
    """Analytical 80%-power MDE (raw outcome units) for one df-parameter test at Bonferroni alpha/n_tests.

    Noncentral chi-square approximation to weft's per-test F statistic, uniform base composition.
    Effect model: one base (order 1) or one base pair (order 2) shifted by delta.
      order 1 (df=3): ncp = N * p(1-p) * (delta/sigma)^2 with p = 1/4  -> weight 0.1875
      order 2 (df=9): only the interaction part of a single-cell shift is tested after main effects;
                      its variance is (p(1-p))^2 = 0.03516 for p = 1/4
    CP0 stand-in fix: Neon's version used weights 0.25 / 0.0625 (allele frequency, not variance),
    which understates the MDE by x1.155 (order 1) and x1.333 (order 2). legacy=True reproduces it.
    """
    if n < 20 or sigma <= 0.0 or n_tests < 1:
        return None
    crit = float(chi2.isf(alpha / n_tests, df))
    # Solve P(ncx2(df, ncp) >= crit) == 0.80
    ncp = float(brentq(lambda lam: float(ncx2.sf(crit, df, lam)) - 0.80, 1e-6, 1e6))
    if legacy:
        p_eff = 0.25 if df == 3 else (0.0625 if df == 9 else 0.25)
    else:
        p_eff = 0.1875 if df == 3 else (0.1875 ** 2 if df == 9 else 0.1875)
    delta = sigma * float(np.sqrt(ncp / (n * p_eff)))
    return round(delta, 5)


def mde_pair(n: int, sigma: float, n_tests_o1: int, n_tests_o2: int) -> dict[str, float | None]:
    return {
        "mde_80_order1": analytical_mde_80(n, sigma, 3, n_tests_o1),
        "mde_80_order2": analytical_mde_80(n, sigma, 9, n_tests_o2),
        "mde_80_order1_pre_fix": analytical_mde_80(n, sigma, 3, n_tests_o1, legacy=True),
        "mde_80_order2_pre_fix": analytical_mde_80(n, sigma, 9, n_tests_o2, legacy=True),
    }


def scan_tier(n_dev: int) -> str:
    if n_dev >= 10_000:
        return "order1_order2_order3(min_exp=5)"
    if n_dev >= 2_000:
        return "order1_order2"
    if n_dev >= 500:
        return "order1_and_1df_only"
    return "DROP_N_LT_500"


def load_nc000913_2() -> dict[str, RepliconMeta]:
    """Load NC_000913.2 FASTA + GenBank feature table matching GSE95211 GSM2500131."""
    fna = DATA_DIR / "refseq" / "NC_000913.2.fna"
    ft = DATA_DIR / "refseq" / "NC_000913.2.ft.txt"
    seqs = load_fasta_gz(fna)
    key = next(iter(seqs.keys()))
    seq = seqs[key]
    n = len(seq)
    rep = RepliconMeta(
        name="NC_000913.2", seq=seq, length=n, is_linear=False, ori_pos=None,
        cds_frame=np.full(n, 3, dtype=np.int8), gff_repeat_mask=np.zeros(n, dtype=bool),
    )
    rep_types = {"rRNA", "tRNA", "tmRNA", "mobile_element", "repeat_region"}
    trans_re = re.compile(r"(transposase|\bis\d+\b|insertion sequence|integrase)", re.IGNORECASE)
    cur_type = None
    cur_s0 = cur_e0 = 0
    cur_strand = "+"
    for ln in ft.read_text(encoding="utf-8").splitlines():
        if not ln or ln.startswith(">"):
            continue
        if not ln.startswith("\t"):
            parts = ln.split("\t")
            if len(parts) >= 3:
                s_raw = int(parts[0].lstrip("<>"))
                e_raw = int(parts[1].lstrip("<>"))
                cur_type = parts[2].strip()
                cur_strand = "+" if s_raw <= e_raw else "-"
                cur_s0 = max(0, min(s_raw, e_raw) - 1)
                cur_e0 = min(n, max(s_raw, e_raw))
                if cur_type in rep_types:
                    rep.gff_repeat_mask[cur_s0:cur_e0] = True
                elif cur_type == "CDS":
                    idx = np.arange(cur_e0 - cur_s0, dtype=np.int32)
                    frames = (idx % 3 if cur_strand == "+" else (cur_e0 - cur_s0 - 1 - idx) % 3).astype(np.int8)
                    sl = rep.cds_frame[cur_s0:cur_e0]
                    sl[sl == 3] = frames[sl == 3]
        elif cur_type in ("gene", "CDS"):
            parts = ln.strip().split("\t")
            if len(parts) >= 2:
                k, v = parts[0], parts[1]
                if k == "gene" and v == "dnaA" and rep.ori_pos is None:
                    rep.ori_pos = (cur_s0 + cur_e0) // 2
                if cur_type == "CDS" and k == "product" and trans_re.search(v):
                    rep.gff_repeat_mask[cur_s0:cur_e0] = True
    if rep.ori_pos is None:
        rep.ori_pos = 0
    return {"NC_000913.2": rep}


def load_bedmethyl_chrom(
    bed_path: Path, chrom_token: str, min_cov: int = 10, ref_seq: str | None = None
) -> tuple[dict[int, tuple[float, float]], dict[int, tuple[float, float]]]:
    """Load Dorado bedMethyl into (+ dict, - dict) mapping 0-based pos -> (frac_mod in [0,1], cov).

    Steer 16 guard: when ref_seq is provided, verifies that every 6mA ('a') call matches 'A' on '+'
    and 'T' on '-' in ref_seq (raises AssertionError if reference version mismatch detected).
    """
    assert_not_vault_name(bed_path.name)
    pos_p: dict[int, tuple[float, float]] = {}
    pos_m: dict[int, tuple[float, float]] = {}
    n_checked = 0
    n_matched = 0
    ref_len = len(ref_seq) if ref_seq is not None else 0
    with bed_path.open("rt", encoding="utf-8") as fh:
        for ln in fh:
            parts = ln.split("\t")
            if len(parts) < 11 or chrom_token not in parts[0]:
                continue
            cov = float(parts[9])
            if cov < min_cov:
                continue
            p0 = int(parts[1])
            strand = parts[5]
            if ref_seq is not None and parts[3] == "a":
                n_checked += 1
                expected = "A" if strand == "+" else "T"
                if 0 <= p0 < ref_len and ref_seq[p0] == expected:
                    n_matched += 1
            frac = float(parts[10]) / 100.0
            if strand == "+":
                pos_p[p0] = (frac, cov)
            elif strand == "-":
                pos_m[p0] = (frac, cov)
    if ref_seq is not None and n_checked > 0:
        match_frac = n_matched / n_checked
        if match_frac < 0.999:
            raise AssertionError(
                f"Steer 16 reference mismatch on {bed_path.name}: only {n_matched}/{n_checked} "
                f"({match_frac:.4%}) 6mA calls match expected reference base (A on +, T on -)."
            )
    return pos_p, pos_m


def load_smrt_gff_chrom(
    gff_path: Path, chrom_token: str, ref_seq: str | None = None
) -> tuple[dict[int, float], dict[int, float]]:
    """Load PacBio ipdSummary GFF into (+ dict, - dict) mapping 0-based pos -> IPDRatio.

    Steer 16 guard: when ref_seq is provided, verifies that the center base of the GFF context
    (and 'A'/'T' for m6A features) matches ref_seq.
    """
    assert_not_vault_name(gff_path.name)
    pos_p: dict[int, float] = {}
    pos_m: dict[int, float] = {}
    ipd_re = re.compile(r"IPDRatio=([0-9.]+)")
    ctx_re = re.compile(r"context=([ACGTN]{41})")
    n_checked = 0
    n_matched = 0
    ref_len = len(ref_seq) if ref_seq is not None else 0
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    with gff_path.open("rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln or ln[0] == "#":
                continue
            parts = ln.split("\t")
            if len(parts) < 9 or chrom_token not in parts[0]:
                continue
            m = ipd_re.search(parts[8])
            if not m:
                continue
            p0 = int(parts[3]) - 1
            strand = parts[6]
            if ref_seq is not None and 0 <= p0 < ref_len:
                cm = ctx_re.search(parts[8])
                if cm:
                    center = cm.group(1)[20]
                    if center in comp:
                        n_checked += 1
                        expected = center if strand == "+" else comp[center]
                        if ref_seq[p0] == expected:
                            n_matched += 1
            val = float(m.group(1))
            if strand == "+":
                pos_p[p0] = val
            elif strand == "-":
                pos_m[p0] = val
    if ref_seq is not None and n_checked > 0:
        match_frac = n_matched / n_checked
        if match_frac < 0.999:
            raise AssertionError(
                f"Steer 16 reference mismatch on {gff_path.name}: only {n_matched}/{n_checked} "
                f"({match_frac:.4%}) SMRT calls match reference base."
            )
    return pos_p, pos_m


def analyze_pillar1(verif: dict[str, Any]) -> dict[str, Any]:
    print("[CP0 P1] Loading Psph, k12 (NC_000913.2 per Steer 16), DC3000 RefSeq genomes & bact_k50_mask...")
    g_psph = load_refseq_genome(DATA_DIR / "refseq/Pseudomonas_syringae_1448A_Psph.fna.gz", DATA_DIR / "refseq/Pseudomonas_syringae_1448A_Psph.gff.gz")
    m_psph = build_bact_k50_mask(g_psph)
    rep_psph = g_psph["NC_005773.3"]

    # Steer 16 fix: Zenodo k12 bedMethyl files are aligned to NC_000913.2 (100% A/T match vs 29% on NC_000913.3).
    g_k12 = load_nc000913_2()
    m_k12 = build_bact_k50_mask(g_k12)
    rep_k12 = g_k12["NC_000913.2"]

    g_dc = load_refseq_genome(DATA_DIR / "refseq/Pseudomonas_syringae_DC3000.fna.gz", DATA_DIR / "refseq/Pseudomonas_syringae_DC3000.gff.gz")
    m_dc = build_bact_k50_mask(g_dc)
    rep_dc = g_dc["NC_004578.1"]

    zdir = DATA_DIR / "zenodo_15165726"
    print("[CP0 P1] Loading Psph WT / WGA / dhsdMSR Dorado & PacBio SMRT (with Steer 16 base-match assertions)...")
    psph_wt_p, psph_wt_m = load_bedmethyl_chrom(zdir / "Psph_WT_dorado.bed", "NC_005773.3", ref_seq=rep_psph.seq)
    psph_wga_p, psph_wga_m = load_bedmethyl_chrom(zdir / "Psph_WGA_Dorado.bed", "NC_005773.3", ref_seq=rep_psph.seq)
    psph_ko_p, psph_ko_m = load_bedmethyl_chrom(zdir / "Psph_dhsdMSR_dorado.bed", "NC_005773.3", ref_seq=rep_psph.seq)
    smrt_wt_p, smrt_wt_m = load_smrt_gff_chrom(zdir / "Psph_WT_SMRT.gff", "NC_005773.3", ref_seq=rep_psph.seq)

    # Arm 1A: Psph Type I hsdMSR bipartite motif C[m6A]GCNNNNNNCTC (opposite strand G[m6A]GNNNNNNGCTG at +9)
    # Find both + and - occurrences on NC_005773.3, collapse each duplex to 1 row
    seq = rep_psph.seq
    half = 20  # 41-bp window centered on C[m6A]GC (-20..+20), spans full bipartite motif + flanks
    motif_re = re.compile(r"(?=(CAGC[ACGT]{6}CTC))")
    motif_rc_re = re.compile(r"(?=(GAG[ACGT]{6}GCTG))")

    duplex_rows: list[tuple[int, str, float, float, float, float | None]] = []
    n_raw_motifs = 0
    n_mask_pass = 0
    n_both_1a = 0  # duplexes with calls on both strands (WT and WGA)
    for m in motif_re.finditer(seq):
        n_raw_motifs += 1
        a_pos = m.start() + 1  # methylated A in C[A]GC (+)
        # Methylated A on (-) strand is opposite the T of CTC, i.e. m.start() + 11.
        # CP0 stand-in fix: Neon used +10 (a C on +), which never has a (-) 6mA call, so every
        # '+' duplex silently fell back to the '+' strand only (checked: 702/702 calls at +11, 0 at +10).
        opp_pos = m.start() + 11
        if not window_passes_mask(rep_psph, a_pos - half, 2 * half + 1):
            continue
        n_mask_pass += 1
        # Duplex average of + and - strand calls (if present in both WT & WGA)
        wt_vals, wga_vals, ko_vals, smrt_vals = [], [], [], []
        if a_pos in psph_wt_p and a_pos in psph_wga_p:
            wt_vals.append(psph_wt_p[a_pos][0]); wga_vals.append(psph_wga_p[a_pos][0])
            if a_pos in psph_ko_p: ko_vals.append(psph_ko_p[a_pos][0])
            if a_pos in smrt_wt_p: smrt_vals.append(smrt_wt_p[a_pos])
        if opp_pos in psph_wt_m and opp_pos in psph_wga_m:
            wt_vals.append(psph_wt_m[opp_pos][0]); wga_vals.append(psph_wga_m[opp_pos][0])
            if opp_pos in psph_ko_m: ko_vals.append(psph_ko_m[opp_pos][0])
            if opp_pos in smrt_wt_m: smrt_vals.append(smrt_wt_m[opp_pos])
        if wt_vals:
            n_both_1a += int(len(wt_vals) == 2)
            y_diff = float(np.mean(wt_vals) - np.mean(wga_vals))
            y_ko = float(np.mean(ko_vals) - np.mean(wga_vals)) if ko_vals else float("nan")
            smrt_v = float(np.mean(smrt_vals)) if smrt_vals else None
            duplex_rows.append((a_pos, "+", y_diff, float(np.mean(wt_vals)), y_ko, smrt_v))

    for m in motif_rc_re.finditer(seq):
        n_raw_motifs += 1
        # GAGNNNNNNGCTG on + strand corresponds to C[A]GCNNNNNNCTC on - strand
        # Methylated A on - strand is at m.start() + 11 (opposite T in GCTG); on + strand is at m.start() + 1 (G[A]G)
        a_minus = m.start() + 11
        a_plus = m.start() + 1
        if not window_passes_mask(rep_psph, a_minus - half, 2 * half + 1):
            continue
        n_mask_pass += 1
        wt_vals, wga_vals, ko_vals, smrt_vals = [], [], [], []
        if a_minus in psph_wt_m and a_minus in psph_wga_m:
            wt_vals.append(psph_wt_m[a_minus][0]); wga_vals.append(psph_wga_m[a_minus][0])
            if a_minus in psph_ko_m: ko_vals.append(psph_ko_m[a_minus][0])
            if a_minus in smrt_wt_m: smrt_vals.append(smrt_wt_m[a_minus])
        if a_plus in psph_wt_p and a_plus in psph_wga_p:
            wt_vals.append(psph_wt_p[a_plus][0]); wga_vals.append(psph_wga_p[a_plus][0])
            if a_plus in psph_ko_p: ko_vals.append(psph_ko_p[a_plus][0])
            if a_plus in smrt_wt_p: smrt_vals.append(smrt_wt_p[a_plus])
        if wt_vals:
            n_both_1a += int(len(wt_vals) == 2)
            y_diff = float(np.mean(wt_vals) - np.mean(wga_vals))
            y_ko = float(np.mean(ko_vals) - np.mean(wga_vals)) if ko_vals else float("nan")
            smrt_v = float(np.mean(smrt_vals)) if smrt_vals else None
            duplex_rows.append((a_minus, "-", y_diff, float(np.mean(wt_vals)), y_ko, smrt_v))

    duplex_rows.sort(key=lambda x: x[0])
    pos_1a = np.array([r[0] for r in duplex_rows], dtype=np.int64)
    ydiff_1a = np.array([r[2] for r in duplex_rows], dtype=np.float64)
    ywt_1a = np.array([r[3] for r in duplex_rows], dtype=np.float64)
    yko_1a = np.array([r[4] for r in duplex_rows if not np.isnan(r[4])], dtype=np.float64)
    acf_1a = compute_spatial_acf(pos_1a, ydiff_1a, LAGS_1A)
    d_thin_1a, rule_ok_1a = select_d_thin(acf_1a, min_lag=L_1A)
    kept_1a = thin_indices_sorted(pos_1a, d_thin=d_thin_1a, chrom_len=rep_psph.length, is_circular=True)
    n_1a = len(kept_1a)
    sd_1a = float(np.std(ydiff_1a[kept_1a], ddof=1)) if n_1a > 1 else 0.0
    smrt_present = sum(1 for i in kept_1a if duplex_rows[i][5] is not None)
    smrt_missing_frac = round(1.0 - smrt_present / max(n_1a, 1), 4)
    # 40 flanking offsets minus 6 locked motif bases -> 34 order-1 tests, C(34,2) = 561 order-2 tests
    mde_1a = mde_pair(n_1a, sd_1a, 34, 561)
    mde_1a_o1 = mde_1a["mde_80_order1"]

    # Row-level cache for the real-outcome circular-shift null (pilot/cp0_null_panel.py --part realnull)
    def _win_1a(p: int, strand: str) -> str:
        w = seq[p - half : p + half + 1]
        return w if strand == "+" else revcomp(w)

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_1a.npz",
        pos=pos_1a,
        strand=np.array([r[1] for r in duplex_rows]),
        y=ydiff_1a,
        y_wt=ywt_1a,
        y_ko=np.array([r[4] for r in duplex_rows], dtype=np.float64),
        smrt=np.array([np.nan if r[5] is None else float(r[5]) for r in duplex_rows], dtype=np.float64),
        win=np.array([_win_1a(r[0], r[1]) for r in duplex_rows]),
        strata=assign_strata(rep_psph, pos_1a),
        kept=kept_1a,
        chrom_len=rep_psph.length,
    )

    # Arm 1B: Fit out-of-strain 9-mer empirical-Bayes lookup on ALL unthinned k12 WGA A-sites
    print("[CP0 P1] Fitting out-of-strain 9-mer EB lookup on k12 WGA (NC_000913.2) -> testing residuals on Psph & DC3000 WGA...")
    k12_wga_p, k12_wga_m = load_bedmethyl_chrom(zdir / "k12WGA_dorado.bed", "NC_000913", ref_seq=rep_k12.seq)
    dc_wga_p, dc_wga_m = load_bedmethyl_chrom(zdir / "DC3000WGA_Dorado.bed", "NC_004578.1", ref_seq=rep_dc.seq)

    def extract_a_9mer_idx(seq_s: str, pos0: int, strand: str) -> int | None:
        if pos0 < 15 or pos0 + 16 > len(seq_s):
            return None
        w9 = seq_s[pos0 - 4 : pos0 + 5] if strand == "+" else revcomp(seq_s[pos0 - 4 : pos0 + 5])
        if len(w9) != 9 or w9[4] != "A":
            return None
        # 8 flanking bases (indices 0..3, 5..8) -> 16-bit integer 0..65535
        idx = 0
        for ch in w9[:4] + w9[5:]:
            b = _BASE4[ord(ch)]
            if b >= 4:
                return None
            idx = (idx << 2) | int(b)
        return idx

    sum_9 = np.zeros(65536, dtype=np.float64)
    cnt_9 = np.zeros(65536, dtype=np.float64)
    k12_seq = rep_k12.seq
    n_k12_fit = 0
    for strand, dmap in (("+", k12_wga_p), ("-", k12_wga_m)):
        for p0, (frac, _) in dmap.items():
            if not window_passes_mask(rep_k12, p0 - 15, 31):
                continue
            code = extract_a_9mer_idx(k12_seq, p0, strand)
            if code is not None:
                sum_9[code] += frac
                cnt_9[code] += 1.0
                n_k12_fit += 1
    prior_mean = float(np.sum(sum_9) / max(np.sum(cnt_9), 1.0))
    m0 = 5.0
    lookup_9 = (sum_9 + m0 * prior_mean) / (cnt_9 + m0)

    def eval_wga_residuals(rep_s: RepliconMeta, d_p: dict[int, tuple[float, float]], d_m: dict[int, tuple[float, float]]) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        pts: list[tuple[int, float, float]] = []
        s_str = rep_s.seq
        # Take + strand A-positions (non-redundant canonical strand; avoids paired A/T duplex proximity)
        for p0, (frac, _) in d_p.items():
            if not window_passes_mask(rep_s, p0 - 15, 31):
                continue
            code = extract_a_9mer_idx(s_str, p0, "+")
            if code is not None:
                pts.append((p0, frac, float(lookup_9[code])))
        pts.sort(key=lambda x: x[0])
        pos_a = np.array([x[0] for x in pts], dtype=np.int64)
        y_a = np.array([x[1] for x in pts], dtype=np.float64)
        yhat_a = np.array([x[2] for x in pts], dtype=np.float64)
        res_a = y_a - yhat_a
        ss_res = float(np.sum(res_a ** 2))
        ss_tot = float(np.sum((y_a - np.mean(y_a)) ** 2))
        r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
        return pos_a, y_a, res_a, round(r2, 5)

    p1b_pos, p1b_y, p1b_res, p1b_r2_dev = eval_wga_residuals(rep_psph, psph_wga_p, psph_wga_m)
    dc_pos, dc_y, dc_res, p1b_r2_val = eval_wga_residuals(rep_dc, dc_wga_p, dc_wga_m)

    # CP0 stand-in fix: ACF on ALL Psph WGA A-sites. Neon measured it on a strided 50k subsample
    # (every ~10th sorted site), which removed nearly all short-lag pairs (9 pairs at lag 32).
    acf_1b = compute_spatial_acf(p1b_pos, p1b_res, LAGS_1B)
    d_thin_1b, rule_ok_1b = select_d_thin(acf_1b, min_lag=L_1B)
    kept_1b_dev = thin_indices_sorted(p1b_pos, d_thin=d_thin_1b, chrom_len=rep_psph.length, is_circular=True)
    kept_1b_val = thin_indices_sorted(dc_pos, d_thin=d_thin_1b, chrom_len=rep_dc.length, is_circular=True)
    sd_1b_dev = float(np.std(p1b_res[kept_1b_dev], ddof=1))
    # Matched-offsets -4..+4 on [-15..+15] leaves 22 outer offsets -> 22 order-1 tests, 22*21/2 + 22*8 = 407 order-2 tests
    mde_1b = mde_pair(len(kept_1b_dev), sd_1b_dev, 22, 407)
    mde_1b_o1 = mde_1b["mde_80_order1"]

    np.save(CACHE_DIR / "cp0_arm1b_k12_lookup9.npy", lookup_9)
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_1b.npz",
        pos=p1b_pos,
        y=p1b_res,
        y_raw=p1b_y,
        yhat_9mer=p1b_y - p1b_res,
        win=np.array([rep_psph.seq[int(p) - 15 : int(p) + 16] for p in p1b_pos]),
        strata=assign_strata(rep_psph, p1b_pos),
        kept=kept_1b_dev,
        chrom_len=rep_psph.length,
    )
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_1b_val.npz",
        pos=dc_pos,
        y=dc_res,
        y_raw=dc_y,
        yhat_9mer=dc_y - dc_res,
        win=np.array([rep_dc.seq[int(p) - 15 : int(p) + 16] for p in dc_pos]),
        strata=assign_strata(rep_dc, dc_pos),
        kept=kept_1b_val,
        chrom_len=rep_dc.length,
    )

    # Write Pillar 1 deterministic manifests
    dev_m = SPLITS_DIR / "p1_dev_manifest.tsv"
    dev_lines = ["arm\tchrom\tpos0\tstrand"]
    for i in kept_1a:
        dev_lines.append(f"1A_Psph_hsdMSR\tNC_005773.3\t{duplex_rows[i][0]}\t{duplex_rows[i][1]}")
    for i in kept_1b_dev:
        dev_lines.append(f"1B_Psph_WGA_A\tNC_005773.3\t{int(p1b_pos[i])}\t+")
    dev_m.write_text("\n".join(dev_lines) + "\n", encoding="utf-8")

    val_m = SPLITS_DIR / "p1_val_dev_manifest.tsv"
    val_lines = ["arm\tchrom\tpos0\tstrand"]
    for i in kept_1b_val:
        val_lines.append(f"1B_DC3000_WGA_A\tNC_004578.1\t{int(dc_pos[i])}\t+")
    val_m.write_text("\n".join(val_lines) + "\n", encoding="utf-8")

    # VAULT_FINAL manifest: immutable Zenodo keys & MD5s ONLY (vault files never opened!)
    z15 = next(z for z in verif["zenodo"] if z["record_id"] == "15165726")
    fmap = {f["key"]: f for f in z15["files"]}
    vault_keys = sorted(k for k in fmap if k.startswith(("BCWT", "BCWGA", "BC_SMRT", "kp_wgs", "kp_wga", "kp_SMRT")))
    vault_m = SPLITS_DIR / "p1_vault_final_manifest.tsv"
    v_lines = ["zenodo_record\tfile_key\tsize_bytes\tchecksum\tstatus"]
    for k in vault_keys:
        v_lines.append(f"15165726\t{k}\t{fmap[k]['size_bytes']}\t{fmap[k]['checksum']}\tSEALED_UNOPENED")
    vault_m.write_text("\n".join(v_lines) + "\n", encoding="utf-8")

    return {
        "masks": {"Psph": m_psph.get("NC_005773.3"), "k12": m_k12.get("NC_000913.2"), "DC3000": m_dc.get("NC_004578.1")},
        "arm_1a_Psph_CAGCN6CTC": {
            "n_raw_motifs": n_raw_motifs,
            "n_mask_pass": n_mask_pass,
            "n_cov10_duplexes": len(duplex_rows),
            "acf": acf_1a,
            "d_thin_bp": d_thin_1a,
            "d_thin_rule_satisfied": rule_ok_1a,
            "n_dev_thinned": n_1a,
            "scan_tier": scan_tier(n_1a),
            "mean_wt_frac": round(float(np.mean(ywt_1a[kept_1a])), 4),
            "mean_ydiff": round(float(np.mean(ydiff_1a[kept_1a])), 4),
            "mean_yko_diff": round(float(np.mean(yko_1a)), 4) if len(yko_1a) else None,
            "sd_ydiff": round(sd_1a, 4),
            "var_ydiff": round(sd_1a ** 2, 6),
            "n_duplexes_both_strands_called": int(n_both_1a),
            "pacbio_smrt_present_n": smrt_present,
            "pacbio_smrt_missing_frac": smrt_missing_frac,
            **mde_1a,
            "abort_rule": "N_dev < 500 OR d_thin rule unsatisfied OR MDE_80%(order1) > 0.15",
            "abort_triggered": bool(n_1a < 500 or (not rule_ok_1a) or (mde_1a_o1 is not None and mde_1a_o1 > 0.15)),
        },
        "arm_1b_audit_caller_WGA": {
            "k12_fit_unthinned_n": n_k12_fit,
            "k12_occupied_9mers": int(np.sum(cnt_9 > 0)),
            "k12_prior_mean_wga": round(prior_mean, 5),
            "baseline_9mer_r2_Psph_DEV": p1b_r2_dev,
            "baseline_9mer_r2_DC3000_VAL": p1b_r2_val,
            "acf_Psph_resid": acf_1b,
            "n_unthinned_dev": int(len(p1b_pos)),
            "d_thin_bp": d_thin_1b,
            "d_thin_rule_satisfied": rule_ok_1b,
            "n_dev_thinned": int(len(kept_1b_dev)),
            "n_val_thinned": int(len(kept_1b_val)),
            "scan_tier": scan_tier(int(len(kept_1b_dev))),
            "sd_resid_dev": round(sd_1b_dev, 5),
            "var_resid_dev": round(sd_1b_dev ** 2, 7),
            **mde_1b,
            "abort_rule": "N_dev < 500 OR d_thin rule unsatisfied OR MDE_80%(order1) > 0.05",
            "abort_triggered": bool(len(kept_1b_dev) < 500 or (not rule_ok_1b) or (mde_1b_o1 is not None and mde_1b_o1 > 0.05)),
        },
        "manifests": {
            "DEV": {"path": str(dev_m.relative_to(REPO_ROOT)), "sha256": sha256_file(dev_m)},
            "VAL_DEV": {"path": str(val_m.relative_to(REPO_ROOT)), "sha256": sha256_file(val_m)},
            "VAULT_FINAL": {"path": str(vault_m.relative_to(REPO_ROOT)), "sha256": sha256_file(vault_m)},
        },
    }


def _wig_line_in_bsub_vault(ln: str, is_bsub: bool) -> bool:
    """First-line guard helper: True iff a variableStep data line falls in a B. subtilis VAULT_FINAL block."""
    if not is_bsub or not ln or not ln[0].isdigit():
        return False
    p0 = int(ln.split("\t", 1)[0]) - 1
    return bsub_block_split(p0) == "VAULT_FINAL"


def load_wig_dense(path: Path, length: int, is_bsub: bool = False) -> np.ndarray:
    assert_not_vault_name(path.name)
    arr = np.zeros(length, dtype=np.float32)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            # FIRST-LINE VAULT_FINAL EXCLUSION GUARD (CP0 stand-in fix: Neon's loader read the whole
            # B. subtilis track, including blocks mod 5 in {3,4}, into memory before any guard ran)
            if _wig_line_in_bsub_vault(ln, is_bsub):
                continue
            if not ln or not ln[0].isdigit():
                continue
            p_s, v_s = ln.split("\t")
            p0 = int(p_s) - 1
            if 0 <= p0 < length:
                arr[p0] = float(v_s)
    return arr


def call_rendseq_3ends(
    rep: RepliconMeta, w3f: np.ndarray, w3r: np.ndarray, is_bsub: bool
) -> list[tuple[int, str, float, float]]:
    """Call sharp 3'-OH peaks and step-drop TE from Rend-seq 3f/3r tracks (vault-guarded on line 1)."""
    out: list[tuple[int, str, float, float]] = []
    n = rep.length
    for strand, arr in (("+", w3f), ("-", w3r)):
        cand = np.flatnonzero(arr >= 15.0)
        # Cluster peaks within 10 nt keeping max height
        clustered: list[int] = []
        i = 0
        while i < len(cand):
            j = i
            best = int(cand[i])
            while j + 1 < len(cand) and cand[j + 1] - cand[j] <= 10:
                j += 1
                if arr[cand[j]] > arr[best]:
                    best = int(cand[j])
            clustered.append(best)
            i = j + 1

        for p0 in clustered:
            # First-line VAULT_FINAL exclusion guard for B. subtilis blocks
            if is_bsub and bsub_block_split(p0) in ("VAULT_FINAL", "BUFFER"):
                continue
            # Window L=40: [-35, +4] relative to 3'-OH anchor p0
            s0 = p0 - 35 if strand == "+" else p0 - 4
            if s0 < 60 or s0 + 100 >= n:
                continue
            if not window_passes_mask(rep, s0, 40):
                continue
            # Local sharpness check vs flanking 100 nt background
            bg_slice = np.concatenate([arr[p0 - 55 : p0 - 5], arr[p0 + 6 : p0 + 56]])
            med = float(np.median(bg_slice)) + 1.0
            height = float(arr[p0])
            if height < 5.0 * med:
                continue
            # Upstream vs downstream 50-nt mean read-end density -> step-drop TE proxy
            if strand == "+":
                up = float(np.mean(arr[p0 - 55 : p0 - 5]))
                dn = float(np.mean(arr[p0 + 6 : p0 + 56]))
            else:
                up = float(np.mean(arr[p0 + 6 : p0 + 56]))
                dn = float(np.mean(arr[p0 - 55 : p0 - 5]))
            if up < 1.0:
                continue
            te = float(np.clip(1.0 - dn / up, 0.0, 1.0))
            out.append((p0, strand, height, te))
    out.sort(key=lambda x: x[0])
    return out


def analyze_pillar2a() -> dict[str, Any]:
    print("[CP0 P2A] Loading NC_000913.2 (E. coli) & B. subtilis 168 Rend-seq (vault-guarded)...")
    g_ec = load_nc000913_2()
    m_ec = build_bact_k50_mask(g_ec)
    rep_ec = g_ec["NC_000913.2"]

    g_bs = load_refseq_genome(DATA_DIR / "refseq/Bacillus_subtilis_168.fna.gz", DATA_DIR / "refseq/Bacillus_subtilis_168.gff.gz")
    m_bs = build_bact_k50_mask(g_bs)
    rep_bs = g_bs["NC_000964.3"]

    gdir = DATA_DIR / "geo/GSE95211_dev_val"
    ec_3f = load_wig_dense(gdir / "GSM2500131_Escherichia_coli_WT_Rend_seq_MOPS_comp_25s_frag_pooled_3f.wig.gz", rep_ec.length)
    ec_3r = load_wig_dense(gdir / "GSM2500131_Escherichia_coli_WT_Rend_seq_MOPS_comp_25s_frag_pooled_3r.wig.gz", rep_ec.length)
    bs_3f = load_wig_dense(gdir / "GSM2500127_Bacillus_subtilis_WT_Rend_seq_LB_25s_frag_pooled_3f.wig.gz", rep_bs.length, is_bsub=True)
    bs_3r = load_wig_dense(gdir / "GSM2500127_Bacillus_subtilis_WT_Rend_seq_LB_25s_frag_pooled_3r.wig.gz", rep_bs.length, is_bsub=True)

    ec_peaks = call_rendseq_3ends(rep_ec, ec_3f, ec_3r, is_bsub=False)
    bs_peaks = call_rendseq_3ends(rep_bs, bs_3f, bs_3r, is_bsub=True)

    ec_pos = np.array([x[0] for x in ec_peaks], dtype=np.int64)
    ec_te = np.array([x[3] for x in ec_peaks], dtype=np.float64)
    acf_ec = compute_spatial_acf(ec_pos, ec_te, LAGS_P2)
    d_thin_2a, rule_ok_2a = select_d_thin(acf_ec, min_lag=L_P2)
    k_ec = thin_indices_sorted(ec_pos, d_thin=d_thin_2a, chrom_len=rep_ec.length, is_circular=True)

    bs_pos = np.array([x[0] for x in bs_peaks], dtype=np.int64)
    bs_te = np.array([x[3] for x in bs_peaks], dtype=np.float64)
    k_bs = thin_indices_sorted(bs_pos, d_thin=d_thin_2a, chrom_len=rep_bs.length, is_circular=True)

    sd_ec = float(np.std(ec_te[k_ec], ddof=1)) if len(k_ec) > 1 else 0.0
    mde_2a = mde_pair(len(k_ec), sd_ec, 40, 780)

    # Row-level DEV cache (E. coli only; VAL_DEV B. subtilis rows are not cached or used in CP0 nulls)
    def _win_3p(rep: RepliconMeta, p0: int, strand: str) -> str:
        return rep.seq[p0 - 35 : p0 + 5] if strand == "+" else revcomp(rep.seq[p0 - 4 : p0 + 36])

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_2a.npz",
        pos=ec_pos,
        strand=np.array([x[1] for x in ec_peaks]),
        y=ec_te,
        win=np.array([_win_3p(rep_ec, x[0], x[1]) for x in ec_peaks]),
        strata=assign_strata(rep_ec, ec_pos),
        kept=k_ec,
        chrom_len=rep_ec.length,
    )
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_2a_val.npz",
        pos=bs_pos,
        strand=np.array([x[1] for x in bs_peaks]),
        y=bs_te,
        win=np.array([_win_3p(rep_bs, x[0], x[1]) for x in bs_peaks]),
        strata=assign_strata(rep_bs, bs_pos),
        kept=k_bs,
        chrom_len=rep_bs.length,
    )

    dev_m = SPLITS_DIR / "p2a_dev_manifest.tsv"
    dev_m.write_text(
        "chrom\tpos0\tstrand\theight\tte\n" + "\n".join(f"NC_000913.2\t{ec_peaks[i][0]}\t{ec_peaks[i][1]}\t{ec_peaks[i][2]:.1f}\t{ec_peaks[i][3]:.4f}" for i in k_ec) + "\n",
        encoding="utf-8",
    )
    val_m = SPLITS_DIR / "p2a_val_dev_manifest.tsv"
    val_m.write_text(
        "chrom\tpos0\tstrand\theight\tte\n" + "\n".join(f"NC_000964.3\t{bs_peaks[i][0]}\t{bs_peaks[i][1]}\t{bs_peaks[i][2]:.1f}\t{bs_peaks[i][3]:.4f}" for i in k_bs) + "\n",
        encoding="utf-8",
    )
    vault_m = SPLITS_DIR / "p2a_vault_final_manifest.tsv"
    vault_m.write_text(
        "geo_series\tgsm\torganism\tstatus\n"
        "GSE95211\tGSM2971251\tCaulobacter vibrioides\tSEALED_UNEXTRACTED\n"
        "GSE95211\tGSM2971249\tVibrio natriegens\tSEALED_UNEXTRACTED\n",
        encoding="utf-8",
    )

    return {
        "masks": {"NC_000913.2": m_ec.get("NC_000913.2"), "NC_000964.3": m_bs.get("NC_000964.3")},
        "n_ec_peaks_masked": len(ec_peaks),
        "n_bs_nonvault_peaks_masked": len(bs_peaks),
        "acf_ec_te": acf_ec,
        "d_thin_bp": d_thin_2a,
        "d_thin_rule_satisfied": rule_ok_2a,
        "n_dev_thinned": int(len(k_ec)),
        "n_val_nonvault_thinned": int(len(k_bs)),
        "scan_tier": scan_tier(int(len(k_ec))),
        "sd_te_dev": round(sd_ec, 4),
        "var_te_dev": round(sd_ec ** 2, 6),
        **mde_2a,
        "abort_rule": "N_dev < 500 OR d_thin rule unsatisfied (no MDE cutoff pre-registered for Sub-gates 3A/3C)",
        "abort_triggered": bool(len(k_ec) < 500 or (not rule_ok_2a)),
        "manifests": {
            "DEV": {"path": str(dev_m.relative_to(REPO_ROOT)), "sha256": sha256_file(dev_m)},
            "VAL_DEV": {"path": str(val_m.relative_to(REPO_ROOT)), "sha256": sha256_file(val_m)},
            "VAULT_FINAL": {"path": str(vault_m.relative_to(REPO_ROOT)), "sha256": sha256_file(vault_m)},
        },
    }


def _bedgraph_line_in_bsub_vault(ln: str) -> bool:
    """First-line guard helper: True iff a bedGraph record overlaps a B. subtilis VAULT_FINAL block."""
    parts = ln.split("\t", 3)
    if len(parts) < 3 or not parts[1].isdigit() or not parts[2].isdigit():
        return False
    return bsub_interval_touches_vault(int(parts[1]), int(parts[2]))


def load_bedgraph_signed(path: Path, length: int) -> tuple[np.ndarray, np.ndarray]:
    """Load signed B. subtilis bedGraph into (+ dense, - dense) non-negative arrays (vault blocks never read)."""
    assert_not_vault_name(path.name)
    pos_a = np.zeros(length, dtype=np.float32)
    neg_a = np.zeros(length, dtype=np.float32)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            # FIRST-LINE VAULT_FINAL EXCLUSION GUARD (CP0 stand-in fix: Neon's loader had none and read
            # GSE154522 coverage in blocks mod 5 in {3,4} into memory)
            if _bedgraph_line_in_bsub_vault(ln):
                continue
            if not ln or ln.startswith(("track", "browser", "#")):
                continue
            parts = ln.split("\t")
            if len(parts) < 4:
                continue
            s0, e0, v = int(parts[1]), int(parts[2]), float(parts[3])
            if v > 0:
                pos_a[s0:e0] = v
            elif v < 0:
                neg_a[s0:e0] = -v
    return pos_a, neg_a


def analyze_pillar2b() -> dict[str, Any]:
    print("[CP0 P2B] Loading GSE154522 WT/dA coverage+peaks & GSE67058 table (vault-guarded on line 1)...")
    g_bs = load_refseq_genome(DATA_DIR / "refseq/Bacillus_subtilis_168.fna.gz", DATA_DIR / "refseq/Bacillus_subtilis_168.gff.gz")
    build_bact_k50_mask(g_bs)
    rep_bs = g_bs["NC_000964.3"]
    n = rep_bs.length
    bdir = DATA_DIR / "geo/GSE154522"

    wt1_p, wt1_m = load_bedgraph_signed(bdir / "GSM4672499_WT_1_final_coverage.bedgraph.gz", n)
    wt2_p, wt2_m = load_bedgraph_signed(bdir / "GSM4672503_WT_2_final_coverage.bedgraph.gz", n)
    da1_p, da1_m = load_bedgraph_signed(bdir / "GSM4672500_dA_1_final_coverage.bedgraph.gz", n)
    da2_p, da2_m = load_bedgraph_signed(bdir / "GSM4672504_dA_2_final_coverage.bedgraph.gz", n)
    wt_p, wt_m = 0.5 * (wt1_p + wt2_p), 0.5 * (wt1_m + wt2_m)
    da_p, da_m = 0.5 * (da1_p + da2_p), 0.5 * (da1_m + da2_m)

    # Load called WT peaks from both replicates with FIRST-LINE VAULT GUARD
    def load_peaks(path: Path) -> list[tuple[int, str, float]]:
        pts = []
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for ln in fh:
                if not ln or ln.startswith(("track", "#")):
                    continue
                parts = ln.split("\t")
                if len(parts) < 4:
                    continue
                p0 = int(parts[1])
                # FIRST-LINE VAULT_FINAL EXCLUSION GUARD
                if bsub_block_split(p0) in ("VAULT_FINAL", "BUFFER"):
                    continue
                v = float(parts[3])
                pts.append((p0, "+" if v >= 0 else "-", abs(v)))
        return pts

    pk1 = load_peaks(bdir / "GSM4672499_WT_1_final_peaks.bedgraph.gz")
    pk2 = load_peaks(bdir / "GSM4672503_WT_2_final_peaks.bedgraph.gz")
    # Keep peaks observed within +/- 3 nt in both WT replicates (deduplicated)
    pk2_set = {(p + d, s) for p, s, _ in pk2 for d in range(-3, 4)}
    dev_rows: list[tuple[int, str, float, float, float]] = []
    val_rows: list[tuple[int, str, float, float, float]] = []
    for p0, strand, _ in pk1:
        # FIRST-LINE VAULT GUARD
        split = bsub_block_split(p0)
        if split in ("VAULT_FINAL", "BUFFER"):
            continue
        if (p0, strand) not in pk2_set:
            continue
        s0 = p0 - 35 if strand == "+" else p0 - 4
        if s0 < 40 or s0 + 80 >= n or not window_passes_mask(rep_bs, s0, 40):
            continue
        c_wt = wt_p if strand == "+" else wt_m
        c_da = da_p if strand == "+" else da_m
        if strand == "+":
            up_wt, dn_wt = float(np.mean(c_wt[p0 - 30 : p0 - 5])), float(np.mean(c_wt[p0 + 5 : p0 + 30]))
            up_da, dn_da = float(np.mean(c_da[p0 - 30 : p0 - 5])), float(np.mean(c_da[p0 + 5 : p0 + 30]))
        else:
            up_wt, dn_wt = float(np.mean(c_wt[p0 + 5 : p0 + 30])), float(np.mean(c_wt[p0 - 30 : p0 - 5]))
            up_da, dn_da = float(np.mean(c_da[p0 + 5 : p0 + 30])), float(np.mean(c_da[p0 - 30 : p0 - 5]))
        if up_wt < 10.0 or up_da < 10.0:
            continue
        te_wt = float(np.clip(1.0 - dn_wt / up_wt, 0.0, 1.0))
        te_da = float(np.clip(1.0 - dn_da / up_da, 0.0, 1.0))
        dte = te_wt - te_da
        rec = (p0, strand, te_wt, te_da, dte)
        if split == "DEV":
            dev_rows.append(rec)
        else:
            val_rows.append(rec)

    dev_rows.sort(key=lambda x: x[0])
    val_rows.sort(key=lambda x: x[0])
    pos_d = np.array([x[0] for x in dev_rows], dtype=np.int64)
    dte_d = np.array([x[4] for x in dev_rows], dtype=np.float64)
    acf_2b = compute_spatial_acf(pos_d, dte_d, LAGS_P2)
    d_thin_2b, rule_ok_2b = select_d_thin(acf_2b, min_lag=L_P2)
    kd = thin_indices_sorted(pos_d, d_thin=d_thin_2b, chrom_len=n, is_circular=True)
    pos_v = np.array([x[0] for x in val_rows], dtype=np.int64)
    kv = thin_indices_sorted(pos_v, d_thin=d_thin_2b, chrom_len=n, is_circular=True)

    sd_dte = float(np.std(dte_d[kd], ddof=1)) if len(kd) > 1 else 0.0
    # Excludes U-tract -8..0 -> 31 remaining offsets in [-35,+4]
    mde_2b = mde_pair(len(kd), sd_dte, 31, 465)
    mde_o1 = mde_2b["mde_80_order1"]
    sd_dte_unthinned = float(np.std(dte_d, ddof=1)) if len(dte_d) > 1 else 0.0
    mde_2b_unthinned = mde_pair(len(dte_d), sd_dte_unthinned, 31, 465)

    # Row-level DEV cache for the CP0 MFE + U-tract baseline (pilot/cp0_baselines.py)
    def _win_3p_bs(p0: int, strand: str) -> str:
        return rep_bs.seq[p0 - 35 : p0 + 5] if strand == "+" else revcomp(rep_bs.seq[p0 - 4 : p0 + 36])

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE_DIR / "cp0_rows_2b.npz",
        pos=pos_d,
        y=dte_d,
        win=np.array([_win_3p_bs(r[0], r[1]) for r in dev_rows]),
        kept=kd,
        chrom_len=n,
    )

    # Sanity check against published GSE67058_terminators.txt.gz (non-vault blocks ONLY!)
    g67_map: dict[tuple[int, str], float] = {}
    n_g67_nonvault = 0
    with gzip.open(DATA_DIR / "geo/GSE67058_terminators.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        next(fh)
        for ln in fh:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 6 or not parts[0].isdigit():
                continue
            p0 = int(parts[0]) - 1
            # FIRST-LINE VAULT GUARD
            if bsub_block_split(p0) in ("VAULT_FINAL", "BUFFER"):
                continue
            n_g67_nonvault += 1
            try:
                g67_map[(p0, parts[1].strip())] = float(parts[5]) / 100.0
            except ValueError:
                pass
    matched_x, matched_y = [], []
    for p0, st, _, _, dte in dev_rows + val_rows:
        for d in range(-5, 6):
            if (p0 + d, st) in g67_map:
                matched_x.append(dte)
                matched_y.append(g67_map[(p0 + d, st)])
                break
    r_g67 = round(float(pearsonr(matched_x, matched_y)[0]), 4) if len(matched_x) >= 10 else None

    dev_m = SPLITS_DIR / "p2b_dev_manifest.tsv"
    dev_m.write_text(
        "chrom\tpos0\tstrand\tte_wt\tte_da\tdte_nusa\n" + "\n".join(f"NC_000964.3\t{dev_rows[i][0]}\t{dev_rows[i][1]}\t{dev_rows[i][2]:.4f}\t{dev_rows[i][3]:.4f}\t{dev_rows[i][4]:.4f}" for i in kd) + "\n",
        encoding="utf-8",
    )
    val_m = SPLITS_DIR / "p2b_val_dev_manifest.tsv"
    val_m.write_text(
        "chrom\tpos0\tstrand\tte_wt\tte_da\tdte_nusa\n" + "\n".join(f"NC_000964.3\t{val_rows[i][0]}\t{val_rows[i][1]}\t{val_rows[i][2]:.4f}\t{val_rows[i][3]:.4f}\t{val_rows[i][4]:.4f}" for i in kv) + "\n",
        encoding="utf-8",
    )
    vault_m = SPLITS_DIR / "p2b_vault_final_manifest.tsv"
    vault_m.write_text(
        "chrom\tblock_size\tboundary_buffer\tvault_mod5\tdatasets\tstatus\n"
        "NC_000964.3\t100000\t5000\t3,4\tGSE154522,GSE67058,GSE95211_Bsub\tSEALED_BY_FIRST_LINE_GUARD\n",
        encoding="utf-8",
    )

    return {
        "n_dev_pre_thin": len(dev_rows),
        "n_val_pre_thin": len(val_rows),
        "acf_dte_dev": acf_2b,
        "d_thin_bp": d_thin_2b,
        "d_thin_rule_satisfied": rule_ok_2b,
        "n_dev_thinned": int(len(kd)),
        "n_val_thinned": int(len(kv)),
        "scan_tier": scan_tier(int(len(kd))),
        "sd_dte_dev": round(sd_dte, 4),
        "var_dte_dev": round(sd_dte ** 2, 6),
        **mde_2b,
        "unthinned_reference": {"n": int(len(dte_d)), "sd": round(sd_dte_unthinned, 4), **mde_2b_unthinned},
        "abort_rule": "N_dev < 500 OR d_thin rule unsatisfied OR MDE_80%(order1) > 0.20",
        "abort_triggered": bool(len(kd) < 500 or (not rule_ok_2b) or (mde_o1 is not None and mde_o1 > 0.20)),
        "gse67058_nonvault_n": n_g67_nonvault,
        "gse67058_matched_n": len(matched_x),
        "gse67058_dte_pearson_r": r_g67,
        "manifests": {
            "DEV": {"path": str(dev_m.relative_to(REPO_ROOT)), "sha256": sha256_file(dev_m)},
            "VAL_DEV": {"path": str(val_m.relative_to(REPO_ROOT)), "sha256": sha256_file(val_m)},
            "VAULT_FINAL": {"path": str(vault_m.relative_to(REPO_ROOT)), "sha256": sha256_file(vault_m)},
        },
    }


def write_outputs(rep: dict[str, Any]) -> None:
    # Write splits/SHA256SUMS.txt
    sha_lines = []
    for pkey in ("pillar1", "pillar2a", "pillar2b"):
        for skey in ("DEV", "VAL_DEV", "VAULT_FINAL"):
            m = rep[pkey]["manifests"][skey]
            sha_lines.append(f"{m['sha256']}  {m['path']}")
    (SPLITS_DIR / "SHA256SUMS.txt").write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    (RESULTS_DIR / "cp0_splits_and_power.json").write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")

    p1a = rep["pillar1"]["arm_1a_Psph_CAGCN6CTC"]
    p1b = rep["pillar1"]["arm_1b_audit_caller_WGA"]
    p2a = rep["pillar2a"]
    p2b = rep["pillar2b"]
    md = [
        "# CP0 ACF Thinning, Post-Filter Power (`MDE_80%`) & Locked Split Manifests",
        "",
        f"- **Generated (UTC):** `{rep['generated_utc']}` | **Elapsed:** `{rep['elapsed_sec']}s`",
        "",
        "## 1. Post-Filter Sample Size, Empirical ACF (`d_thin`), Variance & `MDE_80%`",
        "",
        "| Arm | `d_thin` (bp) | ACF rule met? | Post-Filter `N_dev` | `N_val` | Scan Tier | Empirical SD | `MDE_80%` o1 | `MDE_80%` o2 | o1 / o2 pre-fix formula | CP0 Abort? |",
        "|---|---:|---|---:|---:|---|---:|---:|---:|---|---|",
        f"| **1A** (`Psph` `CAGCN6CTC` duplexes, `y_diff`) | {p1a['d_thin_bp']} | `{p1a['d_thin_rule_satisfied']}` | {p1a['n_dev_thinned']} | — | `{p1a['scan_tier']}` | {p1a['sd_ydiff']} | {p1a['mde_80_order1']} | {p1a['mde_80_order2']} | {p1a['mde_80_order1_pre_fix']} / {p1a['mde_80_order2_pre_fix']} | `{p1a['abort_triggered']}` |",
        f"| **1B** (`audit-caller` WGA 9-mer resids) | {p1b['d_thin_bp']} | `{p1b['d_thin_rule_satisfied']}` | {p1b['n_dev_thinned']} | {p1b['n_val_thinned']} | `{p1b['scan_tier']}` | {p1b['sd_resid_dev']} | {p1b['mde_80_order1']} | {p1b['mde_80_order2']} | {p1b['mde_80_order1_pre_fix']} / {p1b['mde_80_order2_pre_fix']} | `{p1b['abort_triggered']}` |",
        f"| **2A** (`GSE95211` `Rend-seq` TE, raw) | {p2a['d_thin_bp']} | `{p2a['d_thin_rule_satisfied']}` | {p2a['n_dev_thinned']} | {p2a['n_val_nonvault_thinned']} | `{p2a['scan_tier']}` | {p2a['sd_te_dev']} | {p2a['mde_80_order1']} | {p2a['mde_80_order2']} | {p2a['mde_80_order1_pre_fix']} / {p2a['mde_80_order2_pre_fix']} | `{p2a['abort_triggered']}` |",
        f"| **2B** (`GSE154522` `ΔTE_NusA`) | {p2b['d_thin_bp']} | `{p2b['d_thin_rule_satisfied']}` | {p2b['n_dev_thinned']} | {p2b['n_val_thinned']} | `{p2b['scan_tier']}` | {p2b['sd_dte_dev']} | {p2b['mde_80_order1']} | {p2b['mde_80_order2']} | {p2b['mde_80_order1_pre_fix']} / {p2b['mde_80_order2_pre_fix']} | `{p2b['abort_triggered']}` |",
        "",
        "`ACF rule met?` = some lag `d >= L` in the grid has `|ACF(d)| < 0.05`; if `False`, `d_thin` is the largest grid lag and the arm aborts. "
        "`MDE_80%` is analytical (noncentral chi-square, Bonferroni over the arm's test count, uniform base composition); the pre-fix column is Neon's formula, kept for comparison. "
        "Arm 2A MDE here uses the raw TE SD; the baseline-residual MDE for Sub-gate 3C is in `results/cp0_baselines.json`.",
        "",
        "### ACF estimates (value, pairs, approx. SE = 1/sqrt(pairs))",
        "",
        "| Arm | " + " | ".join(f"lag {k}" for k in p1a["acf"]) + " |",
        "|---|" + "---:|" * len(p1a["acf"]),
        "| 1A | " + " | ".join(f"{v['acf']} ({v['n_pairs']}, ±{v['se_approx']})" for v in p1a["acf"].values()) + " |",
        "",
        "| Arm | " + " | ".join(f"lag {k}" for k in p1b["acf_Psph_resid"]) + " |",
        "|---|" + "---:|" * len(p1b["acf_Psph_resid"]),
        "| 1B | " + " | ".join(f"{v['acf']} ({v['n_pairs']}, ±{v['se_approx']})" for v in p1b["acf_Psph_resid"].values()) + " |",
        "",
        "| Arm | " + " | ".join(f"lag {k}" for k in p2a["acf_ec_te"]) + " |",
        "|---|" + "---:|" * len(p2a["acf_ec_te"]),
        "| 2A | " + " | ".join(f"{v['acf']} ({v['n_pairs']}, ±{v['se_approx']})" for v in p2a["acf_ec_te"].values()) + " |",
        "| 2B | " + " | ".join(f"{v['acf']} ({v['n_pairs']}, ±{v['se_approx']})" for v in p2b["acf_dte_dev"].values()) + " |",
        "",
        "## 2. Key `CP0` Diagnostic Checks (Steers 5, 6, 14, 15)",
        "",
        f"- **Arm 1A PacBio `_SMRT.gff` missingness on `Psph` `CAGCN6CTC` duplexes:** `{p1a['pacbio_smrt_present_n']}/{p1a['n_dev_thinned']}` present (**missingness = `{p1a['pacbio_smrt_missing_frac']}`**); mean WT frac=`{p1a['mean_wt_frac']}`, mean `y_diff`=`{p1a['mean_ydiff']}`, mean `y_ko`=`{p1a['mean_yko_diff']}`; duplexes with both strands called: `{p1a['n_duplexes_both_strands_called']}/{p1a['n_cov10_duplexes']}`.",
        f"- **Arm 2B `d_thin` rule:** satisfied=`{p2b['d_thin_rule_satisfied']}`; unthinned reference `N={p2b['unthinned_reference']['n']}`, `MDE_80%` o1=`{p2b['unthinned_reference']['mde_80_order1']}` (not a licensed design: the pre-registered thinning rule has no solution).",
        f"- **Arm 1B out-of-strain 9-mer baseline (`k12` fit on `{p1b['k12_fit_unthinned_n']}` unthinned A-sites, `{p1b['k12_occupied_9mers']}/65536` cells):** out-of-strain $R^2$ on `Psph` WGA = **`{p1b['baseline_9mer_r2_Psph_DEV']}`**, on `DC3000` WGA = **`{p1b['baseline_9mer_r2_DC3000_VAL']}`**.",
        f"- **Arm 2B `GSE154522` `ΔTE_NusA` vs published `GSE67058_terminators.txt.gz` (`Δ%T`) sanity check (non-vault blocks only):** matched `n={p2b['gse67058_matched_n']}`, Pearson $r$ = **`{p2b['gse67058_dte_pearson_r']}`**.",
        "",
        "## 3. SHA256 Split Manifests (`splits/SHA256SUMS.txt`)",
        "",
    ]
    for ln in sha_lines:
        md.append(f"- `{ln}`")
    md.append("")
    (RESULTS_DIR / "cp0_splits_and_power.md").write_text("\n".join(md), encoding="utf-8")


def main() -> None:
    t0 = time.monotonic()
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    verif = json.loads(VERIF_JSON.read_text(encoding="utf-8"))

    p1 = analyze_pillar1(verif)
    p2a = analyze_pillar2a()
    p2b = analyze_pillar2b()

    rep = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "elapsed_sec": round(time.monotonic() - t0, 2),
        "pillar1": p1,
        "pillar2a": p2a,
        "pillar2b": p2b,
    }
    write_outputs(rep)
    print(f"[CP0] Splits & power finished in {rep['elapsed_sec']}s -> results/cp0_splits_and_power.{{json,md}}")


if __name__ == "__main__":
    main()
