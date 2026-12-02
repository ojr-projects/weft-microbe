#!/usr/bin/env python3
"""Stage-1 bacterial preprocessing utilities for WEFT-Microbe (CP0 / CP1).

Implements:
  - First-line VAULT_FINAL guards (species, Zenodo file prefixes, B. subtilis blocks)
  - RefSeq FASTA + GFF loader (CDS frame, repeat intervals, dnaA/parA oriC coordinates)
  - bact_k50_mask: exact 50-mer self-uniqueness across all replicons & both strands
    plus RefSeq GFF repeat exclusion (rRNA, tRNA, tmRNA, mobile_element, repeat_region,
    and CDS/pseudogene annotated with transposase/IS family product terms; Steer 10)
  - Deterministic replichore assignment for circular, linear (S. coelicolor),
    multi-chromosome, and plasmid replicons (Steer 10)
  - Duplex palindrome collapse (Steer 2) and deterministic spatial thinning (Steer 14)
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

# First-line vault exclusion constants (SPLIT_PROTOCOL.md)
VAULT_SPECIES_TOKENS = (
    "BCWT",
    "BCWGA",
    "BC_SMRT",
    "kp_wgs",
    "kp_wga",
    "kp_SMRT",
    "GSM2971249",
    "GSM2971251",
    "Caulobacter",
    "Vibrio_natriegens",
)
BSUB_BLOCK_SIZE = 100_000
BSUB_BOUNDARY_BUF = 5_000
BSUB_VAULT_MODS = (3, 4)

_COMP_TABLE = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
_BASE_LUT = np.full(256, 4, dtype=np.uint8)
_BASE_LUT[ord("A")] = 0
_BASE_LUT[ord("a")] = 0
_BASE_LUT[ord("C")] = 1
_BASE_LUT[ord("c")] = 1
_BASE_LUT[ord("G")] = 2
_BASE_LUT[ord("g")] = 2
_BASE_LUT[ord("T")] = 3
_BASE_LUT[ord("t")] = 3

_REPEAT_TYPES = {"rRNA", "tRNA", "tmRNA", "mobile_element", "repeat_region"}
_TRANSPOSASE_RE = re.compile(r"(transposase|\bis\d+\b|insertion sequence|integrase|resolvase)", re.IGNORECASE)


def assert_not_vault_name(name: str) -> None:
    """First-line vault exclusion guard for filenames / species identifiers."""
    for tok in VAULT_SPECIES_TOKENS:
        if tok in name:
            raise RuntimeError(f"VAULT_FINAL guard triggered on '{name}'")


def bsub_block_split(pos0: int) -> str:
    """Return 'BUFFER', 'DEV', 'VAL_DEV', or 'VAULT_FINAL' for 0-based B. subtilis pos."""
    in_blk = pos0 % BSUB_BLOCK_SIZE
    if in_blk < BSUB_BOUNDARY_BUF or in_blk >= (BSUB_BLOCK_SIZE - BSUB_BOUNDARY_BUF):
        return "BUFFER"
    mod = (pos0 // BSUB_BLOCK_SIZE) % 5
    if mod in BSUB_VAULT_MODS:
        return "VAULT_FINAL"
    if mod in (0, 1):
        return "DEV"
    return "VAL_DEV"


def bsub_interval_touches_vault(s0: int, e0: int) -> bool:
    """True iff half-open 0-based interval [s0, e0) overlaps any non-buffer VAULT_FINAL block span.

    Used as the first-line guard in B. subtilis track parsers (wig / bedGraph), where one record can
    describe an interval rather than a single position (CP0 stand-in addition).
    """
    if e0 <= s0:
        return False
    for blk in range(s0 // BSUB_BLOCK_SIZE, (e0 - 1) // BSUB_BLOCK_SIZE + 1):
        if blk % 5 not in BSUB_VAULT_MODS:
            continue
        v_lo = blk * BSUB_BLOCK_SIZE + BSUB_BOUNDARY_BUF
        v_hi = blk * BSUB_BLOCK_SIZE + BSUB_BLOCK_SIZE - BSUB_BOUNDARY_BUF
        if s0 < v_hi and e0 > v_lo:
            return True
    return False


def revcomp(seq: str) -> str:
    return seq.translate(_COMP_TABLE)[::-1]


@dataclass
class RepliconMeta:
    name: str
    seq: str
    length: int
    is_linear: bool
    ori_pos: int | None
    cds_frame: np.ndarray  # int8: 0, 1, 2 (codon frame), 3 (intergenic)
    gff_repeat_mask: np.ndarray  # bool: True = masked repeat
    k50_unique_start: np.ndarray | None = None  # bool[len - 49]: True = 50-mer unique on both strands


def load_fasta_gz(path: Path) -> dict[str, str]:
    assert_not_vault_name(path.name)
    seqs: dict[str, list[str]] = {}
    cur: str | None = None
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(ln.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def load_refseq_genome(fna_path: Path, gff_path: Path, linear_replicons: set[str] | None = None) -> dict[str, RepliconMeta]:
    assert_not_vault_name(fna_path.name)
    assert_not_vault_name(gff_path.name)
    linear_set = linear_replicons or set()
    seqs = load_fasta_gz(fna_path)
    meta: dict[str, RepliconMeta] = {}
    for name, seq in seqs.items():
        n = len(seq)
        meta[name] = RepliconMeta(
            name=name,
            seq=seq,
            length=n,
            is_linear=(name in linear_set),
            ori_pos=None,
            cds_frame=np.full(n, 3, dtype=np.int8),
            gff_repeat_mask=np.zeros(n, dtype=bool),
        )

    opener = gzip.open if gff_path.suffix == ".gz" else open
    with opener(gff_path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _, ftype, start_s, end_s, _, strand, phase_s, attrs = parts
            if seqid not in meta:
                continue
            rep = meta[seqid]
            s0 = max(0, int(start_s) - 1)
            e0 = min(rep.length, int(end_s))
            if e0 <= s0:
                continue

            if ftype in _REPEAT_TYPES:
                rep.gff_repeat_mask[s0:e0] = True
            elif ftype in ("CDS", "pseudogene"):
                if _TRANSPOSASE_RE.search(attrs):
                    rep.gff_repeat_mask[s0:e0] = True
                if ftype == "CDS":
                    if rep.ori_pos is None and ("gene=dnaA" in attrs or "Name=dnaA" in attrs):
                        rep.ori_pos = (s0 + e0) // 2
                    phase = int(phase_s) if phase_s in ("0", "1", "2") else 0
                    idx = np.arange(e0 - s0, dtype=np.int32)
                    if strand == "+":
                        frames = ((idx - phase) % 3).astype(np.int8)
                    else:
                        frames = (((e0 - s0 - 1 - idx) - phase) % 3).astype(np.int8)
                    # Only fill intergenic slots (first CDS wins on rare overlaps)
                    sl = rep.cds_frame[s0:e0]
                    sl[sl == 3] = frames[sl == 3]

    # Fallback oriC for secondary chromosomes if dnaA absent
    for rep in meta.values():
        if rep.ori_pos is None and rep.length >= 500_000:
            rep.ori_pos = 0
    return meta


def _kmer50_pairs(seq: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact 100-bit (hi64, lo64) encoding + valid mask for every 50-mer in seq."""
    arr = _BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    n = len(arr)
    if n < 50:
        empty = np.empty(0, dtype=np.uint64)
        return empty, empty, np.empty(0, dtype=bool)
    # Valid 50-mers have no non-ACGT bases
    bad = (arr == 4).astype(np.int32)
    cs = np.empty(n + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(bad, out=cs[1:])
    valid = (cs[50:] - cs[:-50]) == 0
    clean = np.where(arr < 4, arr, 0).astype(np.uint64)

    # First 25 bases -> hi (50 bits), next 25 bases -> lo (50 bits)
    m = n - 49
    hi = np.zeros(m, dtype=np.uint64)
    lo = np.zeros(m, dtype=np.uint64)
    for k in range(25):
        hi = (hi << np.uint64(2)) | clean[k : k + m]
        lo = (lo << np.uint64(2)) | clean[k + 25 : k + 25 + m]
    return hi, lo, valid


def build_bact_k50_mask(genome: dict[str, RepliconMeta]) -> dict[str, dict[str, float]]:
    """Compute exact 50-mer self-uniqueness across ALL replicons and BOTH strands."""
    dt = np.dtype([("hi", np.uint64), ("lo", np.uint64)])
    chunks: list[np.ndarray] = []
    per_rep: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    for name, rep in genome.items():
        hi_f, lo_f, val_f = _kmer50_pairs(rep.seq)
        rc_seq = revcomp(rep.seq)
        hi_r, lo_r, val_r = _kmer50_pairs(rc_seq)
        # Canonical 50-mer = min(fwd, rc) at each genomic position? Wait: counting BOTH fwd and rc
        # directly across the whole genome means any palindrome occurs twice (once fwd, once rc),
        # so instead count canonical (min(fwd, rc)) once per genomic locus!
        # Map rc index back to forward 50-mer start: rc_idx = (L - 50) - fwd_idx
        hi_r_al = hi_r[::-1]
        lo_r_al = lo_r[::-1]
        use_f = (hi_f < hi_r_al) | ((hi_f == hi_r_al) & (lo_f <= lo_r_al))
        c_hi = np.where(use_f, hi_f, hi_r_al)
        c_lo = np.where(use_f, lo_f, lo_r_al)
        pairs = np.empty(len(c_hi), dtype=dt)
        pairs["hi"] = c_hi
        pairs["lo"] = c_lo
        per_rep[name] = (pairs, val_f)
        if np.any(val_f):
            chunks.append(pairs[val_f])

    if not chunks:
        return {}
    all_valid = np.concatenate(chunks)
    uniq_vals, counts = np.unique(all_valid, return_counts=True)
    dup_vals = uniq_vals[counts > 1]

    stats: dict[str, dict[str, float]] = {}
    for name, rep in genome.items():
        pairs, val_f = per_rep[name]
        if len(pairs) == 0:
            rep.k50_unique_start = np.empty(0, dtype=bool)
            continue
        is_dup = np.isin(pairs, dup_vals) if len(dup_vals) > 0 else np.zeros(len(pairs), dtype=bool)
        rep.k50_unique_start = val_f & (~is_dup)
        stats[name] = {
            "length": rep.length,
            "frac_k50_unique": round(float(np.mean(rep.k50_unique_start)), 4),
            "frac_gff_repeat": round(float(np.mean(rep.gff_repeat_mask)), 4),
        }
    return stats


def window_passes_mask(rep: RepliconMeta, start0: int, length: int, legacy: bool = False) -> bool:
    """True iff window [start0, start0+length) has no GFF repeats and EVERY 50-mer overlapping it is
    valid (ACGT only) and unique across the genome + reverse complement (BLUEPRINT section 2A.4).

    CP0 stand-in fix: Neon's version checked a single 50-mer for windows shorter than 50 bp (all
    deployed windows are 31-41 bp) and only fully contained 50-mers otherwise, which is weaker than the
    pre-registered rule. legacy=True reproduces it for the before/after count in cp0_verify_prep.py.
    """
    end0 = start0 + length
    if start0 < 0 or end0 > rep.length:
        return False
    if np.any(rep.gff_repeat_mask[start0:end0]):
        return False
    if rep.k50_unique_start is None:
        return True
    n50 = len(rep.k50_unique_start)
    if legacy:
        k_lo = max(0, start0 - (50 - min(length, 50)))
        k_hi = min(n50, max(k_lo + 1, end0 - 49))
        return not (k_lo < n50 and not np.all(rep.k50_unique_start[k_lo:k_hi]))
    # 50-mers overlapping [start0, end0) start in [start0 - 49, end0 - 1], clipped to existing starts
    k_lo = max(0, start0 - 49)
    k_hi = min(n50, end0)
    if k_hi <= k_lo:
        return False
    return bool(np.all(rep.k50_unique_start[k_lo:k_hi]))


def assign_replichore(rep: RepliconMeta, pos0: int) -> int:
    """Deterministic replichore bin (0 or 1) for circular, linear, multi-chr, and plasmid replicons."""
    if rep.length < 500_000:
        return 0
    ori = rep.ori_pos if rep.ori_pos is not None else 0
    if rep.is_linear:
        return 0 if pos0 < ori else 1
    dist_fwd = (pos0 - ori) % rep.length
    return 0 if dist_fwd < (rep.length // 2) else 1


def local_gc_fraction(seq: str, center0: int, half_win: int = 100) -> float:
    lo = max(0, center0 - half_win)
    hi = min(len(seq), center0 + half_win)
    sub = seq[lo:hi]
    if not sub:
        return 0.5
    gc = sub.count("G") + sub.count("C")
    return gc / len(sub)


def assign_strata(rep: RepliconMeta, centers0: np.ndarray) -> np.ndarray:
    """Assign (CDS_frame in {0,1,2,3} x local_GC_tertile in {0,1,2} x replichore in {0,1}) -> 0..23."""
    n = len(centers0)
    if n == 0:
        return np.empty(0, dtype=np.int32)
    gcs = np.array([local_gc_fraction(rep.seq, int(c)) for c in centers0], dtype=np.float64)
    q1, q2 = np.quantile(gcs, [1.0 / 3.0, 2.0 / 3.0])
    gc_bin = np.where(gcs <= q1, 0, np.where(gcs <= q2, 1, 2)).astype(np.int32)
    cds = rep.cds_frame[centers0].astype(np.int32)
    repl = np.array([assign_replichore(rep, int(c)) for c in centers0], dtype=np.int32)
    return (cds * 6 + gc_bin * 2 + repl).astype(np.int32)


def thin_indices_sorted(positions: np.ndarray, d_thin: int, chrom_len: int | None = None, is_circular: bool = True) -> np.ndarray:
    """Greedy deterministic spatial thinning on sorted 0-based positions."""
    order = np.argsort(positions, kind="mergesort")
    kept: list[int] = []
    last_pos = -10**12
    first_pos: int | None = None
    for idx in order:
        p = int(positions[idx])
        if p - last_pos >= d_thin:
            kept.append(int(idx))
            last_pos = p
            if first_pos is None:
                first_pos = p
    # Circular wrap-around guard
    if is_circular and chrom_len is not None and len(kept) > 1 and first_pos is not None:
        while len(kept) > 1 and (chrom_len - int(positions[kept[-1]]) + first_pos) < d_thin:
            kept.pop()
    return np.array(kept, dtype=np.int64)


def collapse_palindromic_duplexes(
    pos_plus: dict[int, tuple[float, float]],
    pos_minus: dict[int, tuple[float, float]],
    motif_offset_delta: int,
) -> list[tuple[int, float, float]]:
    """Collapse palindromic duplex calls (+ strand at p, - strand at p + motif_offset_delta) into 1 row per duplex.

    Inputs map 0-based genomic position -> (value, coverage_weight).
    Returns sorted list of (canonical_plus_pos, weighted_mean_value, total_weight).
    """
    all_duplex = sorted(set(pos_plus.keys()) | {p - motif_offset_delta for p in pos_minus.keys()})
    rows: list[tuple[int, float, float]] = []
    for p in all_duplex:
        v_p, w_p = pos_plus.get(p, (0.0, 0.0))
        v_m, w_m = pos_minus.get(p + motif_offset_delta, (0.0, 0.0))
        w_tot = w_p + w_m
        if w_tot > 0.0:
            rows.append((p, (v_p * w_p + v_m * w_m) / w_tot, w_tot))
    return rows


def compute_spatial_acf(positions: np.ndarray, values: np.ndarray, lags_bp: Iterable[int], tol_frac: float = 0.25) -> dict[int, dict[str, float]]:
    """Compute empirical pairwise spatial autocorrelation at specified bp lag bins.

    For each site i, pairs (i, j) with pos[j] - pos[i] in [lag*(1-tol), lag*(1+tol)] are used
    (at most the first 20 such j per i). ACF = mean(v_i * v_j) / var(v) on globally centred values.
    CP0 stand-in note: vectorised with searchsorted; selects exactly the same pairs as the original
    two-pointer loop. `se_approx` = 1/sqrt(n_pairs) is the iid-pairs standard error, reported so the
    |ACF| < 0.05 rule can be read against its own noise.
    """
    order = np.argsort(positions, kind="mergesort")
    pos = np.asarray(positions)[order].astype(np.int64)
    val = (np.asarray(values)[order] - np.mean(values)).astype(np.float64)
    var = float(np.var(values))
    n = len(pos)
    out: dict[int, dict[str, float]] = {}
    for lag in lags_bp:
        lo = max(1, int(lag * (1.0 - tol_frac)))
        hi = max(lo + 1, int(lag * (1.0 + tol_frac)))
        j_lo = np.searchsorted(pos, pos + lo, side="left")
        j_hi = np.searchsorted(pos, pos + hi, side="right")
        s = 0.0
        n_pairs = 0
        for k in range(20):
            j = j_lo + k
            ok = j < j_hi
            if not np.any(ok):
                break
            ii = np.flatnonzero(ok)
            s += float(np.sum(val[ii] * val[j[ii]]))
            n_pairs += int(len(ii))
        acf = (s / n_pairs) / var if (n_pairs > 0 and var > 1e-12) else 0.0
        out[int(lag)] = {
            "n_pairs": n_pairs,
            "acf": round(float(acf), 5),
            "se_approx": round(1.0 / np.sqrt(n_pairs), 5) if n_pairs > 0 else None,
        }
    return out
