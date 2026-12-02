#!/usr/bin/env python3
"""CP0 verification of the Stage-1 preprocessing in pilot/bact_prep.py (Steers 2 and 10).

Written by the CP0 stand-in implementer. Checks, each written to results/cp0_prep_checks.{json,md}:
  1. bact_k50_mask 50-mer uniqueness flags vs brute-force string search on genome + reverse complement
     (E. coli MG1655: 300 random 50-mer starts + 300 starts inside annotated rRNA genes).
  2. Mask strictness: number of E. coli windows passing the pre-registered overlapping-50-mer rule vs
     Neon's original (weaker) check, for the deployed window shapes.
  3. Replichore assignment: oriC proxy (dnaA midpoint) per genome and the replichore-0 fraction.
  4. Duplex coordinates on real calls: Psph CAGCN6CTC (- strand partner A at +11) and k12 GATC
     (- strand partner A at +2), from the WT Dorado bedMethyl files.
  5. Vault guards: no VAULT_FINAL file names under data/; number of B. subtilis GSE154522 bedGraph
     records skipped by the first-line guard in one coverage file.
"""

from __future__ import annotations

import gzip
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from bact_prep import (
    VAULT_SPECIES_TOKENS,
    assign_replichore,
    build_bact_k50_mask,
    load_refseq_genome,
    revcomp,
    window_passes_mask,
)
from cp0_null_panel import NULL_GENOMES
from cp0_splits_and_power import _bedgraph_line_in_bsub_vault

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA = REPO_ROOT / "data"
RESULTS = REPO_ROOT / "results"


def count_occ(hay: str, needle: str, cap: int = 3) -> int:
    n, i = 0, hay.find(needle)
    while i != -1 and n < cap:
        n += 1
        i = hay.find(needle, i + 1)
    return n


def check_k50(rep: Any, gff_path: Path) -> dict[str, Any]:
    seq, rc = rep.seq, revcomp(rep.seq)
    rng = np.random.default_rng([20261202, 51])
    n50 = len(rep.k50_unique_start)
    rand_starts = rng.choice(n50, size=300, replace=False)
    rrna: list[tuple[int, int]] = []
    with gzip.open(gff_path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            p = ln.split("\t")
            if len(p) >= 9 and p[0] == rep.name and p[2] == "rRNA":
                rrna.append((int(p[3]) - 1, int(p[4])))
    rr_pos = np.concatenate([np.arange(s, e - 50) for s, e in rrna if e - s > 60])
    rr_starts = rng.choice(rr_pos, size=300, replace=False)
    out: dict[str, Any] = {}
    for lab, starts in (("random", rand_starts), ("rRNA", rr_starts)):
        agree = 0
        n_unique_flag = 0
        for s in starts:
            k = seq[int(s) : int(s) + 50]
            brute_unique = (count_occ(seq, k) + count_occ(rc, k)) == 1 if k != revcomp(k) else count_occ(seq, k) == 1
            flag = bool(rep.k50_unique_start[int(s)])
            agree += int(flag == brute_unique)
            n_unique_flag += int(flag)
        out[lab] = {"n": len(starts), "agree_with_brute_force": agree, "n_flagged_unique": n_unique_flag}
    return out


def mask_strictness(rep: Any) -> dict[str, Any]:
    res: dict[str, Any] = {}
    for lab, L, anchor in (("A_centred_L31", 31, "A"), ("anchored_L41_A", 41, "A"), ("genomewide_L40_step40", 40, None)):
        half = L // 2
        n_new = n_old = 0
        step = 1 if anchor else L
        for pos in range(half, rep.length - half - 1, step):
            if anchor is not None and rep.seq[pos] != anchor:
                continue
            s0 = pos - half
            n_new += int(window_passes_mask(rep, s0, L))
            n_old += int(window_passes_mask(rep, s0, L, legacy=True))
        res[lab] = {"pass_preregistered_rule": n_new, "pass_neon_legacy_check": n_old}
    return res


def duplex_checks() -> dict[str, Any]:
    from bact_prep import load_fasta_gz

    out: dict[str, Any] = {}
    for lab, fna, contig, bed, motif, plus_off, minus_offs in (
        ("Psph_CAGCN6CTC", "Pseudomonas_syringae_1448A_Psph.fna.gz", "NC_005773.3", "Psph_WT_dorado.bed", r"(?=(CAGC[ACGT]{6}CTC))", 1, (10, 11)),
        ("k12_GATC", "Escherichia_coli_K12_MG1655.fna.gz", "NC_000913", "k12_dorado.bed", r"(?=(GATC))", 1, (1, 2)),
    ):
        seqs = load_fasta_gz(DATA / "refseq" / fna)
        seq = next(v for k, v in seqs.items() if k.startswith(contig))
        plus, minus = {}, {}
        with (DATA / "zenodo_15165726" / bed).open() as fh:
            for ln in fh:
                p = ln.split("\t")
                if contig not in p[0] or float(p[9]) < 10:
                    continue
                (plus if p[5] == "+" else minus)[int(p[1])] = float(p[10])
        starts = [m.start() for m in re.finditer(motif, seq)]
        res = {"n_motifs_plus_strand": len(starts), "plus_call_present": sum(1 for s in starts if s + plus_off in plus)}
        for off in minus_offs:
            vals = [minus[s + off] for s in starts if s + off in minus]
            res[f"minus_call_present_at_+{off}"] = len(vals)
            res[f"minus_mean_pct_mod_at_+{off}"] = round(float(np.mean(vals)), 2) if vals else None
        out[lab] = res
    return out


def vault_checks() -> dict[str, Any]:
    names = [p.name for p in DATA.rglob("*") if p.is_file()]
    hits = [n for n in names if any(t in n for t in VAULT_SPECIES_TOKENS)]
    skipped = kept = 0
    with gzip.open(DATA / "geo/GSE154522/GSM4672499_WT_1_final_coverage.bedgraph.gz", "rt", encoding="utf-8") as fh:
        for ln in fh:
            if _bedgraph_line_in_bsub_vault(ln):
                skipped += 1
                continue
            kept += 1
    return {"n_files_under_data": len(names), "vault_named_files": hits, "GSE154522_WT_1_coverage_records_skipped_by_guard": skipped, "records_kept": kept}


def main() -> None:
    rep_out: dict[str, Any] = {"generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    g = load_refseq_genome(DATA / "refseq/Escherichia_coli_K12_MG1655.fna.gz", DATA / "refseq/Escherichia_coli_K12_MG1655.gff.gz")
    build_bact_k50_mask(g)
    ec = g["NC_000913.3"]
    rep_out["k50_brute_force_Ecoli"] = check_k50(ec, DATA / "refseq/Escherichia_coli_K12_MG1655.gff.gz")
    rep_out["mask_strictness_Ecoli"] = mask_strictness(ec)
    repl: dict[str, Any] = {}
    for label, fname, chrom, is_lin, _ in NULL_GENOMES + [("Psph", "Pseudomonas_syringae_1448A_Psph", "NC_005773.3", False, False), ("DC3000", "Pseudomonas_syringae_DC3000", "NC_004578.1", False, False)]:
        gg = load_refseq_genome(DATA / f"refseq/{fname}.fna.gz", DATA / f"refseq/{fname}.gff.gz", linear_replicons={chrom} if is_lin else set())
        r = gg[chrom]
        pos = np.arange(0, r.length, 1000)
        frac0 = float(np.mean([assign_replichore(r, int(p)) == 0 for p in pos]))
        repl[label] = {"chrom": chrom, "length": r.length, "is_linear": r.is_linear, "dnaA_midpoint_ori": r.ori_pos, "frac_replichore0": round(frac0, 4), "n_replicons_in_assembly": len(gg)}
    rep_out["replichore"] = repl
    rep_out["duplex_coordinates"] = duplex_checks()
    rep_out["vault"] = vault_checks()
    (RESULTS / "cp0_prep_checks.json").write_text(json.dumps(rep_out, indent=2) + "\n", encoding="utf-8")

    k = rep_out["k50_brute_force_Ecoli"]
    md = ["# CP0 Preprocessing Checks (`pilot/bact_prep.py`)", "", f"- **Written by:** `pilot/cp0_verify_prep.py` | generated `{rep_out['generated_utc']}`", "",
          "## 1. `bact_k50_mask` vs brute force (E. coli MG1655)", "", "| 50-mer starts | n | agree with brute force | flagged unique |", "|---|---:|---:|---:|"]
    for lab, v in k.items():
        md.append(f"| {lab} | {v['n']} | {v['agree_with_brute_force']} | {v['n_flagged_unique']} |")
    md += ["", "## 2. Windows passing the mask (E. coli MG1655): pre-registered rule vs Neon's original check", "", "| Window shape | pre-registered (all overlapping 50-mers unique) | Neon legacy check |", "|---|---:|---:|"]
    for lab, v in rep_out["mask_strictness_Ecoli"].items():
        md.append(f"| {lab} | {v['pass_preregistered_rule']} | {v['pass_neon_legacy_check']} |")
    md += ["", "## 3. Replichore assignment", "", "| Genome | chrom | length | linear | dnaA-midpoint ori | frac replichore 0 | replicons |", "|---|---|---:|---|---:|---:|---:|"]
    for lab, v in repl.items():
        md.append(f"| {lab} | `{v['chrom']}` | {v['length']} | {v['is_linear']} | {v['dnaA_midpoint_ori']} | {v['frac_replichore0']} | {v['n_replicons_in_assembly']} |")
    md += ["", "## 4. Duplex coordinates on real WT Dorado calls (coverage >= 10)", ""]
    for lab, v in rep_out["duplex_coordinates"].items():
        md.append(f"- `{lab}`: " + ", ".join(f"{a}=`{b}`" for a, b in v.items()))
    vv = rep_out["vault"]
    md += ["", "## 5. Vault guards", "", f"- Files under `data/`: `{vv['n_files_under_data']}`; files whose names match a `VAULT_FINAL` token: `{vv['vault_named_files']}`.",
           f"- `GSM4672499_WT_1_final_coverage.bedgraph.gz`: `{vv['GSE154522_WT_1_coverage_records_skipped_by_guard']}` records skipped by the first-line block guard, `{vv['records_kept']}` kept."]
    (RESULTS / "cp0_prep_checks.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("[CP0 prep checks] done")


if __name__ == "__main__":
    main()
