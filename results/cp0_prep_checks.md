# CP0 Preprocessing Checks (`pilot/bact_prep.py`)

- **Written by:** `pilot/cp0_verify_prep.py` | generated `2026-12-02T11:50:43Z`

## 1. `bact_k50_mask` vs brute force (E. coli MG1655)

| 50-mer starts | n | agree with brute force | flagged unique |
|---|---:|---:|---:|
| random | 300 | 300 | 292 |
| rRNA | 300 | 300 | 11 |

## 2. Windows passing the mask (E. coli MG1655): pre-registered rule vs Neon's original check

| Window shape | pre-registered (all overlapping 50-mers unique) | Neon legacy check |
|---|---:|---:|
| A_centred_L31 | 1105876 | 1111310 |
| anchored_L41_A | 1105217 | 1111017 |
| genomewide_L40_step40 | 112196 | 112761 |

## 3. Replichore assignment

| Genome | chrom | length | linear | dnaA-midpoint ori | frac replichore 0 | replicons |
|---|---|---:|---|---:|---:|---:|
| S_coelicolor_72GC | `NC_003888.3` | 8667507 | True | 4271762 | 0.4928 | 3 |
| E_coli_51GC | `NC_000913.3` | 4641652 | False | 3883027 | 0.5 | 1 |
| B_subtilis_43GC | `NC_000964.3` | 4215606 | False | 1079 | 0.4998 | 1 |
| C_difficile_29GC | `NC_009089.1` | 4290252 | False | 660 | 0.4999 | 2 |
| M_capricolum_24GC | `NC_007633.1` | 1010023 | False | 676 | 0.4995 | 1 |
| Psph | `NC_005773.3` | 5928787 | False | 1005 | 0.4999 | 3 |
| DC3000 | `NC_004578.1` | 6397126 | False | 1106 | 0.4998 | 3 |

## 4. Duplex coordinates on real WT Dorado calls (coverage >= 10)

- `Psph_CAGCN6CTC`: n_motifs_plus_strand=`702`, plus_call_present=`702`, minus_call_present_at_+10=`0`, minus_mean_pct_mod_at_+10=`None`, minus_call_present_at_+11=`702`, minus_mean_pct_mod_at_+11=`85.76`
- `k12_GATC`: n_motifs_plus_strand=`19124`, plus_call_present=`4861`, minus_call_present_at_+1=`3635`, minus_mean_pct_mod_at_+1=`6.13`, minus_call_present_at_+2=`4875`, minus_mean_pct_mod_at_+2=`24.93`

## 5. Vault guards

- Files under `data/`: `377`; files whose names match a `VAULT_FINAL` token: `[]`.
- `GSM4672499_WT_1_final_coverage.bedgraph.gz`: `647118` records skipped by the first-line block guard, `1271690` kept.
