# CP0 Real-Genome Exchangeable Null Panel & Oracle-Fail Report

- **Generated (UTC):** `2026-12-02T11:19:57Z`
- **Frozen Binary:** `data/weft_target/release/weft` (`weft 1.0.0`)
- **Elapsed:** `295.25s` | **Replicates/cell:** `20`

## 1. Exchangeable Real-Genome Null FWER (Passing Arm: `bact_k50_mask` + Thinned + Stratified)

| Genome | GC | Mode | N=25 | N=50 | N=100 | N=500 | N=2000 |
|---|---:|---|---:|---:|---:|---:|---:|
| `S_coelicolor_72GC` | 0.7212 | weft continuous (o1/o2) | 0.05/0.05 | 0.1/0.0 | 0.05/0.05 | 0.0/0.0 | 0.1/0.15 |
| `S_coelicolor_72GC` | 0.7212 | weft discrete (o1/o2) | 0.0/0.0 | 0.0/0.1 | 0.05/0.05 | 0.05/0.05 | 0.05/0.05 |
| `S_coelicolor_72GC` | 0.7212 | Gate 3A driver (pos) | — | — | 0.05 | 0.0 | 0.0 |
| `E_coli_51GC` | 0.5079 | weft continuous (o1/o2) | 0.1/0.0 | 0.05/0.05 | 0.05/0.05 | 0.0/0.05 | 0.0/0.1 |
| `E_coli_51GC` | 0.5079 | weft discrete (o1/o2) | 0.1/0.0 | 0.1/0.1 | 0.0/0.1 | 0.1/0.05 | 0.0/0.05 |
| `E_coli_51GC` | 0.5079 | Gate 3A driver (pos) | — | — | 0.05 | 0.05 | 0.0 |
| `B_subtilis_43GC` | 0.4351 | weft continuous (o1/o2) | 0.15/0.0 | 0.0/0.1 | 0.1/0.05 | 0.0/0.0 | 0.1/0.0 |
| `B_subtilis_43GC` | 0.4351 | weft discrete (o1/o2) | 0.05/0.2 | 0.05/0.1 | 0.1/0.15 | 0.1/0.05 | 0.0/0.15 |
| `B_subtilis_43GC` | 0.4351 | Gate 3A driver (pos) | — | — | 0.2 | 0.15 | 0.05 |
| `C_difficile_29GC` | 0.2906 | weft continuous (o1/o2) | 0.0/0.05 | 0.0/0.25 | 0.1/0.1 | 0.1/0.05 | 0.1/0.0 |
| `C_difficile_29GC` | 0.2906 | weft discrete (o1/o2) | 0.2/0.1 | 0.0/0.0 | 0.05/0.05 | 0.05/0.0 | 0.05/0.05 |
| `C_difficile_29GC` | 0.2906 | Gate 3A driver (pos) | — | — | 0.1 | 0.0 | 0.0 |
| `M_capricolum_24GC` | 0.2377 | weft continuous (o1/o2) | 0.05/0.05 | 0.0/0.1 | 0.1/0.05 | 0.2/0.0 | 0.0/0.1 |
| `M_capricolum_24GC` | 0.2377 | weft discrete (o1/o2) | 0.0/0.1 | 0.05/0.1 | 0.0/0.1 | 0.05/0.1 | 0.0/0.05 |
| `M_capricolum_24GC` | 0.2377 | Gate 3A driver (pos) | — | — | 0.1 | 0.1 | 0.05 |

## 2. Toggle-Off Oracle-Fail Suite (Same Binary, One Safeguard Disabled)

- **Continuous (planted 1.5σ GC-stratum shift, N=1000):** stratified=`0.1` vs dropped-strata=`1.0` vs `--no-center-strata`=`0.0`
- **Continuous GATC Duplex Dependence (N=500 duplexes, value assigned per duplex then duplicated to +/-):** collapsed=`0.05` vs uncollapsed both-strands=`0.3`
- **Discrete (planted 80:20 GC-bin imbalance, N=1000):** stratified=`0.1` vs dropped-strata=`0.75` vs 4× dependent rows=`1.0`

## 3. Gate 3A Positive Hairpin + Antisense `GU-vs-AC` Sign-Reversal Oracle

- **Sense planted hairpins:** `T_comp` Δ=0.031667 (p_adj=0.002), `T_gu_ac` Δ=0.004147 (p_adj=0.11377), `T_diag` Δ=0.024725 (p_adj=0.002)
- **Antisense planted hairpins:** `T_comp` Δ=-0.002469 (still positive!), `T_gu_ac` Δ=0.000147 (**reversed negative**, p_raw_neg=0.5489)
