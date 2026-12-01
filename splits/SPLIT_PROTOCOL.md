# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Microbe`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery data. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off.**

> **Post-Chimera Split Restructure (2026-12-01):** For `Rend-seq`/`Term-seq`, use **species-level holdout** (*E. coli*/*B. subtilis* in `DEV`/`VAL_DEV` → *B. thetaiotaomicron*/*L. monocytogenes* in `VAULT_FINAL`) rather than chopping a single 3k-terminator genome into thirds. Report exact post-filter $N_{\text{dev}}$ & `MDE_80%` in `CP0`.

## Planned Split Architecture (Populate Exact Counts & Hashes at `CP0`)
- **`DEV`:** Dev bacterial strains (ZymoBIOMICS subset, 10 `PRJEB74343` dev MAG bins), odd 50-kb genomic blocks for `Rend-seq`/`Term-seq`, dev `IMG/VR` host genera.
- **`VAL_DEV`:** Secondary dev strains/blocks for CP1–CP3 audit follow-ups.
- **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):** Untouched held-out strains, held-out MAG bins, even 50-kb blocks, and unseen phage–host genera.

## Split Registry & SHA256 Checksums
*(Populate at `CP0` before flipping `AUDIT_DEBT = RED` for `HANDOFF_CP0.md`.)*

| Split | Role | Exact File / Manifest Path | $N$ Units | Seed / Rule | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| `DEV` | Day 1–2 smoke & rapid iteration | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP0)` |
| `VAL_DEV` | Internal replication & CP1–CP3 audit follow-ups | *(TBD at CP0)* | — | — | `TBD` | `OPEN (CP1+)` |
| `VAULT_FINAL` | Single-shot untouched final confirmation | *(TBD at CP0)* | — | — | `TBD` | **`SEALED (UNLOCK ONLY POST-CP3)`** |

## Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
