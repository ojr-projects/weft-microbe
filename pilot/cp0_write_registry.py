#!/usr/bin/env python3
"""Write the CP0 split registry table into splits/SPLIT_PROTOCOL.md (section 2) from script outputs.

Written by the CP0 stand-in implementer. Every number in the table is copied from
results/cp0_splits_and_power.json (fields named in the 'Source' column) and every hash is recomputed
from the manifest file and checked against splits/SHA256SUMS.txt; the script aborts on any mismatch.
The table is replaced between the markers <!-- REGISTRY:BEGIN --> and <!-- REGISTRY:END -->.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PROTOCOL = REPO_ROOT / "splits" / "SPLIT_PROTOCOL.md"
SUMS = REPO_ROOT / "splits" / "SHA256SUMS.txt"
SPLITS_JSON = REPO_ROOT / "results" / "cp0_splits_and_power.json"
BEGIN, END = "<!-- REGISTRY:BEGIN -->", "<!-- REGISTRY:END -->"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    d = json.loads(SPLITS_JSON.read_text(encoding="utf-8"))
    sums = {ln.split()[1]: ln.split()[0] for ln in SUMS.read_text(encoding="utf-8").splitlines() if ln.strip()}
    for rel, h in sums.items():
        got = sha256(REPO_ROOT / rel)
        if got != h:
            raise SystemExit(f"SHA256 mismatch for {rel}: file {got} vs SHA256SUMS {h}")

    p1, p1a, p1b, p2a, p2b = d["pillar1"], d["pillar1"]["arm_1a_Psph_CAGCN6CTC"], d["pillar1"]["arm_1b_audit_caller_WGA"], d["pillar2a"], d["pillar2b"]

    def h(pk: str, sk: str) -> str:
        rel = d[pk]["manifests"][sk]["path"]
        assert sums[rel] == d[pk]["manifests"][sk]["sha256"], rel
        return f"`{sums[rel]}`"

    def mde(a: dict) -> str:
        return f"{a['mde_80_order1']} / {a['mde_80_order2']}"

    def ab(a: dict) -> str:
        return "**ABORT (dropped before CP1)**" if a["abort_triggered"] else "continue"

    rows = [
        ("**P1 Arm 1A** (`Psph` `CAGCN6CTC` duplexes, `y_diff`)", "`DEV`", "`splits/p1_dev_manifest.tsv` (arm `1A_Psph_hsdMSR`)", p1a["d_thin_bp"], p1a["n_dev_thinned"], f"{p1a['sd_ydiff']} [{p1a['var_ydiff']}]", mde(p1a), p1a["scan_tier"], ab(p1a), h("pillar1", "DEV"), "`OPEN (CP0)`", "`pillar1.arm_1a_Psph_CAGCN6CTC`"),
        ("**P1 Arm 1B** (`Psph` WGA 9-mer residuals)", "`DEV`", "`splits/p1_dev_manifest.tsv` (arm `1B_Psph_WGA_A`)", p1b["d_thin_bp"], p1b["n_dev_thinned"], f"{p1b['sd_resid_dev']} [{p1b['var_resid_dev']}]", mde(p1b), p1b["scan_tier"], ab(p1b), h("pillar1", "DEV"), "`OPEN (CP0)`", "`pillar1.arm_1b_audit_caller_WGA`"),
        ("**P1 Arm 1B** (`DC3000` WGA 9-mer residuals)", "`VAL_DEV`", "`splits/p1_val_dev_manifest.tsv`", p1b["d_thin_bp"], p1b["n_val_thinned"], "—", "—", "—", "—", h("pillar1", "VAL_DEV"), "`OPEN (CP1+)`", "`pillar1.arm_1b_audit_caller_WGA.n_val_thinned`"),
        ("**P1** (strains `BC`, `kp`)", "`VAULT_FINAL`", "`splits/p1_vault_final_manifest.tsv` (Zenodo keys + MD5 only)", "—", "not computed (sealed)", "—", "—", "—", "—", h("pillar1", "VAULT_FINAL"), "**`SEALED (POST-CP3)`**", "—"),
        ("**P2A** (`GSE95211` *E. coli* 3'-ends, raw TE)", "`DEV`", "`splits/p2a_dev_manifest.tsv`", p2a["d_thin_bp"], p2a["n_dev_thinned"], f"{p2a['sd_te_dev']} [{p2a['var_te_dev']}]", mde(p2a), p2a["scan_tier"], ab(p2a), h("pillar2a", "DEV"), "`OPEN (CP0)`", "`pillar2a`"),
        ("**P2A** (`GSE95211` *B. subtilis* blocks `mod 5 ∈ {0,1,2}`)", "`VAL_DEV`", "`splits/p2a_val_dev_manifest.tsv`", p2a["d_thin_bp"], p2a["n_val_nonvault_thinned"], "—", "—", "—", "—", h("pillar2a", "VAL_DEV"), "`OPEN (CP1+)`", "`pillar2a.n_val_nonvault_thinned`"),
        ("**P2A** (*C. vibrioides*, *V. natriegens*)", "`VAULT_FINAL`", "`splits/p2a_vault_final_manifest.tsv` (GSM IDs only)", "—", "not computed (sealed)", "—", "—", "—", "—", h("pillar2a", "VAULT_FINAL"), "**`SEALED (POST-CP3)`**", "—"),
        ("**P2B** (`GSE154522` `ΔTE_NusA`, blocks `mod 5 ∈ {0,1}`)", "`DEV`", "`splits/p2b_dev_manifest.tsv`", f"{p2b['d_thin_bp']} (rule unsatisfied)" if not p2b["d_thin_rule_satisfied"] else p2b["d_thin_bp"], p2b["n_dev_thinned"], f"{p2b['sd_dte_dev']} [{p2b['var_dte_dev']}]", mde(p2b), p2b["scan_tier"], ab(p2b), h("pillar2b", "DEV"), "`OPEN (CP0)`", "`pillar2b`"),
        ("**P2B** (`GSE154522` `mod 5 == 2`)", "`VAL_DEV`", "`splits/p2b_val_dev_manifest.tsv`", p2b["d_thin_bp"], p2b["n_val_thinned"], "—", "—", "—", "—", h("pillar2b", "VAL_DEV"), "`OPEN (CP1+)`", "`pillar2b.n_val_thinned`"),
        ("**P2B** (*B. subtilis* blocks `mod 5 ∈ {3,4}`)", "`VAULT_FINAL`", "`splits/p2b_vault_final_manifest.tsv` (block rule only)", "—", "not computed (sealed)", "—", "—", "—", "—", h("pillar2b", "VAULT_FINAL"), "**`SEALED (POST-CP3)`**", "—"),
    ]
    lines = [
        BEGIN,
        f"*Written by `pilot/cp0_write_registry.py` from `results/cp0_splits_and_power.json` (generated `{d['generated_utc']}`); hashes recomputed and checked against `splits/SHA256SUMS.txt`. `MDE_80%` is analytical, in outcome units, order 1 / order 2. Arm 1A PacBio `_SMRT.gff` missingness on thinned duplexes: `{p1a['pacbio_smrt_missing_frac']}` (`{p1a['pacbio_smrt_present_n']}/{p1a['n_dev_thinned']}` present).*",
        "",
        "| Pillar / Arm | Split | Manifest | `d_thin` (bp) | Post-Filter $N$ | SD(y) [σ²(y)] | `MDE_80%` o1 / o2 | Scan tier | CP0 abort rule | SHA256 | Seal Status | Source (JSON) |",
        "|---|---|---|---:|---:|---:|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append("| " + " | ".join(str(x) for x in r) + " |")
    lines += [
        "",
        "Pillar 1 `VAL_DEV` holds Arm 1B rows only: no `DC3000` Type I motif rows for Arm 1A replication were defined in `CP0`.",
        END,
    ]
    text = PROTOCOL.read_text(encoding="utf-8")
    if BEGIN in text and END in text:
        pre, rest = text.split(BEGIN, 1)
        _, post = rest.split(END, 1)
        text = pre + "\n".join(lines) + post
    else:
        raise SystemExit(f"Markers {BEGIN} / {END} not found in {PROTOCOL}")
    PROTOCOL.write_text(text, encoding="utf-8")
    print(f"[CP0 registry] wrote {len(rows)} rows into {PROTOCOL.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
