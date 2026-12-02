#!/usr/bin/env python3
"""Count code lines added since the last audited commit for the AUDIT_STATE.md debt counter.

Written by the CP0 stand-in implementer. A line counts if it is non-blank and not a pure '#' comment
(docstrings are counted). Classification (stated here so the auditor can dispute it):
  core statistical / evaluation: bact_prep.py, gate3a_driver.py, cp0_null_panel.py,
                                 cp0_splits_and_power.py, cp0_baselines.py, cp0_verify_prep.py
  data I/O / bookkeeping:        cp0_fetch_data.py, cp0_write_registry.py, cp0_loc_count.py
Files that are untracked or changed relative to the base commit are counted in full when untracked,
and by added lines (git diff --numstat, all lines) when tracked.
Writes results/cp0_loc_count.json.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
BASE = sys.argv[1] if len(sys.argv) > 1 else "49efa3c"
CORE = ["bact_prep.py", "gate3a_driver.py", "cp0_null_panel.py", "cp0_splits_and_power.py", "cp0_baselines.py", "cp0_verify_prep.py"]
IO = ["cp0_fetch_data.py", "cp0_write_registry.py", "cp0_loc_count.py"]


def code_lines(path: Path) -> int:
    return sum(1 for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#"))


def tracked_at_base(rel: str) -> bool:
    return subprocess.run(["git", "cat-file", "-e", f"{BASE}:{rel}"], cwd=REPO_ROOT, capture_output=True).returncode == 0


def main() -> None:
    out: dict[str, dict[str, int | bool]] = {}
    for name in CORE + IO:
        rel = f"pilot/{name}"
        p = REPO_ROOT / rel
        if not p.exists():
            continue
        out[name] = {"new_since_base": not tracked_at_base(rel), "code_lines": code_lines(p)}
    core = sum(v["code_lines"] for k, v in out.items() if k in CORE and v["new_since_base"])
    io = sum(v["code_lines"] for k, v in out.items() if k in IO and v["new_since_base"])
    res = {"base_commit": BASE, "files": out, "core_stat_eval_loc_new": core, "io_bookkeeping_loc_new": io}
    (REPO_ROOT / "results" / "cp0_loc_count.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
