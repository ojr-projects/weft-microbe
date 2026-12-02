#!/usr/bin/env python3
"""CP0 data staging script for WEFT-Microbe (DEV / VAL_DEV and RefSeq null genomes ONLY).

VAULT_FINAL GUARD:
  - Pillar 1 VAULT_FINAL files (BC*, kp_*) are NEVER downloaded or opened.
  - Pillar 2A VAULT_FINAL species (C. vibrioides GSM2971251, V. natriegens GSM2971249)
    are NEVER extracted from GSE95211_RAW.tar.
  - Pillar 2B VAULT_FINAL blocks (B. subtilis mod 5 in {3,4}) are enforced as the
    first statement in every parser loop.

Downloads atomically (tmp -> rename), verifies Zenodo MD5 checksums, and uses at most
3 parallel workers per host (DEV_INSIGHTS.md §5.4).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import tarfile
import time
import urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
VERIF_JSON = REPO_ROOT / "results" / "cp0_dataset_verification.json"

USER_AGENT = "weft-microbe-cp0-fetch/1.0"
VAULT_FORBIDDEN_SUBSTRINGS = ("BCWT", "BCWGA", "BC_SMRT", "kp_wgs", "kp_wga", "kp_SMRT", "GSM2971249", "GSM2971251", "Vibrio_natriegens", "Caulobacter_crescentus")


def assert_not_vault(name: str) -> None:
    """First-line vault exclusion guard."""
    for bad in VAULT_FORBIDDEN_SUBSTRINGS:
        if bad in name:
            raise RuntimeError(f"VAULT_FINAL GUARD TRIGGERED: refusing to stage/extract {name}")


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_one(url: str, dest: Path, expected_md5: str | None = None, retries: int = 3) -> dict[str, Any]:
    assert_not_vault(dest.name)
    assert_not_vault(url)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        if expected_md5 is None or md5_file(dest) == expected_md5:
            return {"file": dest.name, "status": "cached", "bytes": dest.stat().st_size}

    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, retries + 1):
        t0 = time.monotonic()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=60) as resp, tmp.open("wb") as out:
                while True:
                    chunk = resp.read(256 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
            if tmp.stat().st_size == 0:
                raise RuntimeError("Zero-byte download")
            if expected_md5 is not None:
                got = md5_file(tmp)
                if got != expected_md5:
                    raise RuntimeError(f"MD5 mismatch: got {got}, expected {expected_md5}")
            tmp.rename(dest)
            dt = max(time.monotonic() - t0, 1e-6)
            sz = dest.stat().st_size
            return {
                "file": dest.name,
                "status": "downloaded",
                "bytes": sz,
                "elapsed_sec": round(dt, 2),
                "mb_s": round((sz / (1024 * 1024)) / dt, 2),
            }
        except Exception as exc:  # noqa: BLE001
            if tmp.exists():
                tmp.unlink()
            if attempt == retries:
                return {"file": dest.name, "status": "failed", "error": str(exc)}
            time.sleep(2 * attempt)
    return {"file": dest.name, "status": "failed", "error": "exhausted retries"}


def fetch_refseq(verif: dict[str, Any]) -> list[dict[str, Any]]:
    tasks = []
    out_dir = DATA_DIR / "refseq"
    for r in verif["refseq"]:
        label = r["label"]
        tasks.append((r["fna_url"], out_dir / f"{label}.fna.gz", None))
        tasks.append((r["gff_url"], out_dir / f"{label}.gff.gz", None))
    # Exact NC_000913.2 reference matching GSE95211 GSM2500131 variableStep chrom=NC_000913_2
    tasks.append((
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.2&rettype=fasta&retmode=text",
        out_dir / "NC_000913.2.fna",
        None,
    ))
    tasks.append((
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.2&rettype=ft&retmode=text",
        out_dir / "NC_000913.2.ft.txt",
        None,
    ))
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(download_one, u, p, m) for u, p, m in tasks]
        for f in concurrent.futures.as_completed(futs):
            res = f.result()
            results.append(res)
            print(f"  [refseq] {res}")
    return results


def fetch_geo_p2(verif: dict[str, Any]) -> list[dict[str, Any]]:
    out_dir = DATA_DIR / "geo"
    results = []
    # 1. GSE95211_RAW.tar -> extract ONLY E. coli (GSM2500131) and B. subtilis (GSM2500127)
    g95 = next(g for g in verif["geo"] if g["accession"] == "GSE95211")
    tar95_url = next(x["url"] for x in g95["ftp_suppl_files"] if x["name"] == "GSE95211_RAW.tar")
    tar95_path = out_dir / "GSE95211_RAW.tar"
    r95 = download_one(tar95_url, tar95_path)
    results.append(r95)
    print(f"  [geo] {r95}")
    if tar95_path.exists():
        ext_dir = out_dir / "GSE95211_dev_val"
        ext_dir.mkdir(parents=True, exist_ok=True)
        allowed_prefixes = ("GSM2500131_", "GSM2500127_")
        with tarfile.open(tar95_path, "r") as tf:
            for member in tf.getmembers():
                # First-line vault guard: skip everything not in DEV/VAL_DEV prefixes
                if not member.name.startswith(allowed_prefixes):
                    continue
                assert_not_vault(member.name)
                target = ext_dir / Path(member.name).name
                if not target.exists():
                    src = tf.extractfile(member)
                    if src is not None:
                        tmp = target.with_suffix(target.suffix + ".part")
                        tmp.write_bytes(src.read())
                        tmp.rename(target)
        print(f"  [geo] Extracted DEV/VAL_DEV Rend-seq WIGs only -> {ext_dir}")

    # 2. GSE154522_RAW.tar (B. subtilis Term-seq coverage + peaks)
    g154 = next(g for g in verif["geo"] if g["accession"] == "GSE154522")
    tar154_url = next(x["url"] for x in g154["ftp_suppl_files"] if x["name"] == "GSE154522_RAW.tar")
    tar154_path = out_dir / "GSE154522_RAW.tar"
    r154 = download_one(tar154_url, tar154_path)
    results.append(r154)
    print(f"  [geo] {r154}")
    if tar154_path.exists():
        ext_dir = out_dir / "GSE154522"
        ext_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar154_path, "r") as tf:
            for member in tf.getmembers():
                if not member.isfile():
                    continue
                target = ext_dir / Path(member.name).name
                if not target.exists():
                    src = tf.extractfile(member)
                    if src is not None:
                        tmp = target.with_suffix(target.suffix + ".part")
                        tmp.write_bytes(src.read())
                        tmp.rename(target)
        print(f"  [geo] Extracted GSE154522 -> {ext_dir}")

    # 3. GSE67058_terminators.txt.gz (63 KB published NusA terminator table)
    g67 = next(g for g in verif["geo"] if g["accession"] == "GSE67058")
    t67_url = next(x["url"] for x in g67["ftp_suppl_files"] if x["name"] == "GSE67058_terminators.txt.gz")
    r67 = download_one(t67_url, out_dir / "GSE67058_terminators.txt.gz")
    results.append(r67)
    print(f"  [geo] {r67}")
    return results


def fetch_zenodo_p1(verif: dict[str, Any], include_val: bool = True) -> list[dict[str, Any]]:
    z15 = next(z for z in verif["zenodo"] if z["record_id"] == "15165726")
    file_map = {f["key"]: f for f in z15["files"]}
    keys = [
        # DEV_Psph_k12 (11 files, 1800.24 MB)
        "Psph_WT_dorado.bed",
        "Psph_WGA_Dorado.bed",
        "Psph_\u2206hsdMSR_dorado.bed",
        "Psph_WT_SMRT.gff",
        "Psph_WGA_SMRT.gff",
        "Psph_\u2206hsdMSR_SMRT.gff",
        "Psph_WT_m6A.gff",
        "Psph_WGA_SMRT_6mA.gff",
        "Psph_\u2206hsdMSR_SMRT_m6A.gff",
        "k12_dorado.bed",
        "k12WGA_dorado.bed",
    ]
    if include_val:
        keys.extend(
            [
                # VAL_DEV_DC3000 (4 files, 610.73 MB)
                "DC3000WT_Dorado.bed",
                "DC3000WGA_Dorado.bed",
                "DC3000WT_SMRT.gff",
                "DC3000WT_SMRT_m6A.gff",
            ]
        )

    out_dir = DATA_DIR / "zenodo_15165726"
    tasks = []
    for k in keys:
        assert_not_vault(k)
        f = file_map[k]
        chk = f["checksum"].split("md5:")[-1] if f.get("checksum", "").startswith("md5:") else None
        # Normalize Greek delta filename safely on local disk while keeping exact mapping
        safe_name = k.replace("\u2206", "d")
        tasks.append((f["url"], out_dir / safe_name, chk))

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(download_one, u, p, m) for u, p, m in tasks]
        for f in concurrent.futures.as_completed(futs):
            res = f.result()
            results.append(res)
            print(f"  [zenodo_15165726] {res}")
    return results


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["all", "refseq", "geo", "p1"], default="all")
    args = ap.parse_args()

    verif = json.loads(VERIF_JSON.read_text(encoding="utf-8"))
    log: dict[str, Any] = {}
    if args.only in ("all", "refseq"):
        print("[CP0] Fetching RefSeq null & DEV/VAL_DEV reference genomes...")
        log["refseq"] = fetch_refseq(verif)
    if args.only in ("all", "geo"):
        print("[CP0] Fetching Pillar 2 GEO datasets (VAULT_FINAL excluded)...")
        log["geo"] = fetch_geo_p2(verif)
    if args.only in ("all", "p1"):
        print("[CP0] Fetching Pillar 1 Zenodo 15165726 DEV/VAL_DEV files (VAULT_FINAL excluded)...")
        log["zenodo_15165726"] = fetch_zenodo_p1(verif, include_val=True)

    # CP0 stand-in addition: write a staged-data manifest (status per file incl. Zenodo MD5 re-check on
    # cached files, local inventory, total bytes, and a scan for VAULT_FINAL file names).
    inventory = sorted(
        ({"path": str(p.relative_to(REPO_ROOT)), "bytes": p.stat().st_size} for p in DATA_DIR.rglob("*") if p.is_file() and "weft_target" not in p.parts and "cache" not in p.parts),
        key=lambda x: x["path"],
    )
    vault_hits = [x["path"] for x in inventory if any(t in x["path"] for t in VAULT_FORBIDDEN_SUBSTRINGS)]
    manifest = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "fetch_results": log,
        "n_failed": sum(1 for v in log.values() for r in v if r.get("status") == "failed"),
        "inventory": inventory,
        "total_bytes": sum(x["bytes"] for x in inventory),
        "vault_named_files_present": vault_hits,
    }
    (REPO_ROOT / "results" / "cp0_fetch_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[CP0] staged {len(inventory)} files, {manifest['total_bytes'] / 1e9:.2f} GB, failed={manifest['n_failed']}, vault-named files={vault_hits}")


if __name__ == "__main__":
    main()
