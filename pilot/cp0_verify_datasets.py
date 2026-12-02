#!/usr/bin/env python3
"""CP0 live dataset verification script for WEFT-Microbe (Steer 5 & META_PLAN §3.7.5).

Queries live APIs/endpoints (Zenodo REST API, NCBI GEO text/FTP, NCBI RefSeq FTP)
to verify accession existence, actual biological content (organisms, assays, samples),
file formats, byte sizes, and measured download throughput (MB/s on bounded sample reads).

Writes:
  - results/cp0_dataset_verification.json
  - results/cp0_dataset_verification.md

Never downloads full multi-GB archives; throughput tests read at most 1 MiB per file.
"""

from __future__ import annotations

import json
import re
import ssl
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "cp0_dataset_verification.json"
OUT_MD = RESULTS_DIR / "cp0_dataset_verification.md"

USER_AGENT = "weft-microbe-cp0-verify/1.0 (https://github.com/ojr-projects/weft-microbe)"
SAMPLE_BYTES = 512 * 1024  # 512 KiB bounded throughput probe
TIMEOUT_SEC = 30

ZENODO_CANDIDATES = [
    ("15165726", "Pillar 1 candidate: 6mA bacterial benchmark (native + WGA + KO + PacBio)"),
    ("10964193", "Pillar 1 candidate: Nanomotif benchmark assemblies/bins/calls"),
]

GEO_CANDIDATES = [
    ("GSE95211", "Pillar 2 candidate: Lalanne et al. 2018 Rend-seq cross-species atlas"),
    ("GSE188366", "Pillar 2 candidate: Babitzke lab B. subtilis Term-seq (WT/rho/nusA/nusG)"),
    ("GSE154522", "Pillar 2 candidate: Babitzke lab B. subtilis Term-seq (NusA/NusG)"),
    ("GSE147611", "Legacy blueprint check (expected non-Term-seq RNET-seq — verify to drop)"),
    ("GSE67058", "Pillar 2 candidate check: Dar et al. Term-seq"),
    ("GSE109766", "Pillar 2 candidate check: Bacterial Term-seq"),
]

# NCBI RefSeq reference genomes for CP0 real-genome null panel (strictly disjoint from vault)
REFSEQ_CANDIDATES = [
    (
        "Streptomyces_coelicolor_A3_2",
        "GCF_000203835.1_ASM20383v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/203/835/GCF_000203835.1_ASM20383v1/",
        "~72% GC high-GC null anchor",
    ),
    (
        "Escherichia_coli_K12_MG1655",
        "GCF_000005845.2_ASM584v2",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/",
        "~51% GC mid-GC null + DEV reference",
    ),
    (
        "Bacillus_subtilis_168",
        "GCF_000009045.1_ASM904v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/045/GCF_000009045.1_ASM904v1/",
        "~43.5% GC mid-low GC null + DEV/VAL reference",
    ),
    (
        "Clostridioides_difficile_630",
        "GCF_000009205.2_ASM920v2",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/205/GCF_000009205.2_ASM920v2/",
        "~29% GC low-GC null anchor",
    ),
    (
        "Mycoplasma_capricolum_ATCC_27343",
        "GCF_000012765.1_ASM1276v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/765/GCF_000012765.1_ASM1276v1/",
        "~24% GC extreme low-GC null anchor",
    ),
]


def _make_req(url: str, headers: dict[str, str] | None = None, method: str = "GET") -> urllib.request.Request:
    hdrs = {"User-Agent": USER_AGENT}
    if headers:
        hdrs.update(headers)
    return urllib.request.Request(url, headers=hdrs, method=method)


def fetch_text(url: str) -> tuple[int, str]:
    req = _make_req(url)
    with urllib.request.urlopen(req, timeout=TIMEOUT_SEC) as resp:
        data = resp.read()
        return resp.status, data.decode("utf-8", errors="replace")


def fetch_json(url: str) -> tuple[int, Any]:
    status, text = fetch_text(url)
    return status, json.loads(text)


def probe_throughput(url: str, max_bytes: int = SAMPLE_BYTES) -> dict[str, Any]:
    """Measure live download speed by reading up to max_bytes."""
    req = _make_req(url, headers={"Range": f"bytes=0-{max_bytes - 1}"})
    t0 = time.monotonic()
    total = 0
    status = None
    content_length = None
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT_SEC) as resp:
            status = resp.status
            cl = resp.headers.get("Content-Length")
            cr = resp.headers.get("Content-Range")
            if cr and "/" in cr:
                try:
                    content_length = int(cr.split("/")[-1])
                except ValueError:
                    pass
            elif cl:
                try:
                    content_length = int(cl)
                except ValueError:
                    pass
            while total < max_bytes:
                chunk = resp.read(min(65536, max_bytes - total))
                if not chunk:
                    break
                total += len(chunk)
        dt = max(time.monotonic() - t0, 1e-6)
        return {
            "ok": True,
            "http_status": status,
            "bytes_read": total,
            "total_size_bytes": content_length,
            "elapsed_sec": round(dt, 3),
            "throughput_mb_s": round((total / (1024 * 1024)) / dt, 3),
        }
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": str(exc)}


def verify_zenodo(record_id: str, note: str) -> dict[str, Any]:
    api_url = f"https://zenodo.org/api/records/{record_id}"
    out: dict[str, Any] = {"record_id": record_id, "api_url": api_url, "note": note}
    try:
        status, rec = fetch_json(api_url)
        meta = rec.get("metadata", {})
        files = rec.get("files", [])
        file_list = []
        total_bytes = 0
        for f in files:
            sz = int(f.get("size", 0))
            total_bytes += sz
            dl_url = f.get("links", {}).get("self") or f.get("links", {}).get("download")
            file_list.append(
                {
                    "key": f.get("key"),
                    "size_bytes": sz,
                    "size_mb": round(sz / (1024 * 1024), 3),
                    "checksum": f.get("checksum"),
                    "url": dl_url,
                }
            )
        # Strip HTML tags from description for concise logging
        raw_desc = meta.get("description", "")
        clean_desc = re.sub(r"<[^>]+>", " ", raw_desc)
        clean_desc = re.sub(r"\s+", " ", clean_desc).strip()

        # Probe throughput on the first file >= 64 KiB (or first file)
        probe_target = None
        for f in file_list:
            if f["url"] and f["size_bytes"] >= 65536:
                probe_target = f
                break
        if probe_target is None and file_list and file_list[0]["url"]:
            probe_target = file_list[0]

        throughput = probe_throughput(probe_target["url"]) if probe_target else None
        out.update(
            {
                "ok": True,
                "http_status": status,
                "doi": rec.get("doi"),
                "title": meta.get("title"),
                "publication_date": meta.get("publication_date"),
                "description_excerpt": clean_desc[:800],
                "n_files": len(file_list),
                "total_size_mb": round(total_bytes / (1024 * 1024), 2),
                "files": file_list,
                "throughput_probe_file": probe_target["key"] if probe_target else None,
                "throughput_probe": throughput,
            }
        )
    except Exception as exc:  # noqa: BLE001
        out.update({"ok": False, "error": str(exc)})
    return out


def _geo_prefix(acc: str) -> str:
    num = acc.replace("GSE", "")
    if len(num) <= 3:
        return "GSEnnn"
    return "GSE" + num[:-3] + "nnn"


def verify_geo(acc: str, note: str) -> dict[str, Any]:
    self_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=quick"
    gsm_url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief"
    suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{_geo_prefix(acc)}/{acc}/suppl/"
    out: dict[str, Any] = {"accession": acc, "note": note, "self_url": self_url, "suppl_url": suppl_url}
    try:
        status, text = fetch_text(self_url)
        title = ""
        summary_lines: list[str] = []
        design_lines: list[str] = []
        organisms: set[str] = set()
        suppl_files_meta: list[str] = []
        sample_ids: list[str] = []
        for line in text.splitlines():
            if line.startswith("!Series_title = "):
                title = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Series_summary = "):
                summary_lines.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_overall_design = "):
                design_lines.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_supplementary_file = "):
                suppl_files_meta.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_sample_id = "):
                sample_ids.append(line.split(" = ", 1)[1].strip())

        # Fetch brief GSM titles & organisms
        _, gsm_text = fetch_text(gsm_url)
        samples: list[dict[str, str]] = []
        cur: dict[str, str] = {}
        for line in gsm_text.splitlines():
            if line.startswith("^SAMPLE = "):
                if cur:
                    samples.append(cur)
                cur = {"gsm": line.split(" = ", 1)[1].strip()}
            elif line.startswith("!Sample_title = "):
                cur["title"] = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Sample_organism_ch1 = "):
                org = line.split(" = ", 1)[1].strip()
                cur["organism"] = org
                organisms.add(org)
            elif line.startswith("!Sample_supplementary_file"):
                val = line.split(" = ", 1)[1].strip()
                cur.setdefault("suppl", "")
                cur["suppl"] = (cur["suppl"] + "; " + val).strip("; ")
        if cur:
            samples.append(cur)

        # List FTP suppl directory
        ftp_files: list[dict[str, Any]] = []
        throughput = None
        probe_file = None
        try:
            _, dir_html = fetch_text(suppl_url)
            for m in re.finditer(r'href="([^"?/][^"]+)"[^>]*>[^<]+</a>\s+\S+\s+\S+\s+(\S+)', dir_html):
                fname, sz_str = m.group(1), m.group(2)
                ftp_files.append({"name": fname, "size_display": sz_str, "url": suppl_url + fname})
            # Probe throughput on first .tar or .gz or .txt file
            for f in ftp_files:
                if f["name"].endswith((".tar", ".gz", ".txt", ".tsv", ".bed", ".wig")):
                    probe_file = f["name"]
                    throughput = probe_throughput(f["url"])
                    break
        except Exception as ftp_exc:  # noqa: BLE001
            ftp_files = [{"error": str(ftp_exc)}]

        out.update(
            {
                "ok": True,
                "http_status": status,
                "title": title,
                "organisms": sorted(organisms),
                "n_samples": len(sample_ids),
                "summary": " ".join(summary_lines)[:800],
                "overall_design": " ".join(design_lines)[:500],
                "series_suppl_meta": suppl_files_meta,
                "ftp_suppl_files": ftp_files,
                "sample_preview": samples[:30],
                "throughput_probe_file": probe_file,
                "throughput_probe": throughput,
            }
        )
    except Exception as exc:  # noqa: BLE001
        out.update({"ok": False, "error": str(exc)})
    return out


def verify_refseq(label: str, asm_name: str, base_url: str, role: str) -> dict[str, Any]:
    fna_url = f"{base_url}{asm_name}_genomic.fna.gz"
    gff_url = f"{base_url}{asm_name}_genomic.gff.gz"
    out: dict[str, Any] = {
        "label": label,
        "assembly": asm_name,
        "role": role,
        "fna_url": fna_url,
        "gff_url": gff_url,
    }
    try:
        fna_probe = probe_throughput(fna_url, max_bytes=256 * 1024)
        gff_probe = probe_throughput(gff_url, max_bytes=128 * 1024)
        out.update(
            {
                "ok": bool(fna_probe.get("ok") and gff_probe.get("ok")),
                "fna_probe": fna_probe,
                "gff_probe": gff_probe,
            }
        )
    except Exception as exc:  # noqa: BLE001
        out.update({"ok": False, "error": str(exc)})
    return out


def write_markdown(report: dict[str, Any]) -> None:
    lines: list[str] = [
        "# CP0 Live Dataset Verification Report (`weft-microbe`)",
        "",
        f"- **Generated (UTC):** `{report['generated_utc']}`",
        f"- **Generator Script:** `pilot/cp0_verify_datasets.py`",
        "",
        "## 1. Zenodo Candidates (Pillar 1 — Methylation & Basecaller Audit)",
        "",
    ]
    for z in report["zenodo"]:
        lines.append(f"### Zenodo `{z['record_id']}` — {z.get('title', 'FAILED')}")
        lines.append(f"- **Status:** `{'OK' if z.get('ok') else 'FAIL'}` | **DOI:** `{z.get('doi')}` | **Files:** `{z.get('n_files')}` | **Total Size:** `{z.get('total_size_mb')} MB`")
        if z.get("throughput_probe"):
            tp = z["throughput_probe"]
            lines.append(f"- **Throughput probe (`{z.get('throughput_probe_file')}`):** `{tp.get('throughput_mb_s')} MB/s` (HTTP `{tp.get('http_status')}`, `{tp.get('bytes_read')}` bytes in `{tp.get('elapsed_sec')}s`)")
        if z.get("description_excerpt"):
            lines.append(f"- **Description excerpt:** {z['description_excerpt'][:400]}")
        if z.get("files"):
            lines.append("")
            lines.append("| File | Size (MB) | Checksum |")
            lines.append("|---|---:|---|")
            for f in z["files"][:25]:
                lines.append(f"| `{f['key']}` | {f['size_mb']} | `{f['checksum']}` |")
            if len(z["files"]) > 25:
                lines.append(f"| *(+{len(z['files']) - 25} more files)* | | |")
        lines.append("")

    lines.append("## 2. NCBI GEO Candidates (Pillar 2 — Bacterial RNA 3'-End Structure & Termination)")
    lines.append("")
    for g in report["geo"]:
        lines.append(f"### `{g['accession']}` — {g.get('title', 'FAILED')}")
        lines.append(f"- **Status:** `{'OK' if g.get('ok') else 'FAIL'}` | **Samples:** `{g.get('n_samples')}` | **Organisms:** {', '.join(g.get('organisms', []))}")
        if g.get("throughput_probe"):
            tp = g["throughput_probe"]
            lines.append(f"- **Throughput probe (`{g.get('throughput_probe_file')}`):** `{tp.get('throughput_mb_s')} MB/s` (HTTP `{tp.get('http_status')}`, total `{tp.get('total_size_bytes')}` bytes)")
        if g.get("summary"):
            lines.append(f"- **Summary:** {g['summary'][:400]}")
        if g.get("ftp_suppl_files"):
            fnames = [f"`{x.get('name')}` ({x.get('size_display')})" for x in g["ftp_suppl_files"][:10] if "name" in x]
            lines.append(f"- **FTP Suppl files:** {', '.join(fnames) if fnames else str(g['ftp_suppl_files'])}")
        if g.get("sample_preview"):
            lines.append("")
            lines.append("| GSM | Organism | Title |")
            lines.append("|---|---|---|")
            for s in g["sample_preview"][:20]:
                lines.append(f"| `{s.get('gsm','')}` | {s.get('organism','')} | {s.get('title','')} |")
            if g.get("n_samples", 0) > 20:
                lines.append(f"| *(+{g['n_samples'] - 20} more samples)* | | |")
        lines.append("")

    lines.append("## 3. NCBI RefSeq Genomes (CP0 Real-Genome Null Panel)")
    lines.append("")
    lines.append("| Species | Assembly | Role | FASTA Size (MB) | FASTA Speed (MB/s) | GFF Size (MB) | Status |")
    lines.append("|---|---|---|---:|---:|---:|---|")
    for r in report["refseq"]:
        fp = r.get("fna_probe", {})
        gp = r.get("gff_probe", {})
        f_mb = round((fp.get("total_size_bytes") or 0) / (1024 * 1024), 2)
        g_mb = round((gp.get("total_size_bytes") or 0) / (1024 * 1024), 2)
        lines.append(
            f"| `{r['label']}` | `{r['assembly']}` | {r['role']} | {f_mb} | {fp.get('throughput_mb_s')} | {g_mb} | `{'OK' if r.get('ok') else 'FAIL'}` |"
        )
    lines.append("")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    # Ensure default SSL context works on macOS
    ssl._create_default_https_context = ssl.create_default_context

    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zenodo": [],
        "geo": [],
        "refseq": [],
    }

    print("[CP0] Verifying Zenodo candidates...")
    for rec_id, note in ZENODO_CANDIDATES:
        res = verify_zenodo(rec_id, note)
        report["zenodo"].append(res)
        print(f"  Zenodo {rec_id}: ok={res.get('ok')} files={res.get('n_files')} total_mb={res.get('total_size_mb')}")

    print("[CP0] Verifying GEO candidates...")
    for acc, note in GEO_CANDIDATES:
        res = verify_geo(acc, note)
        report["geo"].append(res)
        print(f"  GEO {acc}: ok={res.get('ok')} samples={res.get('n_samples')} orgs={res.get('organisms')}")

    print("[CP0] Verifying RefSeq null-panel reference genomes...")
    for label, asm, url, role in REFSEQ_CANDIDATES:
        res = verify_refseq(label, asm, url, role)
        report["refseq"].append(res)
        print(f"  RefSeq {label}: ok={res.get('ok')}")

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    write_markdown(report)
    print(f"[CP0] Wrote {OUT_JSON} and {OUT_MD}")


if __name__ == "__main__":
    main()
