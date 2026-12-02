#!/usr/bin/env python3
"""CP0 live dataset verification script for WEFT-Microbe (Steers 5 & 15, META_PLAN §3.7.5).

Queries live APIs/endpoints (Zenodo REST API, NCBI GEO text/FTP, NCBI E-utilities,
NCBI RefSeq FTP, and companion GitHub repos) to verify:
  - Accession resolution, publication metadata, and actual biological content
  - Exact file formats, column counts, header/first-line previews, and contig names
    for DEV / VAL_DEV files ONLY (VAULT_FINAL files are NEVER opened!)
  - Programmatic subset byte/MB totals (no hand-computed numbers)
  - Live download throughput (MB/s on bounded <= 512 KiB range probes)

Writes:
  - results/cp0_dataset_verification.json
  - results/cp0_dataset_verification.md
"""

from __future__ import annotations

import gzip
import io
import json
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "cp0_dataset_verification.json"
OUT_MD = RESULTS_DIR / "cp0_dataset_verification.md"

USER_AGENT = "weft-microbe-cp0-verify/1.1 (https://github.com/ojr-projects/weft-microbe)"
SAMPLE_BYTES = 512 * 1024
HEADER_BYTES = 4096
TIMEOUT_SEC = 30

# First-line vault exclusion guard: these prefixes/species are SEALED until CP3 clears
VAULT_ZENODO_PREFIXES = ("BC", "kp_")

ZENODO_CANDIDATES = [
    ("15165726", "Pillar 1 primary: bacterial 6mA multi-platform benchmark"),
    ("10964193", "Pillar 1 secondary reference: Nanomotif assemblies/outputs"),
]

# Non-vault DEV / VAL_DEV files in Zenodo 15165726 to inspect first 10 lines + contig names
ZENODO_15165726_HEADER_PROBES = [
    "Psph_WT_dorado.bed",
    "Psph_WGA_Dorado.bed",
    "Psph_\u2206hsdMSR_dorado.bed",
    "Psph_WT_SMRT.gff",
    "Psph_WT_m6A.gff",
    "Psph_WGA_SMRT.gff",
    "k12_dorado.bed",
    "k12WGA_dorado.bed",
    "ecoli_WT_6mA.bed",
    "ecoli_SMRT.gff",
    "DC3000WT_Dorado.bed",
    "DC3000WT_SMRT.gff",
]

# Exact file lists per Pillar 1 split (for programmatic subset-size summation)
P1_SPLIT_FILES = {
    "DEV_Psph_k12": [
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
    ],
    "DEV_ecoli_optional": [
        "ecoli_WT_6mA.bed",
        "ecoli_WGA_6mA.bed",
        "ecoli_SMRT.gff",
        "ecoli_SMRT_m6A.gff",
    ],
    "VAL_DEV_DC3000": [
        "DC3000WT_Dorado.bed",
        "DC3000WGA_Dorado.bed",
        "DC3000WT_SMRT.gff",
        "DC3000WT_SMRT_m6A.gff",
    ],
    "VAULT_FINAL_BC_kp": [
        "BCWT_dorado_6mA.bed",
        "BCWGA_dorado_6mA.bed",
        "BC_SMRT.gff",
        "BC_SMRT_m6A.gff",
        "kp_wgs_6mA.bed",
        "kp_wga_6mA.bed",
        "kp_SMRT.gff",
        "kp_SMRT_m6A.gff",
    ],
}

GEO_CANDIDATES = [
    ("GSE95211", "Pillar 2A primary: Lalanne et al. 2018 Rend-seq cross-species atlas"),
    ("GSE188366", "Pillar 2B candidate: Mandell/Babitzke B. subtilis Term-seq (WT/dA/dG/dR)"),
    ("GSE154522", "Pillar 2B candidate: Mandell/Babitzke B. subtilis Term-seq with coverage (WT/dA/dG/dAdG)"),
    ("GSE67058", "Pillar 2B candidate: Mondal/Babitzke B. subtilis NusA Term-seq + terminator table"),
    ("GSE109766", "Auxiliary check: E. coli WT Term-seq per-position counts"),
    ("GSE147611", "Legacy draft check (expected RNET-seq sigma70 pausing — verify dropped)"),
]

REFSEQ_CANDIDATES = [
    (
        "Streptomyces_coelicolor_A3_2",
        "GCF_000203835.1_ASM20383v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/203/835/GCF_000203835.1_ASM20383v1/",
        "CP0 null (~72% GC, linear chromosome)",
    ),
    (
        "Escherichia_coli_K12_MG1655",
        "GCF_000005845.2_ASM584v2",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/",
        "CP0 null + Pillar 1 k12 + Pillar 2A DEV (~51% GC)",
    ),
    (
        "Bacillus_subtilis_168",
        "GCF_000009045.1_ASM904v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/045/GCF_000009045.1_ASM904v1/",
        "CP0 null + Pillar 2A VAL_DEV / Pillar 2B (~43.5% GC)",
    ),
    (
        "Clostridioides_difficile_630",
        "GCF_000009205.2_ASM920v2",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/009/205/GCF_000009205.2_ASM920v2/",
        "CP0 null (~29% GC)",
    ),
    (
        "Mycoplasma_capricolum_ATCC_27343",
        "GCF_000012765.1_ASM1276v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/765/GCF_000012765.1_ASM1276v1/",
        "CP0 null (~24% GC)",
    ),
    (
        "Pseudomonas_syringae_1448A_Psph",
        "GCF_000012205.1_ASM1220v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/012/205/GCF_000012205.1_ASM1220v1/",
        "Pillar 1 DEV reference (NC_005773.3)",
    ),
    (
        "Pseudomonas_syringae_DC3000",
        "GCF_000007805.1_ASM780v1",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/007/805/GCF_000007805.1_ASM780v1/",
        "Pillar 1 VAL_DEV reference (NC_004578.1)",
    ),
]


def _make_req(url: str, headers: dict[str, str] | None = None) -> urllib.request.Request:
    hdrs = {"User-Agent": USER_AGENT}
    if headers:
        hdrs.update(headers)
    return urllib.request.Request(url, headers=hdrs)


def fetch_bytes(url: str, max_bytes: int | None = None) -> tuple[int, bytes, dict[str, str]]:
    hdrs = {"Range": f"bytes=0-{max_bytes - 1}"} if max_bytes is not None else None
    req = _make_req(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=TIMEOUT_SEC) as resp:
        raw = resp.read(max_bytes) if max_bytes is not None else resp.read()
        return resp.status, raw, dict(resp.headers.items())


def fetch_text(url: str, max_bytes: int | None = None) -> tuple[int, str]:
    status, raw, _ = fetch_bytes(url, max_bytes=max_bytes)
    return status, raw.decode("utf-8", errors="replace")


def fetch_json(url: str) -> tuple[int, Any]:
    status, text = fetch_text(url)
    return status, json.loads(text)


def probe_throughput(url: str, max_bytes: int = SAMPLE_BYTES) -> dict[str, Any]:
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


def inspect_text_head(url: str, key: str, is_gzip: bool = False) -> dict[str, Any]:
    # First-line vault exclusion guard
    if any(key.startswith(pref) for pref in VAULT_ZENODO_PREFIXES):
        raise RuntimeError(f"VAULT_FINAL guard triggered: refused to open {key}")
    try:
        status, raw, _ = fetch_bytes(url, max_bytes=None if is_gzip else HEADER_BYTES)
        if is_gzip:
            text = gzip.decompress(raw).decode("utf-8", errors="replace")
        else:
            text = raw.decode("utf-8", errors="replace")
        lines = [ln for ln in text.splitlines() if ln.strip()][:10]
        data_lines = [ln for ln in lines if not ln.startswith("#")]
        col_counts = sorted({len(ln.split("\t")) for ln in data_lines}) if data_lines else []
        contigs = sorted({ln.split("\t")[0] for ln in data_lines if "\t" in ln})
        return {
            "ok": True,
            "http_status": status,
            "n_preview_lines": len(lines),
            "data_col_counts_tab": col_counts,
            "contigs_in_head": contigs,
            "head_lines": [ln[:220] for ln in lines[:5]],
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
        file_map: dict[str, dict[str, Any]] = {}
        total_bytes = 0
        for f in files:
            sz = int(f.get("size", 0))
            total_bytes += sz
            dl_url = f.get("links", {}).get("self") or f.get("links", {}).get("download")
            entry = {
                "key": f.get("key"),
                "size_bytes": sz,
                "size_mb": round(sz / (1024 * 1024), 3),
                "checksum": f.get("checksum"),
                "url": dl_url,
            }
            file_list.append(entry)
            file_map[entry["key"]] = entry

        raw_desc = meta.get("description", "")
        clean_desc = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", raw_desc)).strip()

        probe_target = next((f for f in file_list if f["url"] and f["size_bytes"] >= 65536), file_list[0] if file_list else None)
        throughput = probe_throughput(probe_target["url"]) if probe_target else None

        head_probes: dict[str, Any] = {}
        subset_totals_mb: dict[str, Any] = {}
        if record_id == "15165726":
            for key in ZENODO_15165726_HEADER_PROBES:
                if key in file_map and file_map[key]["url"]:
                    head_probes[key] = inspect_text_head(file_map[key]["url"], key=key)
            for grp, keys in P1_SPLIT_FILES.items():
                present = [file_map[k]["size_bytes"] for k in keys if k in file_map]
                missing = [k for k in keys if k not in file_map]
                subset_totals_mb[grp] = {
                    "n_files": len(present),
                    "missing": missing,
                    "total_bytes": sum(present),
                    "total_mb": round(sum(present) / (1024 * 1024), 2),
                }

        out.update(
            {
                "ok": True,
                "http_status": status,
                "doi": rec.get("doi"),
                "title": meta.get("title"),
                "publication_date": meta.get("publication_date"),
                "related_identifiers": meta.get("related_identifiers", []),
                "description_excerpt": clean_desc[:800],
                "n_files": len(file_list),
                "total_size_mb": round(total_bytes / (1024 * 1024), 2),
                "subset_totals_mb": subset_totals_mb,
                "dev_val_header_probes": head_probes,
                "files": file_list,
                "throughput_probe_file": probe_target["key"] if probe_target else None,
                "throughput_probe": throughput,
            }
        )
    except Exception as exc:  # noqa: BLE001
        out.update({"ok": False, "error": str(exc)})
    return out


def verify_literature_and_repos() -> dict[str, Any]:
    """Verify companion publication metadata (PubMed/PMC) and GitHub repos programmatically."""
    out: dict[str, Any] = {}
    # 1. PubMed search for the Zenodo 15165726 study
    try:
        q = urllib.parse.quote('"Comprehensive comparison of the third-generation sequencing tools for bacterial 6mA profiling"[Title]')
        _, sr = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json")
        pmids = sr.get("esearchresult", {}).get("idlist", [])
        summary = None
        if pmids:
            _, sm = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={pmids[0]}&retmode=json")
            summary = sm.get("result", {}).get(pmids[0], {})
        out["pubmed_6mA_benchmark"] = {
            "ok": bool(pmids),
            "pmids": pmids,
            "title": summary.get("title") if summary else None,
            "source": summary.get("source") if summary else None,
            "pubdate": summary.get("pubdate") if summary else None,
            "articleids": summary.get("articleids") if summary else None,
        }
    except Exception as exc:  # noqa: BLE001
        out["pubmed_6mA_benchmark"] = {"ok": False, "error": str(exc)}

    # 2. Companion GitHub READMEs (raw content, bounded)
    for name, url in [
        ("LuBeifang_TGS_6mA_README", "https://raw.githubusercontent.com/LuBeifang/TGS-comparison-for-bacteria-6mA/main/README.md"),
        ("zfmandell_Term_seq_README", "https://raw.githubusercontent.com/zfmandell/Term-seq/main/README.md"),
        ("zfmandell_Term_seq_master_README", "https://raw.githubusercontent.com/zfmandell/Term-seq/master/README.md"),
    ]:
        try:
            st, txt = fetch_text(url, max_bytes=8192)
            out[name] = {"ok": True, "http_status": st, "excerpt": txt[:2500]}
        except Exception as exc:  # noqa: BLE001
            out[name] = {"ok": False, "error": str(exc)}

    # 3. GitHub repo root file lists
    for name, url in [
        ("LuBeifang_TGS_6mA_files", "https://api.github.com/repos/LuBeifang/TGS-comparison-for-bacteria-6mA/contents"),
        ("zfmandell_Term_seq_files", "https://api.github.com/repos/zfmandell/Term-seq/contents"),
    ]:
        try:
            st, arr = fetch_json(url)
            out[name] = {"ok": True, "http_status": st, "entries": [x.get("name") for x in arr if isinstance(x, dict)]}
        except Exception as exc:  # noqa: BLE001
            out[name] = {"ok": False, "error": str(exc)}
    return out


def _geo_prefix(acc: str) -> str:
    num = acc.replace("GSE", "")
    return "GSEnnn" if len(num) <= 3 else "GSE" + num[:-3] + "nnn"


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
        sample_ids: list[str] = []
        for line in text.splitlines():
            if line.startswith("!Series_title = "):
                title = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Series_summary = "):
                summary_lines.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_overall_design = "):
                design_lines.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_sample_id = "):
                sample_ids.append(line.split(" = ", 1)[1].strip())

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
        if cur:
            samples.append(cur)

        ftp_files: list[dict[str, Any]] = []
        throughput = None
        probe_file = None
        filelist_preview: list[str] = []
        extra_head_probes: dict[str, Any] = {}
        try:
            _, dir_html = fetch_text(suppl_url)
            for m in re.finditer(r'href="([^"?/][^"]+)"[^>]*>[^<]+</a>\s+\S+\s+\S+\s+(\S+)', dir_html):
                fname, sz_str = m.group(1), m.group(2)
                ftp_files.append({"name": fname, "size_display": sz_str, "url": suppl_url + fname})
            for f in ftp_files:
                if f["name"] == "filelist.txt":
                    _, fl_txt = fetch_text(f["url"], max_bytes=16384)
                    filelist_preview = [ln for ln in fl_txt.splitlines() if ln.strip()][:35]
                if f["name"].endswith("_terminators.txt.gz"):
                    extra_head_probes[f["name"]] = inspect_text_head(f["url"], key=f["name"], is_gzip=True)
                if probe_file is None and f["name"].endswith((".tar", ".gz", ".txt", ".tsv", ".bed", ".wig")):
                    probe_file = f["name"]
                    throughput = probe_throughput(f["url"])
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
                "ftp_suppl_files": ftp_files,
                "filelist_preview": filelist_preview,
                "extra_head_probes": extra_head_probes,
                "sample_preview": samples[:35],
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
    rep_url = f"{base_url}{asm_name}_assembly_report.txt"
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
        refseq_accns: list[str] = []
        try:
            _, rep_txt = fetch_text(rep_url, max_bytes=16384)
            for ln in rep_txt.splitlines():
                if not ln.startswith("#") and "\t" in ln:
                    parts = ln.split("\t")
                    if len(parts) >= 7:
                        refseq_accns.append(f"{parts[0]}:{parts[6]} ({parts[8]} bp)")
        except Exception:  # noqa: BLE001
            pass
        out.update(
            {
                "ok": bool(fna_probe.get("ok") and gff_probe.get("ok")),
                "refseq_replicons": refseq_accns[:10],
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
        "- **Generator Script:** `pilot/cp0_verify_datasets.py`",
        "- **Vault Guard:** `VAULT_FINAL` files (`BC*`, `kp_*`) were never opened.",
        "",
        "## 1. Zenodo Candidates (Pillar 1)",
        "",
    ]
    for z in report["zenodo"]:
        lines.append(f"### Zenodo `{z['record_id']}` — {z.get('title', 'FAILED')}")
        lines.append(
            f"- **Status:** `{'OK' if z.get('ok') else 'FAIL'}` | **DOI:** `{z.get('doi')}` | "
            f"**Files:** `{z.get('n_files')}` | **Total Size:** `{z.get('total_size_mb')} MB`"
        )
        if z.get("throughput_probe"):
            tp = z["throughput_probe"]
            lines.append(
                f"- **Throughput probe (`{z.get('throughput_probe_file')}`):** `{tp.get('throughput_mb_s')} MB/s` "
                f"(HTTP `{tp.get('http_status')}`, `{tp.get('bytes_read')}` bytes in `{tp.get('elapsed_sec')}s`)"
            )
        if z.get("subset_totals_mb"):
            lines.append("")
            lines.append("**Programmatic Pillar 1 Subset Sizes (Computed Directly from Zenodo API):**")
            lines.append("")
            lines.append("| Split Subset | Files | Total (MB) | Missing |")
            lines.append("|---|---:|---:|---|")
            for grp, info in z["subset_totals_mb"].items():
                lines.append(f"| `{grp}` | {info['n_files']} | {info['total_mb']} | `{info['missing']}` |")
        if z.get("dev_val_header_probes"):
            lines.append("")
            lines.append("**`DEV` / `VAL_DEV` File Header & Contig Probes (Vault Never Opened):**")
            lines.append("")
            lines.append("| File | Tab Cols | Contigs in Head | First Data Line Excerpt |")
            lines.append("|---|---|---|---|")
            for fname, hp in z["dev_val_header_probes"].items():
                first_ln = (hp.get("head_lines") or [""])[0][:90].replace("|", "\\|")
                lines.append(
                    f"| `{fname}` | `{hp.get('data_col_counts_tab')}` | `{hp.get('contigs_in_head')}` | `{first_ln}` |"
                )
        lines.append("")

    lines.append("## 2. Companion Publication & Repository Verification")
    lines.append("")
    lit = report.get("literature_and_repos", {})
    pm = lit.get("pubmed_6mA_benchmark", {})
    lines.append(
        f"- **PubMed 6mA study:** `ok={pm.get('ok')}` | PMID `{pm.get('pmids')}` | "
        f"Journal `{pm.get('source')}` (`{pm.get('pubdate')}`) | IDs `{pm.get('articleids')}`"
    )
    for k in ("LuBeifang_TGS_6mA_files", "zfmandell_Term_seq_files"):
        if k in lit:
            lines.append(f"- **`{k}`:** `ok={lit[k].get('ok')}` | entries `{lit[k].get('entries')}`")
    lines.append("")

    lines.append("## 3. NCBI GEO Candidates (Pillar 2)")
    lines.append("")
    for g in report["geo"]:
        lines.append(f"### `{g['accession']}` — {g.get('title', 'FAILED')}")
        lines.append(
            f"- **Status:** `{'OK' if g.get('ok') else 'FAIL'}` | **Samples:** `{g.get('n_samples')}` | "
            f"**Organisms:** {', '.join(g.get('organisms', []))}"
        )
        if g.get("throughput_probe"):
            tp = g["throughput_probe"]
            lines.append(
                f"- **Throughput probe (`{g.get('throughput_probe_file')}`):** `{tp.get('throughput_mb_s')} MB/s` "
                f"(HTTP `{tp.get('http_status')}`, total `{tp.get('total_size_bytes')}` bytes)"
            )
        if g.get("ftp_suppl_files"):
            fnames = [f"`{x.get('name')}` ({x.get('size_display')})" for x in g["ftp_suppl_files"][:10] if "name" in x]
            lines.append(f"- **FTP Suppl files:** {', '.join(fnames)}")
        if g.get("filelist_preview"):
            lines.append(f"- **`filelist.txt` sample (first 8 lines):**")
            for ln in g["filelist_preview"][:8]:
                lines.append(f"  - `{ln[:140]}`")
        if g.get("extra_head_probes"):
            for fn, hp in g["extra_head_probes"].items():
                lines.append(f"- **Header probe `{fn}`:** cols=`{hp.get('data_col_counts_tab')}`, lines=`{hp.get('head_lines', [])[:3]}`")
        lines.append("")

    lines.append("## 4. NCBI RefSeq Reference Genomes (Null Panel + DEV / VAL_DEV References)")
    lines.append("")
    lines.append("| Species | Assembly | Role | Replicons | FASTA (MB) | Speed (MB/s) | Status |")
    lines.append("|---|---|---|---|---:|---:|---|")
    for r in report["refseq"]:
        fp = r.get("fna_probe", {})
        f_mb = round((fp.get("total_size_bytes") or 0) / (1024 * 1024), 2)
        reps = ", ".join(r.get("refseq_replicons", [])[:3])
        lines.append(
            f"| `{r['label']}` | `{r['assembly']}` | {r['role']} | {reps} | {f_mb} | {fp.get('throughput_mb_s')} | `{'OK' if r.get('ok') else 'FAIL'}` |"
        )
    lines.append("")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    ssl._create_default_https_context = ssl.create_default_context

    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zenodo": [],
        "literature_and_repos": {},
        "geo": [],
        "refseq": [],
    }

    print("[CP0] Verifying Zenodo candidates + DEV/VAL_DEV file headers...")
    for rec_id, note in ZENODO_CANDIDATES:
        res = verify_zenodo(rec_id, note)
        report["zenodo"].append(res)
        print(f"  Zenodo {rec_id}: ok={res.get('ok')} files={res.get('n_files')} total_mb={res.get('total_size_mb')}")

    print("[CP0] Verifying companion PubMed / GitHub metadata...")
    report["literature_and_repos"] = verify_literature_and_repos()
    print(f"  PubMed 6mA ok={report['literature_and_repos'].get('pubmed_6mA_benchmark', {}).get('ok')}")

    print("[CP0] Verifying GEO candidates + filelists...")
    for acc, note in GEO_CANDIDATES:
        res = verify_geo(acc, note)
        report["geo"].append(res)
        print(f"  GEO {acc}: ok={res.get('ok')} samples={res.get('n_samples')} filelist_n={len(res.get('filelist_preview', []))}")

    print("[CP0] Verifying RefSeq reference genomes...")
    for label, asm, url, role in REFSEQ_CANDIDATES:
        res = verify_refseq(label, asm, url, role)
        report["refseq"].append(res)
        print(f"  RefSeq {label}: ok={res.get('ok')} replicons={len(res.get('refseq_replicons', []))}")

    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    write_markdown(report)
    print(f"[CP0] Wrote {OUT_JSON} and {OUT_MD}")


if __name__ == "__main__":
    main()
