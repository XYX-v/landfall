"""Download whitelist files after probing. Checksums come from the bytes on disk."""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

from pipeline.net import download_file, get_bytes, probe
from pipeline.manifest import upsert
from pipeline.paths import CONFIG, RAW, ensure_dirs


def sources() -> dict[str, Any]:
    return json.loads((CONFIG / "sources.json").read_text(encoding="utf-8"))


def first_ok(urls: list[str]) -> dict[str, Any]:
    tried = []
    for url in urls:
        result = probe(url, timeout=45)
        tried.append(result)
        if result.get("ok"):
            result["tried"] = tried
            return result
    return {"ok": False, "url": None, "tried": tried, "error": "no_candidate_url_ok"}


def parse_md5_file(text: str) -> str | None:
    match = re.search(r"\b([a-fA-F0-9]{32})\b", text)
    return match.group(1).lower() if match else None


def download_clinvar() -> dict[str, Any]:
    ensure_dirs()
    cfg = sources()["clinvar_grch38_vcf"]
    probed = first_ok(cfg["urls"])
    if not probed.get("ok"):
        entry = {"id": "clinvar_grch38_vcf", "status": "unverified", "probe": probed}
        upsert(entry)
        return entry
    md5_probe = first_ok(cfg["md5_urls"])
    provider_md5 = None
    md5_meta = None
    if md5_probe.get("ok") and md5_probe.get("url"):
        payload, md5_meta = get_bytes(md5_probe["url"], timeout=30)
        provider_md5 = parse_md5_file(payload.decode("utf-8", errors="replace"))
    dest = RAW / "clinvar.vcf.gz"
    got = download_file(probed["url"], dest, expected_md5=provider_md5)
    tbi_probe = first_ok(cfg["tbi_urls"])
    tbi = None
    if tbi_probe.get("ok") and tbi_probe.get("url"):
        tbi = download_file(tbi_probe["url"], RAW / "clinvar.vcf.gz.tbi")
    status = "ok" if got.get("ok") else "failed"
    if provider_md5 and got.get("md5_verified_against_provider") is False:
        status = "unverified"
    entry = {
        "id": "clinvar_grch38_vcf",
        "status": status,
        "probe": {k: probed[k] for k in probed if k != "tried"},
        "provider_md5": provider_md5,
        "provider_md5_meta": md5_meta,
        "download": got,
        "tbi": tbi,
    }
    upsert(entry)
    return entry


def download_gtex() -> dict[str, Any]:
    ensure_dirs()
    cfg = sources()["gtex_v8_gene_median_tpm"]
    probed = first_ok(cfg["urls"])
    if not probed.get("ok"):
        entry = {"id": "gtex_v8_gene_median_tpm", "status": "unverified", "probe": probed}
        upsert(entry)
        return entry
    dest = RAW / Path(probed["url"].split("?")[0]).name
    got = download_file(probed["url"], dest)
    entry = {
        "id": "gtex_v8_gene_median_tpm",
        "status": "ok" if got.get("ok") else "failed",
        "probe": {k: probed[k] for k in probed if k != "tried"},
        "download": got,
    }
    upsert(entry)
    return entry


def probe_chembl() -> dict[str, Any]:
    cfg = sources()["chembl_sqlite"]
    listing_probe = first_ok(cfg["listing_urls"])
    if not listing_probe.get("ok"):
        entry = {"id": "chembl_sqlite", "status": "unverified", "probe": listing_probe}
        upsert(entry)
        return entry
    payload, meta = get_bytes(listing_probe["url"], timeout=45)
    text = payload.decode("utf-8", errors="replace")
    names = sorted(set(re.findall(r"chembl_\d+_sqlite\.tar\.gz", text, flags=re.I)))
    if not names:
        entry = {
            "id": "chembl_sqlite",
            "status": "unverified",
            "probe": listing_probe,
            "listing_meta": meta,
            "error": "sqlite tarball name not found in listing",
            "listing_excerpt": text[:400],
        }
        upsert(entry)
        return entry
    filename = names[-1]
    url = listing_probe["url"].rstrip("/") + "/" + filename
    file_probe = probe(url, timeout=45)
    entry = {
        "id": "chembl_sqlite",
        "status": "probed" if file_probe.get("ok") else "unverified",
        "listing": listing_probe["url"],
        "listing_meta": meta,
        "filename": filename,
        "url": url,
        "probe": file_probe,
    }
    upsert(entry)
    return entry


def download_chembl(entry: dict[str, Any] | None = None) -> dict[str, Any]:
    entry = entry or probe_chembl()
    url = entry.get("url")
    filename = entry.get("filename")
    if not url or not filename or not entry.get("probe", {}).get("ok"):
        return entry
    dest = RAW / filename
    expected = (entry.get("probe") or {}).get("content_length")
    got: dict[str, Any] = {}
    for attempt in range(6):
        got = download_file(url, dest, timeout=3600, expected_size=expected)
        if got.get("ok") or got.get("error") != "incomplete_download":
            break
        print(
            f"  incomplete {got.get('bytes')}/{expected} bytes, resume {attempt + 1}/5",
            flush=True,
        )
    entry["download"] = got
    entry["status"] = "ok" if got.get("ok") else "failed"
    upsert(entry)
    return entry
