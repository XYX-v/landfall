"""Fetch Ensembl + UniProt records for demo genes. Cache raw JSON; never invent fields."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

from pipeline.net import get_bytes, get_json, utc_now
from pipeline.paths import CACHE, CONFIG, ensure_dirs

ENSEMBL_SLEEP = 0.12


def _load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def genes_config() -> dict[str, Any]:
    return _load_json(CONFIG / "genes.json")


def sources_config() -> dict[str, Any]:
    return _load_json(CONFIG / "sources.json")


def pick_base(kind: str) -> tuple[str, dict[str, Any]]:
    cfg = sources_config()[kind]
    last_meta: dict[str, Any] = {}
    last_err: Exception | None = None
    for base in cfg["bases"]:
        try:
            ping = base.rstrip("/") + ("/info/data" if kind == "ensembl_rest" else "/uniprotkb/P15056.json")
            extra = {"Accept": "application/json"}
            _, meta = get_bytes(ping, extra=extra, timeout=45, retries=2)
            if meta.get("status") and int(meta["status"]) < 400:
                return base.rstrip("/"), meta
            last_meta = meta
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            last_meta = {"url": base, "error": f"{type(exc).__name__}: {exc}"}
    raise RuntimeError(f"no working {kind} base: {last_meta} {last_err}")


def ensembl_get(base: str, path: str) -> tuple[Any, dict[str, Any]]:
    time.sleep(ENSEMBL_SLEEP)
    url = f"{base}{path}"
    extra = {"Accept": "application/json", "Content-Type": "application/json"}
    return get_json(url, extra=extra, timeout=60, retries=4)


def cache_write(path: Path, payload: Any, meta: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"meta": meta, "payload": payload}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def cache_load(path: Path) -> tuple[Any, dict[str, Any]] | None:
    if not path.exists():
        return None
    doc = _load_json(path)
    return doc.get("payload"), doc.get("meta") or {}


def _tx_is_mane(tx: dict[str, Any]) -> bool:
    if tx.get("is_mane_select") or tx.get("mane_select"):
        return True
    blob = json.dumps({k: tx[k] for k in tx if "mane" in k.lower()}, ensure_ascii=False).lower()
    return "select" in blob and "plus" not in blob


def fetch_ensembl_gene(base: str, symbol: str) -> dict[str, Any]:
    ensure_dirs()
    lookup_path = CACHE / "ensembl" / f"{symbol}.lookup.json"
    cached = cache_load(lookup_path)
    if cached:
        lookup, lookup_meta = cached
    else:
        try:
            lookup, lookup_meta = ensembl_get(base, f"/lookup/symbol/homo_sapiens/{symbol}?expand=1&mane=1")
        except Exception:
            lookup, lookup_meta = ensembl_get(base, f"/lookup/symbol/homo_sapiens/{symbol}?expand=1")
        cache_write(lookup_path, lookup, lookup_meta)

    info_path = CACHE / "ensembl" / "info.json"
    cached_info = cache_load(info_path)
    if cached_info:
        info, info_meta = cached_info
    else:
        data, data_meta = ensembl_get(base, "/info/data")
        software, software_meta = ensembl_get(base, "/info/software")
        rest, rest_meta = ensembl_get(base, "/info/rest")
        info = {"data": data, "software": software, "rest": rest}
        info_meta = {"data": data_meta, "software": software_meta, "rest": rest_meta}
        cache_write(info_path, info, info_meta)

    transcripts: list[dict[str, Any]] = []
    raw_txs = lookup.get("Transcript") or []
    coding = [tx for tx in raw_txs if (tx.get("biotype") or "") == "protein_coding"]
    for tx in coding:
        tid = tx["id"]
        seq_path = CACHE / "ensembl" / f"{tid}.cds.json"
        cached_seq = cache_load(seq_path)
        if cached_seq:
            seq, seq_meta = cached_seq
        else:
            seq, seq_meta = ensembl_get(base, f"/sequence/id/{tid}?type=cds")
            cache_write(seq_path, seq, seq_meta)
        transcripts.append(
            {
                "raw": {k: tx[k] for k in tx if k != "Exon"},
                "exons": tx.get("Exon") or [],
                "translation": tx.get("Translation"),
                "cds": seq,
                "cds_meta": seq_meta,
                "is_canonical": bool(tx.get("is_canonical")),
                "is_mane_select": _tx_is_mane(tx),
            }
        )
    return {
        "symbol": symbol,
        "lookup": lookup,
        "lookup_meta": lookup_meta,
        "info": info,
        "info_meta": info_meta,
        "transcripts": transcripts,
        "retrieved_at": utc_now(),
        "ensembl_base": base,
    }


def fetch_uniprot(base: str, accession: str) -> dict[str, Any]:
    ensure_dirs()
    path = CACHE / "uniprot" / f"{accession}.json"
    cached = cache_load(path)
    if cached:
        payload, meta = cached
        return {"accession": accession, "payload": payload, "meta": meta, "base": base, "from_cache": True}
    payload, meta = get_json(f"{base}/uniprotkb/{accession}.json", timeout=60, retries=3)
    cache_write(path, payload, meta)
    return {"accession": accession, "payload": payload, "meta": meta, "base": base, "from_cache": False}


def map_translation(base: str, protein_id: str, aa_pos: int) -> tuple[Any, dict[str, Any]]:
    path = CACHE / "ensembl" / f"{protein_id}.map.{aa_pos}.json"
    cached = cache_load(path)
    if cached:
        return cached
    payload, meta = ensembl_get(base, f"/map/translation/{protein_id}/{aa_pos}..{aa_pos}")
    cache_write(path, payload, meta)
    return payload, meta
