"""Fetch AlphaFold prediction metadata/mmCIF and PDBe UniProt mappings for demo accessions."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from landfall.pockets import experimental_pockets
from landfall.residue_map import (
    format_lock,
    hit_as_dict,
    map_residue,
    spans_from_pdbe_uniprot_mapping,
)
from pipeline.manifest import upsert
from pipeline.net import download_file, get_json, probe, utc_now
from pipeline.paths import CACHE, CONFIG, DEMO, RAW, ensure_dirs

AF_API = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"
PDBE_API = "https://www.ebi.ac.uk/pdbe/api/mappings/{accession}"


def _sources() -> dict[str, Any]:
    return json.loads(CONFIG.joinpath("sources.json").read_text(encoding="utf-8"))


def _cache_json(path: Path, payload: Any, meta: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"meta": meta, "payload": payload}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _load_cache(path: Path) -> tuple[Any, dict[str, Any]] | None:
    if not path.exists():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    return doc.get("payload"), doc.get("meta") or {}


def fetch_alphafold(accession: str) -> dict[str, Any]:
    ensure_dirs()
    cache_path = CACHE / "alphafold" / f"{accession}.prediction.json"
    cached = _load_cache(cache_path)
    if cached:
        payload, meta = cached
    else:
        templates = _sources()["alphafold_prediction"]["urls"]
        last_err = None
        payload = None
        meta = {}
        for tmpl in templates:
            url = tmpl.format(accession=accession)
            probed = probe(url, timeout=45)
            if not probed.get("ok"):
                last_err = probed
                continue
            try:
                payload, meta = get_json(url, timeout=60, retries=3)
                break
            except Exception as exc:  # noqa: BLE001
                last_err = {"url": url, "error": f"{type(exc).__name__}: {exc}"}
        if payload is None:
            entry = {"id": f"alphafold_{accession}", "status": "unverified", "error": last_err}
            upsert(entry)
            return {"accession": accession, "ok": False, "error": last_err}
        _cache_json(cache_path, payload, meta)
    rec = payload[0] if isinstance(payload, list) and payload else payload
    if not isinstance(rec, dict):
        rec = {}
    cif_url = rec.get("cifUrl") or rec.get("pdbUrl")
    model_id = rec.get("modelEntityId") or rec.get("entryId") or rec.get("uniprotAccession")
    cif_path = None
    cif_dl = None
    if cif_url:
        dest = RAW / "alphafold" / Path(str(cif_url).split("?")[0]).name
        cif_dl = download_file(cif_url, dest)
        if cif_dl.get("ok"):
            cif_path = cif_dl["path"]
    entry = {
        "id": f"alphafold_{accession}",
        "status": "ok" if cif_path else "partial",
        "prediction_meta": meta,
        "model_id": model_id,
        "cif_url": cif_url,
        "download": cif_dl,
    }
    upsert(entry)
    return {
        "accession": accession,
        "ok": True,
        "model_id": model_id,
        "cif_url": cif_url,
        "cif_path": cif_path,
        "uniprot_start": rec.get("uniprotStart"),
        "uniprot_end": rec.get("uniprotEnd"),
        "latest_version": rec.get("latestVersion") or rec.get("modelCreatedDate"),
        "retrieved_at": utc_now(),
        "raw_keys": sorted(rec.keys()) if isinstance(rec, dict) else [],
    }


def fetch_pdbe_mapping(accession: str) -> dict[str, Any]:
    ensure_dirs()
    cache_path = CACHE / "pdbe" / f"{accession}.uniprot_mapping.json"
    cached = _load_cache(cache_path)
    if cached:
        payload, meta = cached
    else:
        templates = _sources()["pdbe_uniprot_mapping"]["urls"]
        payload = None
        meta = {}
        last_err: dict[str, Any] | None = None
        for tmpl in templates:
            url = tmpl.format(accession=accession)
            try:
                payload, meta = get_json(url, timeout=60, retries=2)
                if meta.get("status") and int(meta["status"]) < 400:
                    break
            except Exception as exc:  # noqa: BLE001
                last_err = {"url": url, "error": f"{type(exc).__name__}: {exc}"}
                payload = None
        if payload is None:
            entry = {"id": f"pdbe_sifts_{accession}", "status": "unverified", "error": last_err}
            upsert(entry)
            return {"accession": accession, "ok": False, "error": last_err}
        _cache_json(cache_path, payload, meta)
    spans = spans_from_pdbe_uniprot_mapping(payload, accession)
    upsert(
        {
            "id": f"pdbe_sifts_{accession}",
            "status": "ok",
            "url": meta.get("url"),
            "n_spans": len(spans),
            "retrieved_at": meta.get("retrieved_at"),
        }
    )
    return {
        "accession": accession,
        "ok": True,
        "spans": spans,
        "n_spans": len(spans),
        "meta": meta,
        "retrieved_at": utc_now(),
    }


_CIF_SIZE_CACHE: dict[str, int] | None = None


def pdb_cif_bytes(pdb_id: str) -> int | None:
    """Local file size, else HEAD Content-Length. Cached. None if unknown."""
    global _CIF_SIZE_CACHE
    pdb_id = pdb_id.lower()
    dest_updated = RAW / "pdb" / f"{pdb_id}_updated.cif"
    dest_plain = RAW / "pdb" / f"{pdb_id}.cif"
    for dest in (dest_updated, dest_plain):
        if dest.exists() and dest.stat().st_size > 0:
            return dest.stat().st_size
    cache_path = CACHE / "pdb_cif_sizes.json"
    if _CIF_SIZE_CACHE is None:
        if cache_path.exists():
            try:
                _CIF_SIZE_CACHE = {str(k).lower(): int(v) for k, v in json.loads(cache_path.read_text(encoding="utf-8")).items()}
            except (OSError, ValueError, TypeError, json.JSONDecodeError):
                _CIF_SIZE_CACHE = {}
        else:
            _CIF_SIZE_CACHE = {}
    if pdb_id in _CIF_SIZE_CACHE:
        return _CIF_SIZE_CACHE[pdb_id]
    templates = _sources()["pdbe_mmcif"]["urls"]
    length = None
    for tmpl in templates:
        url = tmpl.format(pdb_id=pdb_id, pdb_id_upper=pdb_id.upper())
        probed = probe(url, timeout=12)
        raw = probed.get("content_length")
        if raw:
            length = int(raw)
            break
    if length:
        _CIF_SIZE_CACHE[pdb_id] = length
        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(_CIF_SIZE_CACHE, indent=2) + "\n", encoding="utf-8")
        except OSError:
            pass
    return length


def fetch_pdb_mmcif(pdb_id: str) -> dict[str, Any]:
    ensure_dirs()
    pdb_id = pdb_id.lower()
    dest_updated = RAW / "pdb" / f"{pdb_id}_updated.cif"
    dest_plain = RAW / "pdb" / f"{pdb_id}.cif"
    if dest_updated.exists() and dest_updated.stat().st_size > 0:
        return {"ok": True, "pdb_id": pdb_id, "path": str(dest_updated), "reused": True}
    if dest_plain.exists() and dest_plain.stat().st_size > 0:
        return {"ok": True, "pdb_id": pdb_id, "path": str(dest_plain), "reused": True}
    templates = _sources()["pdbe_mmcif"]["urls"]
    last = None
    for tmpl in templates:
        url = tmpl.format(pdb_id=pdb_id, pdb_id_upper=pdb_id.upper())
        dest = dest_updated if "_updated.cif" in url else dest_plain
        got = download_file(url, dest, timeout=180)
        last = got
        if got.get("ok"):
            upsert({"id": f"pdb_{pdb_id}", "status": "ok", "download": got})
            return {"ok": True, "pdb_id": pdb_id, "path": got["path"], "download": got}
    upsert({"id": f"pdb_{pdb_id}", "status": "unverified", "download": last})
    return {"ok": False, "pdb_id": pdb_id, "download": last}


def _publish_cif(path: str | None, subdir: str = "structures") -> str | None:
    if not path:
        return None
    src = Path(path)
    if not src.exists():
        return None
    dest = DEMO / subdir / src.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    import shutil as _sh

    _sh.copy2(src, dest)
    return f"/demo-data/{subdir}/{src.name}"


def structure_bundle(accession: str, uniprot_length: int | None, positions: list[int]) -> dict[str, Any]:
    af = fetch_alphafold(accession)
    pdbe = fetch_pdbe_mapping(accession)
    spans = pdbe.get("spans") or []
    af_id = af.get("model_id")
    residues = [
        hit_as_dict(
            map_residue(
                pos,
                alphafold_id=str(af_id) if af_id else None,
                uniprot_length=uniprot_length,
                spans=spans,
            )
        )
        for pos in positions
    ]
    locks = {
        pos: format_lock(
            map_residue(pos, alphafold_id=str(af_id) if af_id else None, uniprot_length=uniprot_length, spans=spans)
        )
        for pos in positions
    }
    public_cif = _publish_cif(af.get("cif_path"))
    if public_cif:
        af = {**af, "public_cif": public_cif}

    experimental = None
    primary = residues[0] if residues else None
    if primary and primary.get("pdb_id"):
        cif = fetch_pdb_mmcif(str(primary["pdb_id"]))
        experimental = {
            "pdb_id": primary.get("pdb_id"),
            "chain_id": primary.get("chain_id"),
            "auth_seq_id": primary.get("auth_seq_id"),
            "label_seq_id": primary.get("label_seq_id"),
            "cif_ok": cif.get("ok"),
            "cif_path": cif.get("path"),
            "public_cif": _publish_cif(cif.get("path")) if cif.get("ok") else None,
        }
        if cif.get("ok") and cif.get("path"):
            experimental["pockets"] = experimental_pockets(
                Path(cif["path"]),
                mutation_uniprot=primary.get("uniprot_pos"),
                uniprot_acc=accession,
            )

    return {
        "uniprot": accession,
        "alphafold": {k: af[k] for k in af if k != "raw_keys"},
        "pdbe": {
            "ok": pdbe.get("ok"),
            "n_spans": pdbe.get("n_spans"),
            "meta": pdbe.get("meta"),
            "coverage": [
                {
                    "pdb_id": s.pdb_id,
                    "chain_id": s.chain_id,
                    "unp_start": s.unp_start,
                    "unp_end": s.unp_end,
                }
                for s in spans[:40]
            ],
        },
        "experimental": experimental,
        "residues": residues,
        "locks": {str(k): v for k, v in locks.items()},
        "retrieved_at": utc_now(),
    }
