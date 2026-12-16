"""Read demo-data JSON. No network. Missing scores stay missing (never filled with 0)."""

from __future__ import annotations

import json
import os
from functools import lru_cache
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
ALIASES = {"GBA1": "GBA"}


def demo_data_dir(explicit: Path | str | None = None) -> Path:
    if explicit is not None:
        path = Path(explicit)
        if not (path / "index.json").is_file():
            raise FileNotFoundError(f"no index.json under {path}")
        return path
    env = os.environ.get("LANDFALL_DEMO_DATA")
    if env:
        return demo_data_dir(env)
    for cand in (
        ROOT / "app" / "public" / "demo-data",
        ROOT / "demo-data",
        ROOT / "web" / "public" / "demo-data",
    ):
        if (cand / "index.json").is_file():
            return cand
    raise FileNotFoundError("demo-data/index.json not found; set LANDFALL_DEMO_DATA")


def _load(path: Path) -> Any:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


@lru_cache(maxsize=1)
def index(root: str | None = None) -> dict[str, Any]:
    return _load(demo_data_dir(root) / "index.json")


@lru_cache(maxsize=1)
def queries(root: str | None = None) -> list[dict[str, Any]]:
    path = demo_data_dir(root) / "queries.json"
    if not path.is_file():
        return []
    payload = _load(path)
    rows = payload.get("queries") if isinstance(payload, dict) else payload
    return list(rows or [])


def gene_symbols(root: str | None = None) -> list[str]:
    genes = index(root).get("genes") or []
    return [str(g) for g in genes]


def canonical_symbol(symbol: str, root: str | None = None) -> str | None:
    raw = (symbol or "").strip().upper()
    mapped = ALIASES.get(raw, raw)
    known = {g.upper(): g for g in gene_symbols(root)}
    return known.get(mapped)


@lru_cache(maxsize=64)
def gene_bundle(symbol: str, root: str | None = None) -> dict[str, Any] | None:
    canon = canonical_symbol(symbol, root)
    if not canon:
        return None
    path = demo_data_dir(root) / "genes" / f"{canon}.json"
    if not path.is_file():
        return None
    return _load(path)


@lru_cache(maxsize=64)
def l1_scores(symbol: str, root: str | None = None) -> dict[str, Any] | None:
    return _score_file("l1", symbol, root)


@lru_cache(maxsize=64)
def l2_scores(symbol: str, root: str | None = None) -> dict[str, Any] | None:
    return _score_file("l2", symbol, root)


def _score_file(kind: str, symbol: str, root: str | None) -> dict[str, Any] | None:
    canon = canonical_symbol(symbol, root)
    if not canon:
        return None
    path = demo_data_dir(root) / "scores" / f"{kind}_{canon}.json"
    if not path.is_file():
        return None
    return _load(path)


def clear_caches() -> None:
    index.cache_clear()
    queries.cache_clear()
    gene_bundle.cache_clear()
    l1_scores.cache_clear()
    l2_scores.cache_clear()


def relative_source(path_kind: str, symbol: str | None = None) -> str:
    if symbol:
        if path_kind == "gene":
            return f"app/public/demo-data/genes/{symbol}.json"
        return f"app/public/demo-data/scores/{path_kind}_{symbol}.json"
    if path_kind == "queries":
        return "app/public/demo-data/queries.json"
    return "app/public/demo-data/index.json"
