"""250-gene panel coverage and local score files. Never fill missing with 0."""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

from landfall.catalog import ROOT, gene_symbols

PANEL_LIST = ROOT / "results" / "gene_panel_250.json"
L1_SUMMARY = ROOT / "results" / "panel_evo_precompute.json"
L2_SUMMARY = ROOT / "results" / "panel_l2_evo_precompute.json"
PANEL_SCORES = ROOT / "results" / "panel_scores"


def _load(path: Path) -> Any:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


@lru_cache(maxsize=1)
def panel_gene_rows() -> list[dict[str, Any]]:
    payload = _load(PANEL_LIST) or {}
    return list(payload.get("genes") or [])


@lru_cache(maxsize=1)
def panel_symbols() -> set[str]:
    return {str(row.get("symbol") or "").upper() for row in panel_gene_rows() if row.get("symbol")}


@lru_cache(maxsize=1)
def l1_summary_by_symbol() -> dict[str, dict[str, Any]]:
    payload = _load(L1_SUMMARY) or {}
    return {str(row.get("symbol") or "").upper(): row for row in payload.get("genes") or []}


@lru_cache(maxsize=1)
def l2_summary_by_symbol() -> dict[str, dict[str, Any]]:
    payload = _load(L2_SUMMARY) or {}
    return {str(row.get("symbol") or "").upper(): row for row in payload.get("genes") or []}


@lru_cache(maxsize=1)
def _panel_score_stems() -> dict[str, str]:
    files: dict[str, str] = {}
    if not PANEL_SCORES.is_dir():
        return files
    for path in list(PANEL_SCORES.glob("l1_*.json")) + list(PANEL_SCORES.glob("l2_*.json")):
        symbol = path.stem.split("_", 1)[-1]
        if symbol:
            files[symbol.upper()] = symbol
    return files


def panel_canonical(symbol: str) -> str | None:
    raw = (symbol or "").strip().upper()
    if not raw:
        return None
    if raw in panel_symbols():
        for row in panel_gene_rows():
            if str(row.get("symbol") or "").upper() == raw:
                return str(row.get("symbol"))
        return raw
    return _panel_score_stems().get(raw)


@lru_cache(maxsize=32)
def panel_score_file(kind: str, symbol: str) -> dict[str, Any] | None:
    name = panel_canonical(symbol)
    if not name:
        return None
    path = PANEL_SCORES / f"{kind}_{name}.json"
    if not path.is_file():
        return None
    return _load(path)


def panel_l1_scores(symbol: str) -> dict[str, Any] | None:
    return panel_score_file("l1", symbol)


def panel_l2_scores(symbol: str) -> dict[str, Any] | None:
    return panel_score_file("l2", symbol)


def panel_coverage() -> dict[str, Any]:
    l1 = _load(L1_SUMMARY) or {}
    l2 = _load(L2_SUMMARY) or {}
    listed = _load(PANEL_LIST) or {}
    return {
        "n_panel": listed.get("n") or len(panel_gene_rows()),
        "n_with_uniprot": listed.get("n_with_uniprot"),
        "l1_n_covered": l1.get("n_covered"),
        "l1_n_missing": l1.get("n_missing"),
        "l1_reasons": l1.get("missing_reasons"),
        "l2_n_covered": l2.get("n_covered"),
        "l2_n_missing": l2.get("n_missing"),
        "l2_n_genes": l2.get("n_genes"),
        "l2_reasons": l2.get("missing_reasons"),
        "score_dir": "results/panel_scores",
        "n_l1_files": sum(1 for p in PANEL_SCORES.glob("l1_*.json")) if PANEL_SCORES.is_dir() else 0,
        "n_l2_files": sum(1 for p in PANEL_SCORES.glob("l2_*.json")) if PANEL_SCORES.is_dir() else 0,
        "note": "Panel scores are local-only. GitHub Pages does not ship these files. Missing stays missing.",
        "demo_genes": gene_symbols(),
    }


def support_matrix_rows() -> list[dict[str, Any]]:
    demo = {g.upper() for g in gene_symbols()}
    l1 = l1_summary_by_symbol()
    l2 = l2_summary_by_symbol()
    rows = []
    for row in panel_gene_rows():
        symbol = str(row.get("symbol") or "")
        key = symbol.upper()
        l1_row = l1.get(key) or {}
        l2_row = l2.get(key) or {}
        l1_file = PANEL_SCORES / f"l1_{symbol}.json"
        l2_file = PANEL_SCORES / f"l2_{symbol}.json"
        rows.append(
            {
                "symbol": symbol,
                "uniprot": row.get("uniprot"),
                "demo": key in demo,
                "l1_status": l1_row.get("status") or ("file" if l1_file.is_file() else "missing"),
                "l1_file": l1_file.is_file(),
                "l2_status": l2_row.get("status") or ("file" if l2_file.is_file() else "missing"),
                "l2_file": l2_file.is_file(),
                "bundle": False,
                "structure": False,
                "chembl": False,
                "clinvar_panel": True,
                "am": False,
            }
        )
    return rows


def write_lab_release(path: Path) -> Path:
    """Local Lab release index. Does not copy panel_scores or invent bundles."""
    from datetime import datetime, timezone

    from landfall.lookup import ANNOTATION_RELEASE, DISCLAIMER

    rows = support_matrix_rows()
    cov = panel_coverage()
    payload = {
        "schema": "landfall.lab_release.v1",
        "release": ANNOTATION_RELEASE,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "disclaimer": DISCLAIMER,
        "note": (
            "Panel L1/L2 live in results/panel_scores (gitignored). "
            "No MANE/structure/ClinVar/AM/ChEMBL bundles for panel-only genes. "
            "Missing stays missing."
        ),
        "coverage": cov,
        "n_genes": len(rows),
        "genes": [
            {
                "symbol": row["symbol"],
                "uniprot": row["uniprot"],
                "demo": row["demo"],
                "l1_status": row["l1_status"],
                "l1_file": f"results/panel_scores/l1_{row['symbol']}.json" if row["l1_file"] else None,
                "l2_status": row["l2_status"],
                "l2_file": f"results/panel_scores/l2_{row['symbol']}.json" if row["l2_file"] else None,
                "bundle": False,
                "structure": False,
                "chembl": False,
                "am": False,
            }
            for row in rows
        ],
        "sources": [
            "results/gene_panel_250.json",
            "results/panel_evo_precompute.json",
            "results/panel_l2_evo_precompute.json",
            "results/panel_scores/",
        ],
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return path


def sample_panel_queries(n: int = 50) -> list[dict[str, str]]:
    """First scored missense per covered gene, up to n. Requires local panel_scores."""
    out: list[dict[str, str]] = []
    for row in support_matrix_rows():
        if len(out) >= n:
            break
        if row["demo"]:
            continue
        if not row["l1_file"]:
            continue
        scores = panel_l1_scores(row["symbol"]) or {}
        if scores.get("model_version") != "l1-evo-0.1":
            continue
        cell = next((c for c in scores.get("cells") or [] if c.get("p_gbdt") is not None), None)
        if not cell:
            continue
        query = f"{row['symbol']} {cell.get('wt')}{cell.get('pos')}{cell.get('alt')}"
        out.append({"input_id": f"panel-{len(out) + 1}", "query": query, "gene": row["symbol"]})
    return out


def write_support_matrix(path: Path) -> Path:
    rows = support_matrix_rows()
    cov = panel_coverage()
    lines = [
        "# 250-gene panel support matrix",
        "",
        "Research/teaching only. Counts come from `results/gene_panel_250.json`, `results/panel_evo_precompute.json`, `results/panel_l2_evo_precompute.json`, and files under `results/panel_scores/`.",
        "",
        "Pages ships 18 demo gene bundles only. Panel scores stay on the machine that cloned this repo.",
        "",
        (
            f"L1 files: {sum(1 for r in rows if r['l1_file'])}/{len(rows)} "
            f"(summary ok+copied_demo: {sum(1 for r in rows if r['l1_status'] in {'ok', 'copied_demo'})}; "
            f"precompute n_covered={cov.get('l1_n_covered')}). "
            f"L2 files: {sum(1 for r in rows if r['l2_file'])}/{len(rows)} "
            f"(summary ok on this 250-gene list: {sum(1 for r in rows if r['l2_status'] == 'ok')}; "
            f"precompute n_covered={cov.get('l2_n_covered')}/{cov.get('l2_n_genes')}, including demo extras). "
            f"Demo overlap: {sum(1 for r in rows if r['demo'])}."
        ),
        "",
        "| gene | UniProt | demo | L1 status | L1 file | L2 status | L2 file | gene bundle | structure | ChEMBL | AM |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        lines.append(
            "| {symbol} | {uniprot} | {demo} | {l1_status} | {l1_file} | {l2_status} | {l2_file} | no | no | no | no |".format(
                symbol=row["symbol"],
                uniprot=row["uniprot"] or "—",
                demo="yes" if row["demo"] else "no",
                l1_status=row["l1_status"],
                l1_file="yes" if row["l1_file"] else "no",
                l2_status=row["l2_status"],
                l2_file="yes" if row["l2_file"] else "no",
            )
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
    return path
