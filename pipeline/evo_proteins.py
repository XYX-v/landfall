"""Unique proteins for label-free MSA / ESM caches. Sequences from AlphaFold traces."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.structure_features import add_geometry, read_ca_trace, sequence_from_trace  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, SLICES  # noqa: E402

SEQ_DIR = CACHE / "seqs"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _add(by_acc: dict[str, dict[str, Any]], *, acc: str, symbol: str | None, source: str) -> None:
    acc = (acc or "").strip()
    if not acc:
        return
    rec = by_acc.setdefault(acc, {"uniprot": acc, "symbols": [], "sources": []})
    if symbol and symbol not in rec["symbols"]:
        rec["symbols"].append(symbol)
    if source not in rec["sources"]:
        rec["sources"].append(source)


def catalog(*, scope: str = "all") -> list[dict[str, Any]]:
    by_acc: dict[str, dict[str, Any]] = {}
    panel = _load(CONFIG / "train_panel.json")
    panel_map = {g["symbol"]: g["uniprot"] for g in panel.get("genes") or []}
    if scope in {"all", "l1"}:
        rows_path = RESULTS / "models" / "l1" / "rows.json"
        if rows_path.exists():
            for row in _load(rows_path):
                symbol = row.get("symbol")
                acc = row.get("uniprot") or panel_map.get(symbol) or ""
                _add(by_acc, acc=acc, symbol=symbol, source="l1")
    if scope in {"all", "l1", "demo"}:
        genes_cfg = CONFIG / "genes.json"
        if genes_cfg.exists():
            for gene in (_load(genes_cfg).get("demo_genes") or []):
                _add(by_acc, acc=gene.get("uniprot") or "", symbol=gene.get("symbol"), source="demo")
    if scope in {"all", "l2"}:
        l2_path = RESULTS / "l2_labels.json"
        if l2_path.exists():
            for gene in (_load(l2_path).get("genes") or []):
                _add(by_acc, acc=gene.get("uniprot") or "", symbol=gene.get("symbol"), source="l2")
    if scope in {"all", "l3"}:
        l3_path = RESULTS / "l3_per_target.json"
        if l3_path.exists():
            doc = _load(l3_path)
            for split in ("train", "test"):
                for row in doc.get(split) or []:
                    _add(by_acc, acc=row.get("accession") or "", symbol=row.get("symbol") or row.get("gene"), source="l3")
    if scope in {"all", "panel"}:
        panel_250 = RESULTS / "gene_panel_250.json"
        if panel_250.exists():
            for gene in (_load(panel_250).get("genes") or []):
                _add(by_acc, acc=gene.get("uniprot") or "", symbol=gene.get("symbol"), source="panel")
    out = []
    SEQ_DIR.mkdir(parents=True, exist_ok=True)
    for acc, rec in sorted(by_acc.items()):
        cache = SEQ_DIR / f"{acc}.txt"
        seq = ""
        if cache.exists():
            seq = cache.read_text(encoding="utf-8").strip()
        if not seq:
            path = _af_path(acc)
            if path is None:
                rec["af"] = False
                rec["seq"] = ""
                rec["length"] = 0
                out.append(rec)
                continue
            seq = sequence_from_trace(add_geometry(read_ca_trace(path)))
            cache.write_text(seq + "\n", encoding="utf-8")
        rec["af"] = True
        rec["seq"] = seq
        rec["length"] = len(seq)
        rec["symbol"] = rec["symbols"][0] if rec["symbols"] else acc
        out.append(rec)
    return out


def with_sequence(scope: str = "all") -> list[dict[str, Any]]:
    rows = [r for r in catalog(scope=scope) if r.get("seq")]
    rows.sort(key=lambda r: (0 if "l1" in r.get("sources", []) else 1, r["uniprot"]))
    return rows


if __name__ == "__main__":
    scope = sys.argv[1] if len(sys.argv) > 1 else "l1"
    all_rows = catalog(scope=scope)
    rows = [r for r in all_rows if r.get("seq")]
    rows.sort(key=lambda r: (0 if "l1" in r.get("sources", []) else 1, r["uniprot"]))
    n_no_af = sum(1 for r in all_rows if not r.get("af"))
    n_no_uniprot = 0
    if scope in {"all", "panel"}:
        panel_250 = RESULTS / "gene_panel_250.json"
        if panel_250.exists():
            n_no_uniprot = sum(1 for g in (_load(panel_250).get("genes") or []) if not (g.get("uniprot") or "").strip())
    print(
        json.dumps(
            {
                "scope": scope,
                "n": len(rows),
                "n_aa": sum(int(r["length"]) for r in rows),
                "n_l1": sum("l1" in r["sources"] for r in rows),
                "n_catalog": len(all_rows),
                "n_no_af": n_no_af,
                "n_no_uniprot": n_no_uniprot,
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
