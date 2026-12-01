"""Slice ChEMBL SQLite into demo gene JSON. Does not train L3."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.chembl import connect, slice_target  # noqa: E402
from landfall.parse import parse_query  # noqa: E402
from pipeline.l3_feasibility import find_sqlite  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402


def _mutation_for(symbol: str, queries: list[str]) -> str | None:
    for raw in queries:
        parsed = parse_query(raw)
        if parsed.gene == symbol and parsed.aa_ref and parsed.aa_pos and parsed.aa_alt:
            return f"{parsed.aa_ref}{parsed.aa_pos}{parsed.aa_alt}"
    return None


def main() -> int:
    ensure_dirs()
    sqlite_path = find_sqlite()
    if sqlite_path is None:
        print("no ChEMBL sqlite", flush=True)
        return 2
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    con = connect(sqlite_path)
    summary: dict = {
        "retrieved_at": utc_now(),
        "sqlite_path": str(sqlite_path),
        "genes": [],
    }
    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        mutation = _mutation_for(symbol, cfg["demo_queries"])
        doc = slice_target(con, gene["uniprot"], mutation)
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        bundle["chembl"] = doc
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        row = {
            "symbol": symbol,
            "uniprot": gene["uniprot"],
            "mutation": mutation,
            "primary": (doc.get("primary") or {}).get("chembl_id"),
            "target_type": (doc.get("primary") or {}).get("target_type"),
            "n_activities": len(doc.get("activities") or []),
            "n_pairs": len(doc.get("pairs") or []),
            "n_other_targets": doc.get("n_other_targets"),
            "release": doc.get("release"),
        }
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    con.close()
    l3_path = RESULTS / "l3_feasibility.json"
    if l3_path.exists():
        l3 = json.loads(l3_path.read_text(encoding="utf-8"))
        gate = l3.get("gate") or {}
        summary["l3_gate"] = {
            "n_triplets": gate.get("n_triplets"),
            "result": gate.get("result"),
            "rule": gate.get("rule"),
        }
        (DEMO / "l3_gate.json").write_text(
            json.dumps({"retrieved_at": l3.get("retrieved_at"), **summary["l3_gate"]}, indent=2) + "\n",
            encoding="utf-8",
        )
        shutil.copy2(DEMO / "l3_gate.json", WEB_DEMO / "l3_gate.json")
    index_path = DEMO / "index.json"
    if index_path.exists():
        index = json.loads(index_path.read_text(encoding="utf-8"))
        index["chembl_release"] = summary["genes"][0]["release"] if summary["genes"] else None
        index["l3_gate"] = summary.get("l3_gate")
        index_path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        shutil.copy2(index_path, WEB_DEMO / "index.json")
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "chembl_slice.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
