"""Attach ChEMBL preferred names already stored in the local SQLite. No names are invented."""

from __future__ import annotations

import json
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.l3_feasibility import find_sqlite  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS  # noqa: E402


def main() -> int:
    gold_path = RESULTS / "gold_standard.json"
    gold = json.loads(gold_path.read_text(encoding="utf-8"))
    db = find_sqlite()
    summary = {"retrieved_at": utc_now(), "sqlite": None if db is None else str(db), "named": 0, "unresolved": 0}
    if db is None:
        summary["status"] = "no_local_molecule_dictionary"
        for row in gold.get("rows") or []:
            row["pref_name_note"] = "no local ChEMBL molecule_dictionary"
        gold_path.write_text(json.dumps(gold, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(summary, ensure_ascii=False), flush=True)
        return 0
    ids = sorted({int(pair["molregno"]) for row in gold["rows"] for pair in row.get("chembl_pairs") or [] if pair.get("molregno")})
    names: dict[int, dict[str, str]] = {}
    if ids:
        marks = ",".join("?" for _ in ids)
        con = sqlite3.connect(db)
        for molregno, chembl_id, pref in con.execute(
            f"SELECT molregno, chembl_id, pref_name FROM molecule_dictionary WHERE molregno IN ({marks})",
            ids,
        ):
            names[int(molregno)] = {"chembl_id": chembl_id, "pref_name": pref}
        con.close()
    for row in gold.get("rows") or []:
        named = False
        for pair in row.get("chembl_pairs") or []:
            hit = names.get(int(pair["molregno"])) if pair.get("molregno") else None
            if not hit:
                continue
            pair["chembl_id"] = hit["chembl_id"]
            pair["pref_name"] = hit["pref_name"]
            pair["name_source"] = "local molecule_dictionary"
            named = True
        if named:
            summary["named"] += 1
        elif row.get("chembl_pairs"):
            summary["unresolved"] += 1
            row["pref_name_note"] = "molregno not in the local molecule_dictionary"
    gold["retrieved_at"] = utc_now()
    gold_path.write_text(json.dumps(gold, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (RESULTS / "gold_drug_names.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
