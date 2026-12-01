"""Attach experimental 5 Å pockets to existing gene JSON without a full rebuild."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.pockets import experimental_pockets  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402


def _compact(symbol: str, pdb_id: str | None, pos: int | None, pockets: dict) -> dict:
    return {
        "symbol": symbol,
        "pdb_id": pdb_id,
        "mutation_uniprot": pos,
        "n_ligand_groups": pockets.get("n_ligand_groups"),
        "ligands": [
            {
                "comp_id": p["comp_id"],
                "name": p.get("name"),
                "kind": p.get("kind"),
                "n_residues": p.get("n_residues"),
                "mutation": p.get("mutation"),
            }
            for p in pockets.get("pockets") or []
        ],
    }


def main() -> int:
    ensure_dirs()
    summary: dict = {"retrieved_at": utc_now(), "genes": []}
    gene_dir = DEMO / "genes"
    for path in sorted(gene_dir.glob("*.json")):
        doc = json.loads(path.read_text(encoding="utf-8"))
        structure = doc.get("structure") or {}
        experimental = structure.get("experimental") or {}
        cif = experimental.get("cif_path")
        residues = structure.get("residues") or []
        pos = residues[0].get("uniprot_pos") if residues else None
        acc = (doc.get("uniprot") or {}).get("accession")
        if not cif or not Path(cif).exists():
            row = {"symbol": doc.get("symbol"), "status": "no_cif"}
            summary["genes"].append(row)
            print(row, flush=True)
            continue
        pockets = experimental_pockets(Path(cif), mutation_uniprot=pos, uniprot_acc=acc)
        experimental["pockets"] = pockets
        structure["experimental"] = experimental
        doc["structure"] = structure
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        row = _compact(doc.get("symbol"), experimental.get("pdb_id"), pos, pockets)
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "experimental_pockets.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
