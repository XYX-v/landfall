"""Evidence graph over the 26 demo records. Missing stays missing."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from landfall.catalog import ROOT, demo_data_dir
from landfall.lookup import DISCLAIMER

GRAPH_SCHEMA = "landfall.graph.v1"
GRAPH_RELEASE = "2026.12"

PRESETS = {
    "egfr-intersect": {
        "id": "egfr-intersect",
        "gene": "EGFR",
        "in_pocket": True,
        "l3_drop": True,
        "clinvar": "pathogenic",
        "am_and_l1": True,
        "note": (
            "Plan query: EGFR, experimental in-pocket, ≥10× ChEMBL drop, "
            "ClinVar pathogenic, L1 and AM both recorded. The 26-record set "
            "has no row that matches all five filters."
        ),
    },
    "in-pocket": {"id": "in-pocket", "in_pocket": True},
    "l3-drop": {"id": "l3-drop", "l3_drop": True},
    "am-missing": {"id": "am-missing", "am_missing": True},
    "l1-am-both": {"id": "l1-am-both", "am_and_l1": True},
    "no-structure": {"id": "no-structure", "no_structure": True},
}


def _load(path: Path) -> Any:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def _clnsig_pathogenic(clnsig: str | None) -> bool:
    if not clnsig:
        return False
    text = clnsig.lower().replace("_", " ")
    if "conflicting" in text or "uncertain" in text:
        return False
    if "drug response" in text or "drug_response" in clnsig.lower():
        return False
    return "pathogenic" in text


def build_graph_rows(*, root: str | None = None) -> list[dict[str, Any]]:
    demo = demo_data_dir(root)
    catalog = _load(demo / "catalog.json") or {}
    index = _load(demo / "index.json") or {}
    queries = {row.get("query"): row for row in (_load(demo / "queries.json") or {}).get("queries") or []}
    l3 = {(row.get("symbol"), row.get("mutation")): row for row in index.get("l3_examples") or []}
    rows = []
    for rec in catalog.get("records") or []:
        query = rec.get("query")
        gene = rec.get("gene")
        mut = rec.get("mut")
        pos = rec.get("pos")
        parsed = ((queries.get(query) or {}).get("parsed") or {})
        ref, alt = parsed.get("aa_ref"), parsed.get("aa_alt")
        bundle = _load(demo / "genes" / f"{gene}.json") or {}
        pocket = None
        for item in (
            (((bundle.get("structure") or {}).get("experimental") or {}).get("pockets") or {}).get("pockets") or []
        ):
            mutation = item.get("mutation") or {}
            if mutation.get("uniprot_pos") == pos:
                pocket = mutation
                break
        l1 = None
        scores = _load(demo / "scores" / f"l1_{gene}.json") or {}
        for cell in scores.get("cells") or []:
            if cell.get("pos") == pos and cell.get("wt") == ref and cell.get("alt") == alt:
                l1 = cell.get("p_gbdt")
                break
        am = rec.get("am")
        example = l3.get((gene, mut)) or {}
        compounds = []
        for impact in example.get("impacts") or []:
            if impact.get("y") != 1:
                continue
            compounds.append(
                {
                    "chembl_id": impact.get("chembl_id"),
                    "pref_name": impact.get("pref_name"),
                    "delta_pchembl": impact.get("delta_pchembl"),
                    "standard_type": impact.get("standard_type"),
                }
            )
        delta = None
        if l1 is not None and am is not None:
            delta = abs(float(l1) - float(am))
        rows.append(
            {
                "query": query,
                "gene": gene,
                "mutation": mut,
                "href": f"#/v/{gene}/{mut}",
                "clinvar_id": rec.get("clinvar_id"),
                "clnsig": rec.get("clnsig"),
                "stars": rec.get("stars"),
                "pathogenic": _clnsig_pathogenic(rec.get("clnsig")),
                "l1": l1,
                "am": am,
                "l1_am_delta": delta,
                "pdb_id": rec.get("pdb_id"),
                "af_id": rec.get("af_id"),
                "in_pocket": None if pocket is None else bool(pocket.get("in_pocket")),
                "ligand_dist": None if pocket is None else pocket.get("min_dist_to_ligand"),
                "l3_n_pos": example.get("n_pos_all"),
                "l3_n_pairs": example.get("n_pairs_all"),
                "l3_compounds": compounds,
                "sources": {
                    "catalog": "demo-data/catalog.json",
                    "gene": f"demo-data/genes/{gene}.json" if bundle else None,
                    "l1": f"demo-data/scores/l1_{gene}.json",
                    "l3": "demo-data/index.json" if example else None,
                },
            }
        )
    return rows


def query_graph(
    rows: list[dict[str, Any]] | None = None,
    *,
    gene: str | None = None,
    in_pocket: bool | None = None,
    l3_drop: bool | None = None,
    clinvar: str | None = None,
    am_missing: bool | None = None,
    am_and_l1: bool | None = None,
    no_structure: bool | None = None,
    drug: str | None = None,
    preset: str | None = None,
    root: str | None = None,
) -> dict[str, Any]:
    spec = dict(PRESETS.get(preset or "", {}))
    if gene is not None:
        spec["gene"] = gene
    if in_pocket is not None:
        spec["in_pocket"] = in_pocket
    if l3_drop is not None:
        spec["l3_drop"] = l3_drop
    if clinvar is not None:
        spec["clinvar"] = clinvar
    if am_missing is not None:
        spec["am_missing"] = am_missing
    if am_and_l1 is not None:
        spec["am_and_l1"] = am_and_l1
    if no_structure is not None:
        spec["no_structure"] = no_structure
    if drug is not None:
        spec["drug"] = drug
    data = rows if rows is not None else build_graph_rows(root=root)
    hits = []
    for row in data:
        if spec.get("gene") and str(row.get("gene") or "").upper() != str(spec["gene"]).upper():
            continue
        if spec.get("in_pocket") is True and row.get("in_pocket") is not True:
            continue
        if spec.get("l3_drop") is True and not (row.get("l3_n_pos") or 0):
            continue
        if spec.get("clinvar") == "pathogenic" and not row.get("pathogenic"):
            continue
        if spec.get("am_missing") is True and row.get("am") is not None:
            continue
        if spec.get("am_and_l1") is True and (row.get("am") is None or row.get("l1") is None):
            continue
        if spec.get("no_structure") is True and (row.get("pdb_id") or row.get("af_id")):
            continue
        needle = str(spec.get("drug") or "").strip().upper()
        if needle:
            names = []
            for item in row.get("l3_compounds") or []:
                names.append(str(item.get("chembl_id") or "").upper())
                names.append(str(item.get("pref_name") or "").upper())
            if needle not in names:
                continue
        hits.append(row)
    return {
        "schema": GRAPH_SCHEMA,
        "release": GRAPH_RELEASE,
        "disclaimer": DISCLAIMER,
        "preset": spec.get("id"),
        "filters": {k: v for k, v in spec.items() if k not in {"id", "note"} and v not in (None, "")},
        "note": spec.get("note"),
        "n": len(hits),
        "n_universe": len(data),
        "rows": hits,
    }


def write_graph(path: Path, *, root: str | None = None) -> Path:
    rows = build_graph_rows(root=root)
    payload = {
        "schema": GRAPH_SCHEMA,
        "release": GRAPH_RELEASE,
        "disclaimer": DISCLAIMER,
        "n": len(rows),
        "sources": [
            "demo-data/catalog.json",
            "demo-data/queries.json",
            "demo-data/genes/*.json",
            "demo-data/scores/l1_*.json",
            "demo-data/index.json",
        ],
        "presets": PRESETS,
        "note": "Derived view of the 26 demo records. Not a new evaluation. Missing stays missing.",
        "rows": rows,
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return path


def default_graph_paths() -> list[Path]:
    return [
        ROOT / "demo-data" / "graph.json",
        ROOT / "app" / "public" / "demo-data" / "graph.json",
    ]
