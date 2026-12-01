"""Local ChEMBL extras for L3 v3. No network, no BindingDB."""

from __future__ import annotations

import json
import sqlite3
from collections import defaultdict
from pathlib import Path
from typing import Any

from landfall.l3_v3_labels import LOG10_10, assay_key, straddling, y_from_delta
from pipeline.paths import RESULTS


def sqlite_path_from_extract() -> Path | None:
    path = RESULTS / "l3_extract.json"
    if not path.exists():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    raw = doc.get("sqlite_path")
    if not raw:
        return None
    p = Path(str(raw))
    return p if p.exists() else None


def _attach(path: Path) -> sqlite3.Connection:
    con = sqlite3.connect(":memory:")
    con.execute("ATTACH DATABASE ? AS chembl", (str(path.resolve()),))
    return con


def load_local_measurements(rows: list[dict[str, Any]], sqlite_path: Path) -> dict[str, Any]:
    """Same-mutation same-compound activities already in the local ChEMBL SQLite."""
    con = _attach(sqlite_path)
    con.execute(
        "CREATE TABLE train_keys (tid INTEGER, molregno INTEGER, standard_type TEXT, "
        "mutation TEXT, accession TEXT, doc_id INTEGER, row_i INTEGER)"
    )
    keys = []
    for i, row in enumerate(rows):
        tid = row.get("tid")
        mol = row.get("molregno")
        if tid is None or mol is None:
            continue
        keys.append(
            (
                int(tid),
                int(mol),
                str(row.get("standard_type") or ""),
                str(row.get("mutation") or ""),
                str(row.get("accession") or ""),
                row.get("doc_id"),
                i,
            )
        )
    con.executemany("INSERT INTO train_keys VALUES (?,?,?,?,?,?,?)", keys)
    con.execute("CREATE INDEX idx_train_keys ON train_keys(tid, molregno, standard_type)")

    mut_sql = """
    SELECT vs.accession, vs.mutation, a.tid, act.molregno, act.standard_type, act.doc_id,
           a.assay_id, a.assay_type, a.assay_cell_type, a.bao_format, a.assay_organism,
           a.cell_id, a.confidence_score,
           act.pchembl_value, act.standard_units, act.potential_duplicate,
           act.data_validity_comment
    FROM chembl.activities act
    JOIN chembl.assays a ON a.assay_id = act.assay_id
    JOIN chembl.variant_sequences vs ON vs.variant_id = a.variant_id
    JOIN (SELECT DISTINCT tid, molregno, standard_type, mutation, accession FROM train_keys) k
      ON k.tid = a.tid AND k.molregno = act.molregno AND k.standard_type = act.standard_type
     AND k.mutation = vs.mutation AND k.accession = vs.accession
    WHERE act.pchembl_value IS NOT NULL
      AND vs.tax_id = 9606
    """
    mutant_rows = list(con.execute(mut_sql))

    wt_sql = """
    SELECT a.tid, act.molregno, act.standard_type, act.doc_id,
           a.assay_id, a.assay_type, a.assay_cell_type, a.bao_format, a.assay_organism,
           act.pchembl_value, act.standard_units
    FROM chembl.activities act
    JOIN chembl.assays a ON a.assay_id = act.assay_id
    JOIN (SELECT DISTINCT tid, molregno, standard_type FROM train_keys) k
      ON k.tid = a.tid AND k.molregno = act.molregno AND k.standard_type = act.standard_type
    WHERE a.variant_id IS NULL
      AND act.pchembl_value IS NOT NULL
    """
    wt_rows = list(con.execute(wt_sql))

    parent_map: dict[int, int] = {}
    try:
        for mol, parent in con.execute(
            "SELECT molregno, parent_molregno FROM chembl.molecule_hierarchy "
            "WHERE molregno IN (SELECT DISTINCT molregno FROM train_keys)"
        ):
            if mol is not None:
                parent_map[int(mol)] = int(parent) if parent is not None else int(mol)
    except sqlite3.DatabaseError:
        parent_map = {}
    con.close()

    mut_by_doc: dict[tuple, list[dict[str, Any]]] = defaultdict(list)
    mut_spread: dict[tuple, list[float]] = defaultdict(list)
    assay_meta: dict[tuple, dict[str, set]] = defaultdict(
        lambda: {"cell": set(), "bao": set(), "atype": set(), "org": set(), "units": set()}
    )
    for rec in mutant_rows:
        acc, mut, tid, mol, stype, doc, assay_id, atype, cell, bao, org, cell_id, conf, p, units, dup, valid = rec
        key = (str(acc or ""), str(mut or ""), int(mol), str(stype or ""), int(tid))
        mut_by_doc[(key[0], key[1], key[2], key[3], int(doc) if doc is not None else None, key[4])].append(
            {"p": float(p), "assay_id": assay_id, "cell": cell, "bao": bao, "atype": atype, "org": org, "units": units}
        )
        mut_spread[(key[0], key[1], key[2], key[3])].append(float(p))
        meta = assay_meta[(key[0], key[1], key[2], key[3])]
        if cell:
            meta["cell"].add(str(cell))
        if bao:
            meta["bao"].add(str(bao))
        if atype:
            meta["atype"].add(str(atype))
        if org:
            meta["org"].add(str(org))
        if units:
            meta["units"].add(str(units))

    wt_by_doc: dict[tuple, list[float]] = defaultdict(list)
    for rec in wt_rows:
        tid, mol, stype, doc, assay_id, atype, cell, bao, org, p, units = rec
        wt_by_doc[(int(tid), int(mol), str(stype or ""), int(doc) if doc is not None else None)].append(float(p))

    per_doc: dict[tuple, list[float]] = defaultdict(list)
    for mkey, acts in mut_by_doc.items():
        acc, mut, mol, stype, doc, tid = mkey
        wps = wt_by_doc.get((tid, mol, stype, doc)) or []
        if not wps or not acts:
            continue
        mut_p = sum(a["p"] for a in acts) / len(acts)
        wt_p = sum(wps) / len(wps)
        per_doc[(acc, mut, mol, stype)].append(wt_p - mut_p)

    return {
        "n_mutant_activities": len(mutant_rows),
        "n_wt_activities": len(wt_rows),
        "n_per_doc_groups": len(per_doc),
        "per_doc_deltas": dict(per_doc),
        "mut_p_spread": dict(mut_spread),
        "assay_meta": {k: {kk: sorted(vv) for kk, vv in v.items()} for k, v in assay_meta.items()},
        "parent_molregno": parent_map,
    }


def attach_local_denoise(rows: list[dict[str, Any]], extra: dict[str, Any]) -> dict[str, Any]:
    per_doc = extra.get("per_doc_deltas") or {}
    spread = extra.get("mut_p_spread") or {}
    meta = extra.get("assay_meta") or {}
    parent = extra.get("parent_molregno") or {}

    n_ic50_multi_doc = 0
    n_ic50_straddle = 0
    n_ic50_mean_edge = 0
    n_label_flip_vs_row = 0
    n_geom_still_edge = 0
    n_multi_cell = 0
    n_multi_bao = 0
    n_multi_atype = 0
    n_unit_mix = 0
    n_salt = 0
    n_parent_shared = 0

    per_doc_straddle = [False] * len(rows)
    high_spread = [False] * len(rows)
    median_delta = [None] * len(rows)
    spread_val = [None] * len(rows)

    parent_to_mols: dict[int, set[int]] = defaultdict(set)
    for row in rows:
        mol = row.get("molregno")
        if mol is None:
            continue
        p = parent.get(int(mol), int(mol))
        parent_to_mols[int(p)].add(int(mol))
        if int(p) != int(mol):
            n_salt += 1

    n_salt_parents_multi = sum(1 for mols in parent_to_mols.values() if len(mols) >= 2)

    seen_ic50 = set()
    for i, row in enumerate(rows):
        key = assay_key(row)
        ds = list(per_doc.get(key) or [])
        mp = list(spread.get((key[0], key[1], key[2], key[3])) or [])
        if mp:
            sp = max(mp) - min(mp)
            spread_val[i] = sp
            if sp >= 1.0:
                high_spread[i] = True
        if ds:
            med = sorted(ds)[len(ds) // 2] if len(ds) % 2 else 0.5 * (sorted(ds)[len(ds) // 2 - 1] + sorted(ds)[len(ds) // 2])
            median_delta[i] = med
            if straddling(ds):
                per_doc_straddle[i] = True
            orig = y_from_delta(row.get("delta_pchembl") if row.get("delta_pchembl") is not None else None)
            if orig is None:
                try:
                    orig = int(row.get("y") or 0)
                except (TypeError, ValueError):
                    orig = None
            if orig is not None and y_from_delta(med) != orig:
                n_label_flip_vs_row += 1
        rec_meta = meta.get(key) or {}
        if len(rec_meta.get("cell") or []) >= 2:
            n_multi_cell += 1
        if len(rec_meta.get("bao") or []) >= 2:
            n_multi_bao += 1
        if len(rec_meta.get("atype") or []) >= 2:
            n_multi_atype += 1
        if len(rec_meta.get("units") or []) >= 2:
            n_unit_mix += 1

        if str(row.get("standard_type") or "") == "IC50" and key not in seen_ic50:
            seen_ic50.add(key)
            if len(ds) >= 2:
                n_ic50_multi_doc += 1
                if straddling(ds):
                    n_ic50_straddle += 1
                mean_d = sum(ds) / len(ds)
                if 0.69897 <= mean_d <= 1.30103:
                    n_ic50_mean_edge += 1
                    n_geom_still_edge += 1

    n_parent_conflict = 0
    by_parent_mut: dict[tuple, list[int]] = defaultdict(list)
    for row in rows:
        mol = row.get("molregno")
        if mol is None:
            continue
        p = parent.get(int(mol), int(mol))
        by_parent_mut[(str(row.get("accession") or ""), str(row.get("mutation") or ""), int(p))].append(int(row.get("y") or 0))
    for ys in by_parent_mut.values():
        mols_here = True
        if len(ys) >= 2 and min(ys) != max(ys):
            n_parent_conflict += 1
            n_parent_shared += 1

    return {
        "per_doc_straddle": per_doc_straddle,
        "high_spread": high_spread,
        "median_delta_per_doc": median_delta,
        "spread_val": spread_val,
        "stats": {
            "n_mutant_activities": extra.get("n_mutant_activities"),
            "n_wt_activities": extra.get("n_wt_activities"),
            "n_per_doc_groups": extra.get("n_per_doc_groups"),
            "n_ic50_groups_with_ge2_docs": n_ic50_multi_doc,
            "n_ic50_per_doc_straddle_10x": n_ic50_straddle,
            "n_ic50_geom_mean_still_edge_5_20x": n_ic50_mean_edge,
            "n_rows_median_doc_delta_flips_y": n_label_flip_vs_row,
            "n_rows_multi_cell_type": n_multi_cell,
            "n_rows_multi_bao_format": n_multi_bao,
            "n_rows_multi_assay_type_letter": n_multi_atype,
            "n_rows_mixed_standard_units": n_unit_mix,
            "n_rows_salt_vs_parent": n_salt,
            "n_parent_with_ge2_molregno": n_salt_parents_multi,
            "n_parent_mut_y_mixed": n_parent_conflict,
            "geom_mean_note": (
                "pChEMBL arithmetic mean is the geometric mean of IC50. "
                "Per-doc deltas that straddle 10× stay a conflict after averaging if the mean still sits in 5–20× "
                "or if min<1≤max."
            ),
        },
    }
