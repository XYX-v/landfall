"""Read ChEMBL SQLite. Numbers come from the local dump only."""

from __future__ import annotations

import re
import sqlite3
from typing import Any

STANDARD_TYPES = ("IC50", "Ki", "Kd", "EC50")
ACTIVITY_LIMIT = 80
PAIR_LIMIT = 30


def connect(path) -> sqlite3.Connection:
    con = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def release_name(con: sqlite3.Connection) -> str | None:
    names = [str(r[0]) for r in con.execute("SELECT name FROM version")]
    hits = [name for name in names if re.fullmatch(r"ChEMBL_\d+", name)]
    return hits[-1] if hits else None


def targets_for_accession(con: sqlite3.Connection, accession: str) -> list[dict[str, Any]]:
    rows = con.execute(
        """
        SELECT td.tid, td.chembl_id, td.pref_name, td.target_type, td.organism, td.tax_id
        FROM component_sequences cs
        JOIN target_components tc ON tc.component_id = cs.component_id
        JOIN target_dictionary td ON td.tid = tc.tid
        WHERE cs.accession = ?
        """,
        (accession,),
    ).fetchall()
    return [dict(r) for r in rows]


def pick_primary_target(targets: list[dict[str, Any]]) -> dict[str, Any] | None:
    human = [t for t in targets if t.get("tax_id") == 9606 or t.get("organism") == "Homo sapiens"]
    pool = human or list(targets)
    pool.sort(key=lambda t: 0 if t.get("target_type") == "SINGLE PROTEIN" else 1)
    return pool[0] if pool else None


def _activity_rows(con: sqlite3.Connection, tid: int, mutation: str | None, limit: int) -> list[dict[str, Any]]:
    types = STANDARD_TYPES
    placeholders = ",".join("?" * len(types))
    if mutation:
        sql = f"""
        SELECT md.chembl_id AS chembl_id,
               md.pref_name AS pref_name,
               md.max_phase AS max_phase,
               act.pchembl_value AS pchembl,
               act.standard_type AS standard_type,
               act.standard_units AS standard_units,
               a.chembl_id AS assay_chembl_id,
               vs.mutation AS mutation
        FROM assays a
        JOIN activities act ON act.assay_id = a.assay_id
        JOIN molecule_dictionary md ON md.molregno = act.molregno
        JOIN variant_sequences vs ON vs.variant_id = a.variant_id
        WHERE a.tid = ?
          AND vs.mutation = ?
          AND act.pchembl_value IS NOT NULL
          AND act.standard_type IN ({placeholders})
        ORDER BY (md.pref_name IS NULL), act.pchembl_value DESC
        LIMIT ?
        """
        params: list[Any] = [tid, mutation, *types, limit]
    else:
        sql = f"""
        SELECT md.chembl_id AS chembl_id,
               md.pref_name AS pref_name,
               md.max_phase AS max_phase,
               act.pchembl_value AS pchembl,
               act.standard_type AS standard_type,
               act.standard_units AS standard_units,
               a.chembl_id AS assay_chembl_id,
               vs.mutation AS mutation
        FROM assays a
        JOIN activities act ON act.assay_id = a.assay_id
        JOIN molecule_dictionary md ON md.molregno = act.molregno
        LEFT JOIN variant_sequences vs ON vs.variant_id = a.variant_id
        WHERE a.tid = ?
          AND a.variant_id IS NULL
          AND act.pchembl_value IS NOT NULL
          AND act.standard_type IN ({placeholders})
        ORDER BY (md.pref_name IS NULL), act.pchembl_value DESC
        LIMIT ?
        """
        params = [tid, *types, limit]
    out = []
    for row in con.execute(sql, params):
        rec = dict(row)
        rec["pchembl"] = None if rec["pchembl"] is None else round(float(rec["pchembl"]), 3)
        out.append(rec)
    return out


def mutation_pairs(con: sqlite3.Connection, tid: int, mutation: str, limit: int = PAIR_LIMIT) -> list[dict[str, Any]]:
    types = STANDARD_TYPES
    placeholders = ",".join("?" * len(types))
    sql = f"""
    WITH mut AS (
      SELECT act.molregno AS molregno,
             act.standard_type AS standard_type,
             act.standard_units AS standard_units,
             MAX(act.pchembl_value) AS mut_pchembl
      FROM assays a
      JOIN activities act ON act.assay_id = a.assay_id
      JOIN variant_sequences vs ON vs.variant_id = a.variant_id
      WHERE a.tid = ?
        AND vs.mutation = ?
        AND act.pchembl_value IS NOT NULL
        AND act.standard_type IN ({placeholders})
      GROUP BY act.molregno, act.standard_type, act.standard_units
    ),
    wt AS (
      SELECT act.molregno AS molregno,
             act.standard_type AS standard_type,
             act.standard_units AS standard_units,
             MAX(act.pchembl_value) AS wt_pchembl
      FROM assays a
      JOIN activities act ON act.assay_id = a.assay_id
      WHERE a.tid = ?
        AND a.variant_id IS NULL
        AND act.pchembl_value IS NOT NULL
        AND act.standard_type IN ({placeholders})
      GROUP BY act.molregno, act.standard_type, act.standard_units
    )
    SELECT md.chembl_id AS chembl_id,
           md.pref_name AS pref_name,
           md.max_phase AS max_phase,
           mut.standard_type AS standard_type,
           mut.standard_units AS standard_units,
           wt.wt_pchembl AS wt_pchembl,
           mut.mut_pchembl AS mut_pchembl
    FROM mut
    JOIN wt ON wt.molregno = mut.molregno
           AND wt.standard_type = mut.standard_type
           AND ((wt.standard_units = mut.standard_units)
                OR (wt.standard_units IS NULL AND mut.standard_units IS NULL))
    JOIN molecule_dictionary md ON md.molregno = mut.molregno
    ORDER BY ABS(wt.wt_pchembl - mut.mut_pchembl) DESC
    LIMIT ?
    """
    params: list[Any] = [tid, mutation, *types, tid, *types, limit]
    out = []
    for row in con.execute(sql, params):
        rec = dict(row)
        wt = None if rec["wt_pchembl"] is None else round(float(rec["wt_pchembl"]), 3)
        mut = None if rec["mut_pchembl"] is None else round(float(rec["mut_pchembl"]), 3)
        rec["wt_pchembl"] = wt
        rec["mut_pchembl"] = mut
        rec["delta_pchembl"] = None if wt is None or mut is None else round(wt - mut, 3)
        rec["mutation"] = mutation
        rec["method"] = "max pChEMBL per molregno + standard_type + units; WT assay has no variant_id"
        out.append(rec)
    return out


def slice_target(con: sqlite3.Connection, accession: str, mutation: str | None) -> dict[str, Any]:
    targets = targets_for_accession(con, accession)
    primary = pick_primary_target(targets)
    if primary is None:
        return {
            "uniprot": accession,
            "release": release_name(con),
            "targets": [],
            "primary": None,
            "activities": [],
            "pairs": [],
            "note": "no ChEMBL target for this UniProt accession",
        }
    tid = int(primary["tid"])
    wt = _activity_rows(con, tid, None, ACTIVITY_LIMIT)
    mut_rows = _activity_rows(con, tid, mutation, 40) if mutation else []
    seen: set[tuple[Any, ...]] = set()
    activities = []
    for row in mut_rows + wt:
        key = (row.get("chembl_id"), row.get("standard_type"), row.get("assay_chembl_id"), row.get("mutation"))
        if key in seen:
            continue
        seen.add(key)
        activities.append(row)
    pairs = mutation_pairs(con, tid, mutation) if mutation else []
    others = [t for t in targets if t.get("tid") != primary.get("tid")]
    return {
        "uniprot": accession,
        "release": release_name(con),
        "license": "CC BY-SA 3.0",
        "primary": primary,
        "other_targets": [
            {
                "tid": t.get("tid"),
                "chembl_id": t.get("chembl_id"),
                "pref_name": t.get("pref_name"),
                "target_type": t.get("target_type"),
            }
            for t in others[:12]
        ],
        "n_other_targets": len(others),
        "activities": activities[:ACTIVITY_LIMIT],
        "pairs": pairs,
        "mutation": mutation,
        "method": (
            "human SINGLE PROTEIN target preferred; "
            f"pChEMBL activities limited to {', '.join(STANDARD_TYPES)}"
        ),
    }
