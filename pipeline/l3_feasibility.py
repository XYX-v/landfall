"""Count ChEMBL mutant/wild-type pairs. Writes results/l3_feasibility.json from local SQLite only."""

from __future__ import annotations

import json
import sqlite3
import tarfile
from pathlib import Path
from typing import Any

from pipeline.net import utc_now
from pipeline.paths import RAW, RESULTS, ensure_dirs


def find_sqlite() -> Path | None:
    for path in sorted(RAW.glob("chembl_*.db")) + sorted(RAW.glob("chembl_*.sqlite")):
        return path
    for path in RAW.rglob("chembl_*.db"):
        return path
    return None


def extract_tar_if_needed() -> dict[str, Any]:
    tars = sorted(RAW.glob("chembl_*_sqlite.tar.gz"))
    if not tars:
        return {"extracted": False, "reason": "no_tarball"}
    tar_path = tars[-1]
    marker = RAW / (tar_path.name + ".extracted")
    if marker.exists() and find_sqlite():
        return {"extracted": True, "tarball": str(tar_path), "already": True}
    with tarfile.open(tar_path, "r:gz") as tf:
        tf.extractall(RAW)
    marker.write_text(utc_now() + "\n", encoding="utf-8")
    return {"extracted": True, "tarball": str(tar_path), "already": False}


def _tables(con: sqlite3.Connection) -> set[str]:
    rows = con.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    return {r[0] for r in rows}


def _count(con: sqlite3.Connection, sql: str) -> int:
    return int(con.execute(sql).fetchone()[0])


def analyse(sqlite_path: Path) -> dict[str, Any]:
    con = sqlite3.connect(f"file:{sqlite_path.as_posix()}?mode=ro", uri=True)
    tables = sorted(_tables(con))
    counts: dict[str, Any] = {"tables_present": tables}
    if "assays" in tables:
        cols = [r[1] for r in con.execute("PRAGMA table_info(assays)").fetchall()]
        counts["assays_columns"] = cols
        counts["n_assays"] = _count(con, "SELECT COUNT(*) FROM assays")
        if "variant_id" in cols:
            counts["n_assays_with_variant_id"] = _count(
                con, "SELECT COUNT(*) FROM assays WHERE variant_id IS NOT NULL"
            )
    if "activities" in tables:
        cols = [r[1] for r in con.execute("PRAGMA table_info(activities)").fetchall()]
        counts["activities_columns"] = cols
        counts["n_activities"] = _count(con, "SELECT COUNT(*) FROM activities")
    if "variant_sequences" in tables:
        counts["n_variant_sequences"] = _count(con, "SELECT COUNT(*) FROM variant_sequences")
        vs_cols = [r[1] for r in con.execute("PRAGMA table_info(variant_sequences)").fetchall()]
        counts["variant_sequences_columns"] = vs_cols

    pairing: dict[str, Any] = {"method": None, "n_triplets": None}
    if {"assays", "activities", "variant_sequences"} <= set(tables):
        assay_cols = counts.get("assays_columns") or []
        act_cols = counts.get("activities_columns") or []
        if "variant_id" in assay_cols and "molregno" in act_cols and "standard_value" in act_cols:
            pairing["method"] = (
                "same target + same molregno + same standard_type/units; "
                "one activity on a variant assay and one on a wild-type assay"
            )
            sql = """
            WITH var_act AS (
              SELECT a.tid AS tid,
                     act.molregno AS molregno,
                     act.standard_type AS standard_type,
                     act.standard_units AS standard_units,
                     vs.mutation AS mutation,
                     act.standard_value AS mutant_value,
                     act.activity_id AS mutant_activity_id
              FROM activities act
              JOIN assays a ON a.assay_id = act.assay_id
              JOIN variant_sequences vs ON vs.variant_id = a.variant_id
              WHERE a.variant_id IS NOT NULL
                AND act.standard_value IS NOT NULL
                AND act.molregno IS NOT NULL
            ),
            wt_act AS (
              SELECT a.tid AS tid,
                     act.molregno AS molregno,
                     act.standard_type AS standard_type,
                     act.standard_units AS standard_units,
                     act.standard_value AS wt_value,
                     act.activity_id AS wt_activity_id
              FROM activities act
              JOIN assays a ON a.assay_id = act.assay_id
              WHERE a.variant_id IS NULL
                AND act.standard_value IS NOT NULL
                AND act.molregno IS NOT NULL
            )
            SELECT COUNT(*) FROM (
              SELECT 1
              FROM var_act v
              JOIN wt_act w
                ON w.tid = v.tid
               AND w.molregno = v.molregno
               AND w.standard_type = v.standard_type
               AND ((w.standard_units = v.standard_units) OR (w.standard_units IS NULL AND v.standard_units IS NULL))
              GROUP BY v.tid, v.molregno, v.standard_type, v.standard_units, v.mutation
            )
            """
            try:
                pairing["n_triplets"] = _count(con, sql)
            except sqlite3.Error as exc:
                pairing["error"] = str(exc)
    con.close()
    n = pairing.get("n_triplets")
    gate = None
    if isinstance(n, int):
        gate = "pass" if n >= 500 else "fail"
    return {
        "sqlite_path": str(sqlite_path),
        "counts": counts,
        "pairing": pairing,
        "gate": {
            "rule": "comparable wild-type/mutant/compound triplets >= 500",
            "n_triplets": n,
            "result": gate,
        },
    }


def run() -> dict[str, Any]:
    ensure_dirs()
    sqlite_path = find_sqlite()
    extracted = None
    if sqlite_path is None:
        extracted = extract_tar_if_needed()
        sqlite_path = find_sqlite()
    if sqlite_path is None:
        doc = {
            "status": "blocked",
            "reason": "ChEMBL SQLite not present under data/raw/",
            "extracted": extracted,
            "retrieved_at": utc_now(),
            "counts": None,
            "gate": None,
        }
        (RESULTS / "l3_feasibility.json").write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        return doc
    analysis = analyse(sqlite_path)
    doc = {
        "status": "ok",
        "retrieved_at": utc_now(),
        "extracted": extracted,
        **analysis,
    }
    (RESULTS / "l3_feasibility.json").write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    return doc
