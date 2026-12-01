"""Extract human same-document ChEMBL WT/mutant/compound pChEMBL pairs."""

from __future__ import annotations

import json
import sqlite3
import sys
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import attach_features, drop_label, parse_mutation, scaffold_key  # noqa: E402
from pipeline.l3_feasibility import find_sqlite  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402

SQL = """
WITH var_act AS (
  SELECT a.tid AS tid,
         act.molregno AS molregno,
         act.standard_type AS standard_type,
         vs.mutation AS mutation,
         vs.accession AS accession,
         AVG(act.pchembl_value) AS mutant_p,
         MIN(act.doc_id) AS mutant_doc,
         COUNT(*) AS n_mut_act
  FROM activities act
  JOIN assays a ON a.assay_id = act.assay_id
  JOIN variant_sequences vs ON vs.variant_id = a.variant_id
  WHERE a.variant_id IS NOT NULL
    AND act.pchembl_value IS NOT NULL
    AND act.molregno IS NOT NULL
    AND vs.tax_id = 9606
  GROUP BY a.tid, act.molregno, act.standard_type, vs.mutation, vs.accession
),
wt_act AS (
  SELECT a.tid AS tid,
         act.molregno AS molregno,
         act.standard_type AS standard_type,
         AVG(act.pchembl_value) AS wt_p,
         MIN(act.doc_id) AS wt_doc,
         COUNT(*) AS n_wt_act
  FROM activities act
  JOIN assays a ON a.assay_id = act.assay_id
  WHERE a.variant_id IS NULL
    AND act.pchembl_value IS NOT NULL
    AND act.molregno IS NOT NULL
  GROUP BY a.tid, act.molregno, act.standard_type
)
SELECT v.tid,
       v.molregno,
       v.standard_type,
       v.mutation,
       v.accession,
       v.mutant_p,
       w.wt_p,
       v.mutant_doc,
       w.wt_doc,
       v.n_mut_act,
       w.n_wt_act,
       td.pref_name,
       td.chembl_id,
       td.target_type,
       cs.canonical_smiles,
       cs.standard_inchi_key,
       cp.mw_freebase,
       cp.alogp,
       cp.hba,
       cp.hbd,
       cp.psa,
       cp.rtb,
       cp.aromatic_rings,
       cp.heavy_atoms,
       cp.qed_weighted,
       cp.num_ro5_violations
FROM var_act v
JOIN wt_act w
  ON w.tid = v.tid
 AND w.molregno = v.molregno
 AND w.standard_type = v.standard_type
JOIN target_dictionary td ON td.tid = v.tid
LEFT JOIN compound_structures cs ON cs.molregno = v.molregno
LEFT JOIN compound_properties cp ON cp.molregno = v.molregno
WHERE v.mutant_doc = w.wt_doc
"""


def _f(value: Any) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_sequences(con: sqlite3.Connection) -> dict[str, str]:
    out: dict[str, str] = {}
    for acc, seq in con.execute(
        "SELECT accession, sequence FROM variant_sequences WHERE tax_id = 9606 AND sequence IS NOT NULL"
    ):
        if not acc or not seq:
            continue
        prev = out.get(acc)
        if prev is None or len(seq) > len(prev):
            out[acc] = seq
    return out


def extract(sqlite_path: Path) -> dict[str, Any]:
    con = sqlite3.connect(f"file:{sqlite_path.as_posix()}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    seqs = load_sequences(con)
    rows: list[dict[str, Any]] = []
    n_raw = 0
    n_no_sub = 0
    for rec in con.execute(SQL):
        n_raw += 1
        mutation = rec["mutation"]
        subs = parse_mutation(mutation)
        if not subs:
            n_no_sub += 1
            continue
        wt_p = _f(rec["wt_p"])
        mut_p = _f(rec["mutant_p"])
        if wt_p is None or mut_p is None:
            continue
        acc = rec["accession"] or ""
        sequence = seqs.get(acc)
        row: dict[str, Any] = {
            "tid": int(rec["tid"]),
            "molregno": int(rec["molregno"]),
            "standard_type": rec["standard_type"],
            "mutation": mutation,
            "accession": acc,
            "target_name": rec["pref_name"],
            "target_chembl": rec["chembl_id"],
            "target_type": rec["target_type"],
            "wt_pchembl": wt_p,
            "mutant_pchembl": mut_p,
            "delta_pchembl": wt_p - mut_p,
            "doc_id": rec["mutant_doc"],
            "n_mut_act": int(rec["n_mut_act"] or 0),
            "n_wt_act": int(rec["n_wt_act"] or 0),
            "canonical_smiles": rec["canonical_smiles"],
            "standard_inchi_key": rec["standard_inchi_key"],
            "scaffold": scaffold_key(rec["standard_inchi_key"]),
            "mw_freebase": _f(rec["mw_freebase"]),
            "alogp": _f(rec["alogp"]),
            "hba": _f(rec["hba"]),
            "hbd": _f(rec["hbd"]),
            "psa": _f(rec["psa"]),
            "rtb": _f(rec["rtb"]),
            "aromatic_rings": _f(rec["aromatic_rings"]),
            "heavy_atoms": _f(rec["heavy_atoms"]),
            "qed_weighted": _f(rec["qed_weighted"]),
            "num_ro5_violations": _f(rec["num_ro5_violations"]),
            "seq_len": len(sequence) if sequence else None,
        }
        row["y"] = drop_label(wt_p, mut_p)
        row.update(attach_features(row, sequence))
        rows.append(row)
    con.close()
    counts = {
        "n_sql_same_doc": n_raw,
        "n_unparseable_mutation": n_no_sub,
        "n_pairs": len(rows),
        "n_pos": int(sum(r["y"] for r in rows)),
        "n_targets": len({r["accession"] for r in rows}),
        "n_tids": len({r["tid"] for r in rows}),
        "n_mols": len({r["molregno"] for r in rows}),
        "n_scaffolds": len({r["scaffold"] for r in rows}),
        "n_docs": len({r["doc_id"] for r in rows}),
        "standard_types": dict(Counter(r["standard_type"] for r in rows).most_common(20)),
        "target_types": dict(Counter(r["target_type"] for r in rows)),
    }
    return {"retrieved_at": utc_now(), "sqlite_path": str(sqlite_path), "counts": counts, "rows": rows}


def run() -> dict[str, Any]:
    ensure_dirs()
    out_dir = SLICES / "l3"
    out_dir.mkdir(parents=True, exist_ok=True)
    sqlite_path = find_sqlite()
    if sqlite_path is None:
        doc = {"status": "blocked", "reason": "ChEMBL SQLite not present", "retrieved_at": utc_now()}
        (RESULTS / "l3_extract.json").write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        return doc
    bundle = extract(sqlite_path)
    slim_path = out_dir / "pairs.json"
    keep = [
        "tid",
        "molregno",
        "standard_type",
        "mutation",
        "accession",
        "target_name",
        "target_chembl",
        "target_type",
        "wt_pchembl",
        "mutant_pchembl",
        "delta_pchembl",
        "doc_id",
        "canonical_smiles",
        "standard_inchi_key",
        "scaffold",
        "y",
        "seq_len",
        "n_subs_int",
        "first_pos",
        "first_wt",
        "first_mut",
    ]
    from landfall.l3_chembl import FEATURE_C

    keep.extend(FEATURE_C)
    slim = [{k: r.get(k) for k in keep} for r in bundle["rows"]]
    slim_path.write_text(json.dumps(slim, ensure_ascii=False) + "\n", encoding="utf-8")
    summary = {
        "status": "ok",
        "retrieved_at": bundle["retrieved_at"],
        "sqlite_path": bundle["sqlite_path"],
        "pairs_path": str(slim_path),
        "counts": bundle["counts"],
        "label": "y=1 if wt_pchembl - mutant_pchembl >= 1 (10-fold potency loss)",
        "pairing": "same tid + molregno + standard_type + doc_id; human variant_sequences.tax_id=9606; pchembl_value averaged within side",
    }
    (RESULTS / "l3_extract.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary["counts"], ensure_ascii=False), flush=True)
    return {**summary, "rows": slim}


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
