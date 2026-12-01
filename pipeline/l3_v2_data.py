"""L3 v2 train-fold rows and ligand-distance lookup. Frozen test accessions are never scored."""

from __future__ import annotations

import json
import math
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_v2_features import (  # noqa: E402
    af_cif_path,
    af_ligand_distance,
    empty_struct_dist,
    local_cif_path,
    min_ligand_atom_distance,
    prefer_struct,
)
from landfall.structure_features import read_ca_trace  # noqa: E402
from pipeline.build_l2_panel import parse_sifts  # noqa: E402
from pipeline.paths import RAW, RESULTS, SLICES  # noqa: E402

MAX_CIF_BYTES = 40_000_000
SEED = 20261201
N_BOOT = 200


def frozen_test_accessions() -> set[str]:
    per = json.loads((RESULTS / "l3_per_target.json").read_text(encoding="utf-8"))
    return {str(row["accession"]) for row in per.get("test") or []}


def train_accessions() -> set[str]:
    per = json.loads((RESULTS / "l3_per_target.json").read_text(encoding="utf-8"))
    test = frozen_test_accessions()
    train = {str(row["accession"]) for row in per.get("train") or []}
    return {a for a in train if a not in test}


def load_train_rows() -> list[dict[str, Any]]:
    test = frozen_test_accessions()
    train = train_accessions()
    pairs = json.loads((SLICES / "l3" / "pairs.json").read_text(encoding="utf-8"))
    rows = [dict(r) for r in pairs if str(r.get("accession")) in train and str(r.get("accession")) not in test]
    if any(str(r.get("accession")) in test for r in rows):
        raise SystemExit("L3 v2 train rows leaked a frozen test accession")
    return rows


def matrix(rows: list[dict[str, Any]], cols: list[str]):
    import numpy as np

    x = np.full((len(rows), len(cols)), np.nan, dtype=float)
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            val = row.get(col)
            if val is None:
                continue
            if isinstance(val, float) and math.isnan(val):
                continue
            try:
                x[i, j] = float(val)
            except (TypeError, ValueError):
                continue
    return x


def _local_pdb_ids() -> set[str]:
    out: set[str] = set()
    folder = RAW / "pdb"
    if not folder.exists():
        return out
    for path in folder.glob("*.cif"):
        name = path.name.lower().replace("_updated.cif", "").replace(".cif", "")
        if len(name) == 4:
            out.add(name)
    return out


def _l2_by_uniprot() -> dict[str, dict[str, Any]]:
    path = RESULTS / "l2_labels.json"
    if not path.exists():
        return {}
    doc = json.loads(path.read_text(encoding="utf-8"))
    out: dict[str, dict[str, Any]] = {}
    for gene in doc.get("genes") or []:
        acc = str(gene.get("uniprot") or "")
        if not acc:
            continue
        out[acc] = {
            "pdb_ids": [str(x).lower() for x in (gene.get("pdb_ids") or [])],
            "ligand_positions": [int(x) for x in (gene.get("ligand_positions") or gene.get("positive_positions") or [])],
            "ligand_centers_af": list(gene.get("ligand_centers_af") or []),
        }
    return out


def _af_ca(acc: str, cache: dict[str, dict[int, tuple[float, float, float]]]) -> dict[int, tuple[float, float, float]]:
    if acc in cache:
        return cache[acc]
    path = af_cif_path(acc, slices=SLICES, raw=RAW)
    xyz: dict[int, tuple[float, float, float]] = {}
    if path is not None:
        try:
            for atom in read_ca_trace(path, keep_heavy=False):
                if atom.get("x") is None:
                    continue
                xyz[int(atom["pos"])] = (float(atom["x"]), float(atom["y"]), float(atom["z"]))
        except Exception:  # noqa: BLE001
            xyz = {}
    cache[acc] = xyz
    return xyz


def build_ligand_index(rows: list[dict[str, Any]]) -> dict[str, Any]:
    needed: dict[str, set[int]] = defaultdict(set)
    for row in rows:
        acc = str(row.get("accession") or "")
        pos = row.get("first_pos")
        if acc and pos is not None:
            needed[acc].add(int(pos))
    local_pdbs = _local_pdb_ids()
    sifts_path = RAW / "pdb_chain_uniprot.tsv.gz"
    sifts = parse_sifts(sifts_path) if sifts_path.exists() else {}
    l2 = _l2_by_uniprot()
    by_acc_pos: dict[str, dict[int, dict[str, float | None]]] = {}
    coverage = {
        "n_proteins": len(needed),
        "n_with_local_cif": 0,
        "n_with_cocrystal_dist": 0,
        "n_with_af_fallback": 0,
        "n_with_any_dist": 0,
        "n_with_pocket": 0,
        "n_l2_overlap": 0,
        "n_sifts": 0,
        "n_positions": int(sum(len(v) for v in needed.values())),
        "n_pos_with_dist": 0,
        "n_pos_with_pocket": 0,
        "cif_used": [],
        "skipped_fetch": True,
    }
    af_cache: dict[str, dict[int, tuple[float, float, float]]] = {}
    from landfall.mmcif import read_atoms

    for acc, positions in needed.items():
        crystal_map: dict[int, dict[str, float | None]] = {p: empty_struct_dist() for p in positions}
        cif_hit = None
        pdb_ids: list[str] = []
        sifts_pdbs = list(((sifts.get(acc) or {}).get("pdbs") or {}).keys())
        if sifts_pdbs:
            coverage["n_sifts"] += 1
        l2_rec = l2.get(acc) or {}
        if l2_rec:
            coverage["n_l2_overlap"] += 1
        for pdb_id in list(l2_rec.get("pdb_ids") or []) + sifts_pdbs:
            key = str(pdb_id).lower()
            if key in local_pdbs and key not in pdb_ids:
                pdb_ids.append(key)
        parsed = False
        for pdb_id in pdb_ids[:3]:
            path = local_cif_path(pdb_id, RAW / "pdb")
            if path is None or path.stat().st_size > MAX_CIF_BYTES:
                continue
            try:
                atoms = read_atoms(path)
            except Exception:  # noqa: BLE001
                continue
            parsed = True
            got = min_ligand_atom_distance(atoms, acc, positions)
            n_hit = sum(1 for rec in got.values() if rec.get("lig_dist_missing") == 0.0)
            if n_hit:
                crystal_map = got
                cif_hit = pdb_id
                break
            crystal_map = got
            cif_hit = cif_hit or pdb_id
        if parsed:
            coverage["n_with_local_cif"] += 1
        if cif_hit:
            coverage["cif_used"].append({"accession": acc, "pdb_id": cif_hit})
        ca = _af_ca(acc, af_cache)
        n_crystal = 0
        n_af = 0
        n_any = 0
        n_pocket = 0
        pos_map: dict[int, dict[str, float | None]] = {}
        for pos in positions:
            af = af_ligand_distance(
                ca,
                pos,
                ligand_centers=l2_rec.get("ligand_centers_af") or [],
                ligand_positions=l2_rec.get("ligand_positions") or [],
            )
            rec = prefer_struct(crystal_map.get(pos), af)
            pos_map[pos] = rec
            if rec.get("lig_source_cocrystal") == 1.0 and rec.get("lig_dist_missing") == 0.0:
                n_crystal += 1
            if rec.get("lig_source_af") == 1.0 and rec.get("lig_dist_missing") == 0.0:
                n_af += 1
            if rec.get("lig_dist_missing") == 0.0:
                n_any += 1
                coverage["n_pos_with_dist"] += 1
            if rec.get("pocket_missing") == 0.0:
                n_pocket += 1
                coverage["n_pos_with_pocket"] += 1
        by_acc_pos[acc] = pos_map
        if n_crystal:
            coverage["n_with_cocrystal_dist"] += 1
        if n_af:
            coverage["n_with_af_fallback"] += 1
        if n_any:
            coverage["n_with_any_dist"] += 1
        if n_pocket:
            coverage["n_with_pocket"] += 1
    coverage["frac_proteins_with_dist"] = coverage["n_with_any_dist"] / max(coverage["n_proteins"], 1)
    coverage["frac_positions_with_dist"] = coverage["n_pos_with_dist"] / max(coverage["n_positions"], 1)
    return {"by_acc_pos": by_acc_pos, "coverage": coverage}


def chembl_replicate_noise(sqlite_path: str, train_acc: set[str]) -> dict[str, Any]:
    path = Path(sqlite_path)
    if not path.exists():
        return {"status": "missing_sqlite"}
    con = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True)
    sql = """
    SELECT vs.accession AS accession,
           vs.mutation AS mutation,
           act.molregno AS molregno,
           act.standard_type AS standard_type,
           act.doc_id AS doc_id,
           COUNT(*) AS n,
           MIN(act.pchembl_value) AS lo,
           MAX(act.pchembl_value) AS hi,
           AVG(act.pchembl_value) AS mean_p
    FROM activities act
    JOIN assays a ON a.assay_id = act.assay_id
    JOIN variant_sequences vs ON vs.variant_id = a.variant_id
    WHERE a.variant_id IS NOT NULL
      AND act.pchembl_value IS NOT NULL
      AND act.molregno IS NOT NULL
      AND vs.tax_id = 9606
    GROUP BY vs.accession, vs.mutation, act.molregno, act.standard_type, act.doc_id
    """
    n_groups = 0
    n_multi = 0
    n_spread_ge03 = 0
    n_spread_ge1 = 0
    spreads: list[float] = []
    for rec in con.execute(sql):
        acc = rec[0] or ""
        if acc not in train_acc:
            continue
        n_groups += 1
        n = int(rec[5] or 0)
        if n < 2:
            continue
        n_multi += 1
        spread = float(rec[7]) - float(rec[6])
        spreads.append(spread)
        if spread >= 0.3:
            n_spread_ge03 += 1
        if spread >= 1.0:
            n_spread_ge1 += 1
    con.close()
    spreads.sort()
    def _pct(p: float) -> float | None:
        if not spreads:
            return None
        idx = min(len(spreads) - 1, max(0, int(round((p / 100.0) * (len(spreads) - 1)))))
        return float(spreads[idx])
    return {
        "status": "ok",
        "n_mutant_groups_train": n_groups,
        "n_groups_with_replicate": n_multi,
        "n_spread_ge_0.3": n_spread_ge03,
        "n_spread_ge_1.0": n_spread_ge1,
        "frac_replicate_spread_ge_1": None if n_multi == 0 else n_spread_ge1 / n_multi,
        "median_spread": _pct(50),
        "p90_spread": _pct(90),
        "note": "Same accession+mutation+molregno+standard_type+doc_id; pChEMBL max-min on the mutant side before averaging.",
    }
