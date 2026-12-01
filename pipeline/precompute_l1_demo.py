"""GBDT scores for every missense on the 3 demo genes. GNN is not run (CPU)."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, l2_table_row, read_ca_trace, substitution_features  # noqa: E402
from pipeline.close_spec_reports import _af_path as af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l1 import FEATURE_C, matrix  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix as matrix_l2  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False) + "\n", encoding="utf-8")


def run() -> dict[str, Any]:
    ensure_dirs()
    gbdt_path = RESULTS / "models" / "l1" / "gbdt.pkl"
    metrics = _load(RESULTS / "models" / "l1" / "metrics.json")
    gbdt = pickle.load(gbdt_path.open("rb"))
    l2_path = RESULTS / "models" / "l2" / "gbdt.pkl"
    l2_gbdt = pickle.load(l2_path.open("rb")) if l2_path.exists() else None
    l2_metrics = _load(RESULTS / "models" / "l2" / "metrics.json") if (RESULTS / "models" / "l2" / "metrics.json").exists() else {}
    genes_cfg = _load(CONFIG / "genes.json")
    cons_doc = {}
    cons_path = RESULTS / "conservation.json"
    if cons_path.exists():
        cons_doc = (_load(cons_path).get("genes")) or {}
    l1_rows = _load(RESULTS / "models" / "l1" / "rows.json") if (RESULTS / "models" / "l1" / "rows.json").exists() else []
    pockets: dict[str, set[int]] = {}
    l2_labels = RESULTS / "l2_labels.json"
    if l2_labels.exists():
        for gene in _load(l2_labels).get("genes") or []:
            acc = gene.get("uniprot")
            if acc:
                pockets[acc] = {int(p) for p in gene.get("positive_positions") or []}
    out_dir = DEMO / "scores"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = []
    for gene in genes_cfg.get("demo_genes") or []:
        symbol = gene["symbol"]
        acc = gene["uniprot"]
        path = af_path(acc)
        if (out_dir / f"l1_{symbol}.json").exists() and (out_dir / f"l2_{symbol}.json").exists():
            summary.append({"symbol": symbol, "status": "already_present"})
            continue
        if path is None:
            summary.append({"symbol": symbol, "status": "no_af"})
            continue
        trace = add_pocket_features(add_geometry(read_ca_trace(path, keep_heavy=True)))
        proto = next((r for r in l1_rows if r.get("symbol") == symbol), {})
        rec = cons_doc.get(symbol) or {}
        pocket = pockets.get(acc) or set()
        rows: list[dict[str, Any]] = []
        keys: list[tuple[int, str, str]] = []
        for atom in trace:
            pos = int(atom["pos"])
            wt = str(atom.get("aa") or "X")
            if wt not in AA:
                continue
            for alt in AA:
                if alt == wt:
                    continue
                sub = substitution_features(wt, alt)
                evo = site_scores(rec, pos, wt, alt)
                feat = {
                    **sub,
                    "plddt": atom.get("plddt"),
                    "burial": atom.get("burial"),
                    "in_pocket": 1.0 if pos in pocket else 0.0,
                    "lig_dist": None,
                    "ss_H": atom.get("ss_H"),
                    "ss_E": atom.get("ss_E"),
                    "ss_C": atom.get("ss_C"),
                    "loeuf": proto.get("loeuf"),
                    "mis_z": proto.get("mis_z"),
                    "win_plddt": atom.get("win_plddt"),
                    "win_burial": atom.get("win_burial"),
                    "win_hydro": atom.get("win_hydro"),
                    "nb_charge": atom.get("nb_charge"),
                    "nb_polar": atom.get("nb_polar"),
                    "ss_boundary": atom.get("ss_boundary"),
                    "exposure": atom.get("exposure"),
                    "cleft": atom.get("cleft"),
                    "convexity": atom.get("convexity"),
                    **evo,
                }
                rows.append(feat)
                keys.append((pos, wt, alt))
        if not rows:
            summary.append({"symbol": symbol, "status": "no_rows"})
            continue
        pred = gbdt.predict_proba(matrix(rows, FEATURE_C))[:, 1]
        cells = [{"pos": pos, "wt": wt, "alt": alt, "p_gbdt": round(float(pred[i]), 6)} for i, (pos, wt, alt) in enumerate(keys)]
        payload = {
            "retrieved_at": utc_now(),
            "symbol": symbol,
            "uniprot": acc,
            "model_version": metrics.get("model_version"),
            "data_version": metrics.get("data_version"),
            "git_commit": metrics.get("git_commit"),
            "predictor": "gbdt",
            "n": len(cells),
            "cells": cells,
            "note": "Demo-gene missense table for Landfall GBDT. Not AlphaMissense. GNN not scored here.",
        }
        dest = out_dir / f"l1_{symbol}.json"
        _write(dest, payload)
        web_dir = WEB_DEMO / "scores"
        web_dir.mkdir(parents=True, exist_ok=True)
        _write(web_dir / f"l1_{symbol}.json", payload)
        summary.append({"symbol": symbol, "status": "ok", "n": len(cells), "path": str(dest)})
        if l2_gbdt is not None:
            l2_rows = []
            for atom in trace:
                row = l2_table_row(atom)
                row["protein_pos"] = int(atom["pos"])
                l2_rows.append(row)
            l2_pred = l2_gbdt.predict_proba(matrix_l2(l2_rows, L2_FEATURES))[:, 1]
            l2_payload = {
                "retrieved_at": utc_now(),
                "symbol": symbol,
                "uniprot": acc,
                "model_version": l2_metrics.get("model_version"),
                "predictor": "gbdt",
                "n": len(l2_rows),
                "residues": [
                    {"pos": int(l2_rows[i]["protein_pos"]), "p_gbdt": round(float(l2_pred[i]), 6)}
                    for i in range(len(l2_rows))
                ],
                "note": "Residue scores on the AlphaFold trace. Not a new test metric.",
            }
            l2_dest = out_dir / f"l2_{symbol}.json"
            _write(l2_dest, l2_payload)
            _write(web_dir / f"l2_{symbol}.json", l2_payload)
    doc = {"retrieved_at": utc_now(), "genes": summary}
    (RESULTS / "l1_demo_precompute.json").write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(doc, ensure_ascii=False), flush=True)
    return doc


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
