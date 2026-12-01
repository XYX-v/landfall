"""GBDT missense tables for the 250-gene list. No GNN and no frozen-test rescoring."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace, substitution_features  # noqa: E402
from pipeline.fetch_structures import fetch_alphafold  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import FEATURE_C, load_constraint, matrix  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
OUT = RESULTS / "panel_scores"


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    panel = _load(RESULTS / "gene_panel_250.json")["genes"]
    gbdt = pickle.load((RESULTS / "models" / "l1" / "gbdt.pkl").open("rb"))
    metrics = _load(RESULTS / "models" / "l1" / "metrics.json")
    cons = (_load(RESULTS / "conservation.json").get("genes") or {}) if (RESULTS / "conservation.json").exists() else {}
    constraint = {}
    tsv = ROOT / "data" / "raw" / "gnomad.v4.1.constraint_metrics.tsv"
    if tsv.exists():
        constraint = load_constraint(tsv, [g["symbol"] for g in panel if g.get("uniprot")])
    summary = []
    for gene in panel:
        symbol, acc = gene["symbol"], gene.get("uniprot")
        dest = OUT / f"l1_{symbol}.json"
        demo = DEMO / "scores" / f"l1_{symbol}.json"
        if dest.exists() or demo.exists():
            summary.append({"symbol": symbol, "status": "already_present"})
            continue
        if not acc:
            summary.append({"symbol": symbol, "status": "no_uniprot"})
            continue
        try:
            af = fetch_alphafold(acc)
            cif = Path(str(af.get("cif_path") or ""))
            if not cif.is_file():
                summary.append({"symbol": symbol, "status": "no_af"})
                print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
                continue
            trace = add_pocket_features(add_geometry(read_ca_trace(cif, keep_heavy=True)))
            rec = cons.get(symbol) or {}
            info = constraint.get(symbol) or {}
            rows = []
            keys = []
            for atom in trace:
                pos = int(atom["pos"])
                wt = str(atom.get("aa") or "X")
                if wt not in AA:
                    continue
                for alt in AA:
                    if alt == wt:
                        continue
                    feat = {
                        **substitution_features(wt, alt),
                        "plddt": atom.get("plddt"),
                        "burial": atom.get("burial"),
                        "in_pocket": 0.0,
                        "lig_dist": None,
                        "ss_H": atom.get("ss_H"),
                        "ss_E": atom.get("ss_E"),
                        "ss_C": atom.get("ss_C"),
                        "loeuf": info.get("loeuf"),
                        "mis_z": info.get("mis_z"),
                        "win_plddt": atom.get("win_plddt"),
                        "win_burial": atom.get("win_burial"),
                        "win_hydro": atom.get("win_hydro"),
                        "nb_charge": atom.get("nb_charge"),
                        "nb_polar": atom.get("nb_polar"),
                        "ss_boundary": atom.get("ss_boundary"),
                        "exposure": atom.get("exposure"),
                        "cleft": atom.get("cleft"),
                        "convexity": atom.get("convexity"),
                        **site_scores(rec, pos, wt, alt),
                    }
                    rows.append(feat)
                    keys.append((pos, wt, alt))
            if not rows:
                summary.append({"symbol": symbol, "status": "no_rows"})
                continue
            pred = gbdt.predict_proba(matrix(rows, FEATURE_C))[:, 1]
            payload = {
                "retrieved_at": utc_now(),
                "symbol": symbol,
                "uniprot": acc,
                "model_version": "l1-small-0.3",
                "data_version": metrics.get("data_version"),
                "git_commit": metrics.get("git_commit"),
                "predictor": "gbdt",
                "n": len(keys),
                "cells": [
                    {"pos": pos, "wt": wt, "alt": alt, "p_gbdt": round(float(pred[i]), 6)}
                    for i, (pos, wt, alt) in enumerate(keys)
                ],
                "note": "Panel GBDT table. Not a new test metric and not a GNN score.",
            }
            dest.write_text(json.dumps(payload, ensure_ascii=False) + "\n", encoding="utf-8")
            summary.append({"symbol": symbol, "status": "ok", "n": len(keys)})
        except Exception as exc:  # noqa: BLE001
            summary.append({"symbol": symbol, "status": "error", "error": f"{type(exc).__name__}: {exc}"})
        print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
    report = {"retrieved_at": utc_now(), "model_version": "l1-small-0.3", "genes": summary}
    (RESULTS / "panel_gbdt_precompute.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n": len(summary), "ok": sum(1 for r in summary if r["status"] == "ok")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
