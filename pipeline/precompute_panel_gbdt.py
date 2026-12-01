"""GBDT missense tables for the 250-gene list. No GNN and no frozen-test rescoring."""

from __future__ import annotations

import json
import pickle
import shutil
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace, substitution_features  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l1_evo_gate import FEATURE_BOTH  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, DEMO, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import FEATURE_C, load_constraint, load_pockets_by_uniprot, matrix  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
OUT = RESULTS / "panel_scores"
BACKUP = RESULTS / "backup_panel_l1_small"
L1_EVO = "l1-evo-0.1"
L1_SMALL = "l1-small-0.3"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False) + "\n", encoding="utf-8")


def _cache_json(folder: Path, acc: str):
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _backup_l1_small() -> list[str]:
    copied = []
    BACKUP.mkdir(parents=True, exist_ok=True)
    if OUT.exists():
        for path in sorted(OUT.glob("l1_*.json")):
            doc = _load(path)
            if doc.get("model_version") == L1_EVO:
                continue
            dest = BACKUP / path.name
            if dest.exists():
                continue
            shutil.copy2(path, dest)
            copied.append(str(dest))
    report = RESULTS / "panel_gbdt_precompute.json"
    if report.exists():
        dest = BACKUP / "panel_gbdt_precompute.json"
        if not dest.exists():
            old = _load(report)
            if old.get("model_version") != L1_EVO:
                shutil.copy2(report, dest)
                copied.append(str(dest))
    return copied


def _l1_version(path: Path) -> str | None:
    if not path.exists():
        return None
    return _load(path).get("model_version")


def _missing_tag(*, msa_ok: bool, esm_ok: bool) -> str | None:
    if msa_ok and esm_ok:
        return None
    if not msa_ok and not esm_ok:
        return "msa+esm"
    if not msa_ok:
        return "msa"
    return "esm"


def run_l1_small() -> int:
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
            cif = _af_path(acc)
            if cif is None or not cif.is_file():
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


def run_l1_evo() -> int:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    backed = _backup_l1_small()
    panel = _load(RESULTS / "gene_panel_250.json")["genes"]
    gbdt_path = RESULTS / "models" / L1_EVO / "gbdt.pkl"
    metrics = _load(RESULTS / "models" / L1_EVO / "metrics.json")
    gbdt = pickle.load(gbdt_path.open("rb"))
    cons = (_load(RESULTS / "conservation.json").get("genes") or {}) if (RESULTS / "conservation.json").exists() else {}
    constraint = {}
    panel_cfg = _load(CONFIG / "train_panel.json")
    constraint_path = ROOT / panel_cfg["constraint_tsv"]
    if constraint_path.exists():
        constraint = load_constraint(constraint_path, [g["symbol"] for g in panel if g.get("uniprot")])
    pockets = load_pockets_by_uniprot()
    summary = []
    n_rows = 0
    n_missing_cells = 0
    for gene in panel:
        symbol, acc = gene["symbol"], gene.get("uniprot")
        dest = OUT / f"l1_{symbol}.json"
        demo = DEMO / "scores" / f"l1_{symbol}.json"
        if _l1_version(dest) == L1_EVO:
            n_exist = int(_load(dest).get("n") or 0)
            n_rows += n_exist
            summary.append({"symbol": symbol, "status": "already_present", "n": n_exist, "model_version": L1_EVO})
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        if _l1_version(demo) == L1_EVO:
            shutil.copy2(demo, dest)
            n_exist = int(_load(dest).get("n") or 0)
            n_rows += n_exist
            summary.append({"symbol": symbol, "status": "copied_demo", "n": n_exist, "model_version": L1_EVO})
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        if not acc:
            summary.append({"symbol": symbol, "status": "no_uniprot", "model_version": L1_EVO})
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        cif = _af_path(acc)
        if cif is None or not cif.is_file():
            summary.append({"symbol": symbol, "status": "no_af", "uniprot": acc, "model_version": L1_EVO})
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        msa_rec = _cache_json(CACHE / "swiss_msa", acc)
        esm_rec = _cache_json(CACHE / "esm", acc)
        msa_ok = msa_rec is not None
        esm_ok = esm_rec is not None
        missing = _missing_tag(msa_ok=msa_ok, esm_ok=esm_ok)
        try:
            trace = add_pocket_features(add_geometry(read_ca_trace(cif, keep_heavy=True)))
            rec = cons.get(symbol) or {}
            info = constraint.get(symbol) or {}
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
                    cluster = site_scores(rec, pos, wt, alt)
                    msa = site_scores(msa_rec, pos, wt, alt)
                    esm = site_esm(esm_rec, pos, wt, alt)
                    feat = {
                        **substitution_features(wt, alt),
                        "plddt": atom.get("plddt"),
                        "burial": atom.get("burial"),
                        "in_pocket": 1.0 if pos in pocket else 0.0,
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
                        **cluster,
                        **msa,
                        **esm,
                    }
                    rows.append(feat)
                    keys.append((pos, wt, alt))
            if not rows:
                summary.append({"symbol": symbol, "status": "no_rows", "uniprot": acc, "model_version": L1_EVO})
                print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
                continue
            pred = None if missing else gbdt.predict_proba(matrix(rows, FEATURE_BOTH))[:, 1]
            cells = []
            n_ok = 0
            n_miss = 0
            if missing is not None:
                n_miss = len(keys)
            else:
                for i, (pos, wt, alt) in enumerate(keys):
                    cells.append({"pos": pos, "wt": wt, "alt": alt, "p_gbdt": round(float(pred[i]), 6)})
                    n_ok += 1
            payload = {
                "retrieved_at": utc_now(),
                "symbol": symbol,
                "uniprot": acc,
                "model_version": metrics.get("model_version") or L1_EVO,
                "data_version": metrics.get("data_version"),
                "git_commit": metrics.get("git_commit"),
                "predictor": "gbdt",
                "n": n_ok,
                "n_missing": n_miss,
                "missing": missing,
                "cells": cells,
                "note": "Panel GBDT table for l1-evo-0.1. Missing MSA/ESM sites are null, not 0. Not a new test metric and not a GNN score.",
            }
            dest.write_text(json.dumps(payload, ensure_ascii=False) + "\n", encoding="utf-8")
            n_rows += n_ok
            n_missing_cells += n_miss
            status = "ok" if missing is None else f"missing_{missing.replace('+', '_')}"
            summary.append(
                {
                    "symbol": symbol,
                    "status": status,
                    "n": n_ok,
                    "n_missing": n_miss,
                    "missing": missing,
                    "model_version": L1_EVO,
                }
            )
        except Exception as exc:  # noqa: BLE001
            summary.append({"symbol": symbol, "status": "error", "error": f"{type(exc).__name__}: {exc}", "model_version": L1_EVO})
        print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
    reasons: dict[str, int] = {}
    for row in summary:
        reasons[row["status"]] = reasons.get(row["status"], 0) + 1
    n_ok = sum(1 for r in summary if r["status"] in {"ok", "already_present", "copied_demo"})
    n_coverable = sum(1 for r in summary if r["status"] not in {"no_uniprot", "no_af"})
    report = {
        "retrieved_at": utc_now(),
        "model_version": L1_EVO,
        "backed_up": backed,
        "n_panel": len(panel),
        "n_covered": n_ok,
        "n_missing": len(panel) - n_ok,
        "n_rows": n_rows,
        "n_missing_cells": n_missing_cells,
        "n_with_features": n_coverable,
        "missing_reasons": reasons,
        "genes": summary,
        "note": "AlphaFold-missing proteins skipped. Sites without MSA/ESM caches are marked missing, not filled with 0. Frozen test unused.",
    }
    (RESULTS / "panel_evo_precompute.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (RESULTS / "panel_gbdt_precompute.json").write_text(json.dumps({k: report[k] for k in report if k != "genes"} | {"genes": summary, "model_version": L1_EVO}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n": len(summary), "ok": n_ok, "n_rows": n_rows, "missing_reasons": reasons, "model_version": L1_EVO}, ensure_ascii=False), flush=True)
    return 0


def main() -> int:
    version = sys.argv[1] if len(sys.argv) > 1 else L1_EVO
    if version in {L1_EVO, "evo"}:
        return run_l1_evo()
    if version in {L1_SMALL, "l1-small"}:
        return run_l1_small()
    print(json.dumps({"error": f"unknown version {version}"}, ensure_ascii=False), flush=True)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
