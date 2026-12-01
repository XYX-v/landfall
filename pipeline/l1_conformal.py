"""Split-conformal intervals for L1, checked on an inner train fold.

The official test clusters are not used to fit, calibrate, or decide coverage.
l1-small-0.3 is not replaced.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.structure_features import add_geometry, read_ca_trace, substitution_features  # noqa: E402
from landfall.conservation import site_scores  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l1 import FEATURE_C, _gbdt, load_constraint, load_pockets_by_uniprot, matrix  # noqa: E402

PARAMS = {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120, "seed": 20261119}
ALPHA = 0.1
MIN_N = 200


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _bucket(train: list[dict[str, Any]]) -> dict[str, str]:
    clusters = sorted({str(r["cluster"]) for r in train})
    rng = np.random.default_rng(PARAMS["seed"])
    order = list(rng.permutation(clusters))
    n_cal = max(1, int(round(len(order) * 0.2)))
    n_eval = max(1, int(round(len(order) * 0.2)))
    assign = {}
    for i, cluster in enumerate(order):
        if i < n_cal:
            assign[cluster] = "cal"
        elif i < n_cal + n_eval:
            assign[cluster] = "eval"
        else:
            assign[cluster] = "fit"
    return assign


def _both_classes(rows: list[dict[str, Any]]) -> bool:
    return len({int(r["y"]) for r in rows}) == 2


def _quantile(resid: np.ndarray) -> float:
    n = int(resid.size)
    k = int(np.ceil((n + 1) * (1.0 - ALPHA)))
    k = min(max(k, 1), n)
    ordered = np.sort(resid)
    return float(ordered[k - 1])


def _features_for(rows: list[dict[str, Any]], cons: dict[str, Any] | None = None) -> list[dict[str, Any]]:
    symbols = sorted({r["symbol"] for r in rows})
    panel = _load(CONFIG / "train_panel.json")
    uniprot = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    constraint = load_constraint(ROOT / panel["constraint_tsv"], symbols)
    pockets = load_pockets_by_uniprot()
    if cons is None:
        cons = (_load(RESULTS / "conservation.json").get("genes") or {}) if (RESULTS / "conservation.json").exists() else {}
    traces: dict[str, list] = {}
    for symbol in symbols:
        path = _af_path(uniprot.get(symbol, ""))
        if path is None:
            continue
        traces[symbol] = add_geometry(read_ca_trace(path))
        print(json.dumps({"geometry": symbol, "L": len(traces[symbol])}, ensure_ascii=False), flush=True)
    out = []
    for row in rows:
        atom = next((t for t in traces.get(row["symbol"], []) if int(t["pos"]) == int(row["protein_pos"])), None)
        if atom is None:
            continue
        feat = {
            **row,
            **substitution_features(row["aa_ref"], row["aa_alt"]),
            "plddt": atom.get("plddt"),
            "burial": atom.get("burial"),
            "ss_H": atom.get("ss_H"),
            "ss_E": atom.get("ss_E"),
            "ss_C": atom.get("ss_C"),
            "in_pocket": 1.0 if int(row["protein_pos"]) in pockets.get(uniprot.get(row["symbol"], ""), set()) else 0.0,
            "lig_dist": None,
            "loeuf": (constraint.get(row["symbol"]) or {}).get("loeuf"),
            "mis_z": (constraint.get(row["symbol"]) or {}).get("mis_z"),
            "win_plddt": atom.get("win_plddt"),
            "win_burial": atom.get("win_burial"),
            "win_hydro": atom.get("win_hydro"),
            "nb_charge": atom.get("nb_charge"),
            "nb_polar": atom.get("nb_polar"),
            "ss_boundary": atom.get("ss_boundary"),
            "exposure": atom.get("exposure"),
            "cleft": atom.get("cleft"),
            "convexity": atom.get("convexity"),
            **site_scores(cons.get(row["symbol"]), int(row["protein_pos"]), row["aa_ref"], row["aa_alt"]),
        }
        out.append(feat)
    return out


def _predict(model, rows: list[dict[str, Any]]) -> np.ndarray:
    if not rows:
        return np.zeros(0)
    return model.predict_proba(matrix(rows, FEATURE_C))[:, 1]


def _apply_demo(model, q: float | None, show: bool, assign: dict[str, str]) -> list[dict[str, Any]]:
    panel = _load(CONFIG / "train_panel.json")
    uniprot = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    pockets = load_pockets_by_uniprot()
    cons = (_load(RESULTS / "conservation.json").get("genes") or {}) if (RESULTS / "conservation.json").exists() else {}
    constraint = load_constraint(ROOT / panel["constraint_tsv"], list(uniprot))
    notes = []
    genes = _load(CONFIG / "genes.json").get("demo_genes") or []
    # Only genes that already have a workbench bundle.
    for gene in genes:
        symbol = gene["symbol"]
        path = DEMO / "genes" / f"{symbol}.json"
        if not path.exists():
            notes.append({"symbol": symbol, "status": "no_bundle"})
            continue
        doc = _load(path)
        at = ((doc.get("models") or {}).get("l1") or {}).get("at_query") or {}
        pos, ref, alt = at.get("protein_pos"), at.get("aa_ref"), at.get("aa_alt")
        if not show or q is None or pos is None or not ref or not alt:
            at["interval_note"] = "区间未校准"
            at.pop("interval_low", None)
            at.pop("interval_high", None)
            doc.setdefault("models", {}).setdefault("l1", {})["at_query"] = at
            _write(path, doc)
            web = WEB_DEMO / "genes" / path.name
            if web.exists():
                _write(web, doc)
            notes.append({"symbol": symbol, "status": "uncalibrated"})
            continue
        af = _af_path(uniprot.get(symbol, gene.get("uniprot", "")))
        trace = add_geometry(read_ca_trace(af)) if af is not None else []
        atom = next((t for t in trace if int(t["pos"]) == int(pos)), None)
        if atom is None:
            at["interval_note"] = "区间未校准"
            notes.append({"symbol": symbol, "status": "no_site"})
        else:
            feat = {
                "symbol": symbol,
                "y": 0,
                **substitution_features(str(ref), str(alt)),
                "plddt": atom.get("plddt"),
                "burial": atom.get("burial"),
                "ss_H": atom.get("ss_H"),
                "ss_E": atom.get("ss_E"),
                "ss_C": atom.get("ss_C"),
                "in_pocket": 1.0 if int(pos) in pockets.get(uniprot.get(symbol, ""), set()) else 0.0,
                "lig_dist": None,
                "loeuf": (constraint.get(symbol) or {}).get("loeuf"),
                "mis_z": (constraint.get(symbol) or {}).get("mis_z"),
                "win_plddt": atom.get("win_plddt"),
                "win_burial": atom.get("win_burial"),
                "win_hydro": atom.get("win_hydro"),
                "nb_charge": atom.get("nb_charge"),
                "nb_polar": atom.get("nb_polar"),
                "ss_boundary": atom.get("ss_boundary"),
                "exposure": atom.get("exposure"),
                "cleft": atom.get("cleft"),
                "convexity": atom.get("convexity"),
                **site_scores(cons.get(symbol), int(pos), str(ref), str(alt)),
            }
            p = float(_predict(model, [feat])[0])
            lo = max(0.0, p - q)
            hi = min(1.0, p + q)
            at["interval_low"] = round(lo, 4)
            at["interval_high"] = round(hi, 4)
            at["interval_note"] = f"90% [{lo:.3f}, {hi:.3f}]"
            notes.append({"symbol": symbol, "status": "shown", "p": p, "low": lo, "high": hi, "bucket": assign.get(str(at.get("cluster") or ""), None)})
        doc.setdefault("models", {}).setdefault("l1", {})["at_query"] = at
        _write(path, doc)
        web = WEB_DEMO / "genes" / path.name
        if web.exists():
            _write(web, doc)
    return notes


def run() -> dict[str, Any]:
    ensure_dirs()
    saved = _load(RESULTS / "models" / "l1" / "rows.json")
    train_saved = [r for r in saved if r.get("split") == "train"]
    test_n = sum(1 for r in saved if r.get("split") == "test")
    assign = _bucket(train_saved)
    featured = _features_for(train_saved)
    for row in featured:
        row["bucket"] = assign.get(str(row["cluster"]), "fit")
    fit = [r for r in featured if r["bucket"] == "fit"]
    cal = [r for r in featured if r["bucket"] == "cal"]
    ev = [r for r in featured if r["bucket"] == "eval"]
    payload: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "model_version_unchanged": "l1-small-0.3",
        "official_test_used": False,
        "n_official_test_excluded": test_n,
        "params": PARAMS,
        "alpha": ALPHA,
        "mut_logratio": "missing when conservation.json has no alignment columns",
        "n_fit": len(fit),
        "n_cal": len(cal),
        "n_eval": len(ev),
    }
    show = False
    model = None
    q = None
    if not (_both_classes(fit) and _both_classes(cal) and _both_classes(ev)):
        payload["status"] = "insufficient_classes"
    else:
        model = _gbdt(**PARAMS)
        model.fit(matrix(fit, FEATURE_C), np.array([int(r["y"]) for r in fit]))
        p_cal = _predict(model, cal)
        y_cal = np.array([int(r["y"]) for r in cal], dtype=float)
        q = _quantile(np.abs(y_cal - p_cal))
        p_ev = _predict(model, ev)
        y_ev = np.array([int(r["y"]) for r in ev], dtype=float)
        covered = np.abs(y_ev - p_ev) <= q
        coverage = float(covered.mean()) if covered.size else None
        payload.update({"q": q, "eval_coverage": coverage, "nominal": 1.0 - ALPHA})
        show = (
            coverage is not None
            and coverage >= 0.85
            and q < 0.5
            and len(cal) >= MIN_N
            and len(ev) >= MIN_N
        )
        payload["status"] = "adequate" if show else "uncalibrated"
        payload["show_rule"] = "eval coverage >= 0.85, q < 0.5, and both inner folds have at least 200 rows"
    payload["demo"] = _apply_demo(model, q, show and model is not None, assign)
    _write(RESULTS / "l1_conformal.json", payload)
    print(json.dumps({k: payload[k] for k in ("status", "n_fit", "n_cal", "n_eval", "q", "eval_coverage", "demo") if k in payload}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
