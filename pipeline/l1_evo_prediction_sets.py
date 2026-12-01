"""Classification prediction sets and train-fold OOF curves for l1-evo-0.1.

Fit/cal/eval use training clusters only. The frozen official test is not scored.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import precision_recall_curve, roc_curve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import brier_score, calibration_points  # noqa: E402
from pipeline.l1_conformal import (  # noqa: E402
    MIN_N,
    PARAMS,
    _both_classes,
    _bucket,
    _features_for,
    _load,
    _quantile,
    _write,
)
from pipeline.l1_evo_gate import FEATURE_BOTH, _attach, _oof  # noqa: E402
from pipeline.l1_prediction_sets import _sets  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

VERSION = "l1-evo-0.1"


def _thin(xs: np.ndarray, ys: np.ndarray, n: int = 48) -> list[dict[str, float]]:
    if len(xs) == 0:
        return []
    idx = np.linspace(0, len(xs) - 1, min(n, len(xs))).astype(int)
    return [{"x": float(xs[i]), "y": float(ys[i])} for i in idx]


def _predict_both(model, rows: list[dict[str, Any]]) -> np.ndarray:
    if not rows:
        return np.zeros(0)
    return model.predict_proba(matrix(rows, FEATURE_BOTH))[:, 1]


def run() -> dict[str, Any]:
    ensure_dirs()
    saved = _load(RESULTS / "models" / "l1" / "rows.json")
    train_saved = [r for r in saved if r.get("split") == "train"]
    test_n = sum(1 for r in saved if r.get("split") == "test")
    panel = _load(CONFIG / "train_panel.json")
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    assign = _bucket(train_saved)
    featured = _attach(_features_for(train_saved), msa=True, esm=True, uniprot_of=uniprot_of)
    for row in featured:
        row["bucket"] = assign.get(str(row["cluster"]), "fit")
    fit = [r for r in featured if r["bucket"] == "fit"]
    cal = [r for r in featured if r["bucket"] == "cal"]
    ev = [r for r in featured if r["bucket"] == "eval"]
    groups = np.array([str(r.get("cluster") or r["symbol"]) for r in featured])
    y_all = np.array([int(r["y"]) for r in featured])
    oof = _oof(featured, groups, FEATURE_BOTH) if featured else np.zeros(0)
    oof_ok = bool(oof.size) and not np.any(np.isnan(oof))
    oof_brier = brier_score(y_all, oof) if oof_ok else None
    oof_cal = calibration_points(y_all, oof) if oof_ok else []
    curves: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "n": int(len(featured)),
        "source": "train-fold OOF",
        "model_version": VERSION,
        "official_test_used": False,
        "roc": [],
        "pr": [],
        "calibration": oof_cal,
        "brier": oof_brier,
    }
    if oof_ok and len(set(y_all.tolist())) == 2:
        fpr, tpr, _ = roc_curve(y_all, oof)
        rec, prec, _ = precision_recall_curve(y_all, oof)
        curves["roc"] = _thin(fpr, tpr)
        curves["pr"] = _thin(rec, prec)
    _write(RESULTS / "l1_evo_curves.json", curves)
    payload: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "model_version": VERSION,
        "official_test_used": False,
        "n_official_test_excluded": test_n,
        "method": "classification set, nonconformity 1-p(true class), isotonic fit on the calibration fold only; OOF Brier/calibration from train-cluster GroupKFold",
        "n_fit": len(fit),
        "n_cal": len(cal),
        "n_eval": len(ev),
        "n_train_oof": len(featured),
        "oof_brier": oof_brier,
        "calibration_bins": oof_cal,
        "nominal": 0.9,
    }
    if not (_both_classes(fit) and _both_classes(cal) and _both_classes(ev)):
        payload["status"] = "insufficient_classes"
        _write(RESULTS / "l1_evo_prediction_sets.json", payload)
        print(json.dumps({k: payload[k] for k in payload if k != "method"}, ensure_ascii=False), flush=True)
        return payload
    model = _gbdt(**PARAMS)
    model.fit(matrix(fit, FEATURE_BOTH), np.array([int(r["y"]) for r in fit]))
    raw_cal = _predict_both(model, cal)
    y_cal = np.array([int(r["y"]) for r in cal])
    iso = IsotonicRegression(out_of_bounds="clip")
    iso.fit(raw_cal, y_cal)
    p_cal = iso.predict(raw_cal)
    p_true = np.where(y_cal == 1, p_cal, 1.0 - p_cal)
    q = _quantile(1.0 - p_true)
    p_ev = iso.predict(_predict_both(model, ev))
    y_ev = np.array([int(r["y"]) for r in ev])
    sets = _sets(p_ev, q)
    covered = [int(y) in chosen for y, chosen in zip(y_ev, sets)]
    sizes = [len(s) for s in sets]
    both = sum(len(s) == 2 for s in sets) / len(sets)
    coverage = float(np.mean(covered))
    mean_size = float(np.mean(sizes))
    show = coverage >= 0.85 and both < 0.5 and len(cal) >= MIN_N and len(ev) >= MIN_N
    payload.update(
        {
            "q": q,
            "eval_coverage": coverage,
            "mean_set_size": mean_size,
            "fraction_both_classes": both,
            "status": "adequate" if show else "uncalibrated",
        }
    )
    _write(RESULTS / "l1_evo_prediction_sets.json", payload)
    print(json.dumps({k: payload[k] for k in payload if k not in {"method", "calibration_bins"}}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
