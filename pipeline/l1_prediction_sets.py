"""Classification prediction sets for L1, fit on train clusters only."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.isotonic import IsotonicRegression

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.l1_conformal import (  # noqa: E402
    FEATURE_C,
    MIN_N,
    PARAMS,
    _both_classes,
    _bucket,
    _features_for,
    _load,
    _predict,
    _quantile,
    _write,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402


def _sets(prob: np.ndarray, q: float) -> list[list[int]]:
    out = []
    for p in prob:
        chosen = [c for c, score in ((0, 1.0 - (1.0 - p)), (1, p)) if (1.0 - score) <= q]
        out.append(chosen or [0, 1])
    return out


def run() -> dict[str, Any]:
    ensure_dirs()
    saved = _load(RESULTS / "models" / "l1" / "rows.json")
    train_saved = [r for r in saved if r.get("split") == "train"]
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
        "method": "classification set, nonconformity 1-p(true class), isotonic fit on the calibration fold only",
        "n_fit": len(fit),
        "n_cal": len(cal),
        "n_eval": len(ev),
    }
    if not (_both_classes(fit) and _both_classes(cal) and _both_classes(ev)):
        payload["status"] = "insufficient_classes"
        _write(RESULTS / "l1_prediction_sets.json", payload)
        print(json.dumps({k: payload[k] for k in payload if k != "method"}, ensure_ascii=False), flush=True)
        return payload
    else:
        model = _gbdt(**PARAMS)
        model.fit(matrix(fit, FEATURE_C), np.array([int(r["y"]) for r in fit]))
        raw_cal = _predict(model, cal)
        y_cal = np.array([int(r["y"]) for r in cal])
        iso = IsotonicRegression(out_of_bounds="clip")
        iso.fit(raw_cal, y_cal)
        p_cal = iso.predict(raw_cal)
        p_true = np.where(y_cal == 1, p_cal, 1.0 - p_cal)
        q = _quantile(1.0 - p_true)
        p_ev = iso.predict(_predict(model, ev))
        y_ev = np.array([int(r["y"]) for r in ev])
        sets = _sets(p_ev, q)
        covered = [int(y) in chosen for y, chosen in zip(y_ev, sets)]
        both = sum(len(s) == 2 for s in sets) / len(sets)
        coverage = float(np.mean(covered))
        show = coverage >= 0.85 and both < 0.5 and len(cal) >= MIN_N and len(ev) >= MIN_N
        payload.update(
            {
                "q": q,
                "eval_coverage": coverage,
                "fraction_both_classes": both,
                "nominal": 0.9,
                "status": "adequate" if show else "uncalibrated",
            }
        )
        note = "区间未校准" if not show else "90% prediction set"
        _write(RESULTS / "l1_prediction_sets.json", payload)
        for symbol in ("BRAF", "EGFR", "KRAS"):
            for folder in (DEMO, WEB_DEMO):
                path = folder / "genes" / f"{symbol}.json"
                if not path.exists():
                    continue
                doc = _load(path)
                at = ((doc.get("models") or {}).get("l1") or {}).get("at_query")
                if not isinstance(at, dict):
                    continue
                at["interval_note"] = note
                at.pop("interval_low", None)
                at.pop("interval_high", None)
                doc.setdefault("models", {}).setdefault("l1", {})["at_query"] = at
                _write(path, doc)
    print(json.dumps({k: payload[k] for k in payload if k != "method"}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
