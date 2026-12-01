"""One more ONNX numerical check, in float64 and float32. Does not replace scores."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import joblib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402

MODELS = {
    "l1": 26,
    "l2": 33,
    "l3": 81,
}


def _prob(got) -> np.ndarray:
    items = got if isinstance(got, list) else [got]
    for item in items:
        if isinstance(item, list) and item and isinstance(item[0], dict):
            return np.array([float(row.get(1, row.get("1", 0.0))) for row in item])
        arr = np.asarray(item)
        if arr.dtype.kind == "f" and arr.ndim == 2 and arr.shape[1] > 1:
            return arr[:, 1].astype(float)
    raise TypeError("no probability output")


def _diff(model, session, x64: np.ndarray) -> float:
    sk = model.predict_proba(np.asarray(x64, dtype=np.float64))[:, 1]
    name = session.get_inputs()[0].name
    got = session.run(None, {name: np.asarray(x64, dtype=np.float32)})
    return float(np.max(np.abs(sk - _prob(got))))


def run() -> dict:
    import onnxruntime as ort

    ensure_dirs()
    rng = np.random.default_rng(20261119)
    rows = []
    for name, n_in in MODELS.items():
        folder = RESULTS / "models" / name
        model = joblib.load(folder / "gbdt.pkl")
        path = folder / "gbdt.onnx"
        rec = {"model": name, "n_in": n_in, "file": str(path)}
        if not path.exists():
            rec["status"] = "missing"
            rows.append(rec)
            continue
        session = ort.InferenceSession(str(path), providers=["CPUExecutionProvider"])
        x64 = rng.normal(size=(32, n_in))
        rec["max_abs_diff_before"] = _diff(model, session, x64)
        try:
            from skl2onnx import convert_sklearn
            from skl2onnx.common.data_types import FloatTensorType

            onx = convert_sklearn(
                model,
                initial_types=[("x", FloatTensorType([None, n_in]))],
                options={id(model): {"zipmap": False}},
            )
            path.write_bytes(onx.SerializeToString())
            session = ort.InferenceSession(str(path), providers=["CPUExecutionProvider"])
            rec["reconverted"] = True
        except Exception as exc:  # noqa: BLE001
            rec["reconverted"] = False
            rec["reconvert_error"] = f"{type(exc).__name__}: {exc}"
        rec["max_abs_diff"] = _diff(model, session, x64)
        rec["status"] = "ok" if rec["max_abs_diff"] <= 1e-3 else "unverified"
        if rec["status"] != "ok":
            rec["error"] = "ONNX probabilities disagree with sklearn; do not use this file for scores"
        rows.append(rec)
    payload = {"retrieved_at": utc_now(), "threshold": 1e-3, "models": rows}
    (RESULTS / "onnx_check.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
