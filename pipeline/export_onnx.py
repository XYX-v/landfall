"""Export frozen GBDT/MLP to ONNX if the converter is installed. Never invent a successful export."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402


def _try_sklearn(name: str, pkl: Path, n_in_guess: int) -> dict[str, Any]:
    rec: dict[str, Any] = {"name": name, "src": str(pkl), "status": "skipped"}
    if not pkl.exists():
        rec["status"] = "missing"
        return rec
    try:
        from skl2onnx import convert_sklearn
        from skl2onnx.common.data_types import FloatTensorType
    except ImportError:
        rec["status"] = "unverified"
        rec["error"] = "skl2onnx not installed"
        return rec
    try:
        import onnxruntime as ort
    except ImportError:
        rec["status"] = "unverified"
        rec["error"] = "onnxruntime not installed"
        return rec
    model = pickle.load(pkl.open("rb"))
    n_in = int(getattr(model, "n_features_in_", n_in_guess) or n_in_guess)
    dest = pkl.with_suffix(".onnx")
    try:
        onx = convert_sklearn(model, initial_types=[("x", FloatTensorType([None, n_in]))])
        dest.write_bytes(onx.SerializeToString())
        rng = np.random.default_rng(20261121)
        x = rng.normal(size=(8, n_in)).astype(np.float32)
        py = model.predict_proba(x)[:, 1]
        sess = ort.InferenceSession(str(dest), providers=["CPUExecutionProvider"])
        inp = sess.get_inputs()[0].name
        out_name = sess.get_outputs()[0].name
        onnx_out = sess.run([out_name], {inp: x})[0]
        if onnx_out.ndim == 2 and onnx_out.shape[1] > 1:
            onnx_p = onnx_out[:, 1]
        else:
            onnx_p = onnx_out.reshape(-1)
        diff = float(np.max(np.abs(py - onnx_p)))
        rec.update({"onnx": str(dest), "max_abs_diff": diff, "n_in": n_in})
        if diff > 1e-3:
            rec["status"] = "unverified"
            rec["error"] = "ONNX probabilities disagree with sklearn; do not use this file for scores"
        else:
            rec["status"] = "ok"
    except Exception as exc:  # noqa: BLE001
        rec["status"] = "unverified"
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["n_in"] = n_in
    return rec


def run() -> dict[str, Any]:
    ensure_dirs()
    checks = [
        _try_sklearn("l1_gbdt", RESULTS / "models" / "l1" / "gbdt.pkl", 26),
        _try_sklearn("l2_gbdt", RESULTS / "models" / "l2" / "gbdt.pkl", 28),
        _try_sklearn("l3_gbdt", RESULTS / "models" / "l3" / "gbdt.pkl", 16 + 64),
    ]
    payload = {
        "retrieved_at": utc_now(),
        "checks": checks,
        "note": "ONNX is optional. unverified means the converter failed or the probabilities disagree with sklearn. Official scores remain joblib/PyTorch.",
    }
    (RESULTS / "onnx_check.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
