"""Patch demo index files with l1-evo OOF curves and prediction-set sizes."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.paths import DEMO, RESULTS, WEB_DEMO  # noqa: E402

VERSION = "l1-evo-0.1"


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    curves = _load(RESULTS / "l1_evo_curves.json")
    sets = _load(RESULTS / "l1_evo_prediction_sets.json")
    n_eval = int(sets.get("n_eval") or 0)
    both_frac = float(sets.get("fraction_both_classes") or 0.0)
    both = int(round(both_frac * n_eval)) if n_eval else 0
    sizes = [{"size": 2, "n": both}, {"size": 1, "n": max(n_eval - both, 0)}] if n_eval else []
    block = {
        "model_version": sets.get("model_version") or curves.get("model_version") or VERSION,
        "n": curves.get("n"),
        "source": curves.get("source"),
        "official_test_used": False,
        "roc": curves.get("roc") or [],
        "pr": curves.get("pr") or [],
        "set_sizes": sizes,
        "calibration_gbdt": curves.get("calibration") or sets.get("calibration_bins") or [],
        "eval_coverage": sets.get("eval_coverage"),
        "mean_set_size": sets.get("mean_set_size"),
        "oof_brier": sets.get("oof_brier") or curves.get("brier"),
        "status": sets.get("status"),
    }
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        doc = _load(path)
        doc["l1_evo"] = block
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"l1_evo": {k: block[k] for k in block if k not in {"roc", "pr", "calibration_gbdt"}}}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
