"""Train-fold gate: regress potency loss, score by predicted loss vs |delta_volume|.

The 55 test proteins are not scored. Does not replace the volume rule.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import FEATURE_TABLE, rule_score  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l3 import matrix  # noqa: E402


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    ensure_dirs()
    per = _load(RESULTS / "l3_per_target.json")
    test = {row["accession"] for row in per["test"]}
    train = {row["accession"] for row in per["train"]}
    pairs = [r for r in _load(SLICES / "l3" / "pairs.json") if r.get("accession") in train and r.get("accession") not in test]
    same_assay = [r for r in pairs if str(r.get("standard_type") or "") == "IC50"]
    y = np.array([int(r["y"]) for r in same_assay])
    groups = np.array([str(r["accession"]) for r in same_assay])
    loss = np.array([float(r["wt_pchembl"]) - float(r["mutant_pchembl"]) for r in same_assay])
    volume = np.array([float(rule_score(r, kind="volume") or 0.0) for r in same_assay])
    x = matrix(same_assay, FEATURE_TABLE)
    oof_reg = np.full(len(same_assay), np.nan)
    n_splits = min(3, len(set(groups.tolist())))
    for tr, te in GroupKFold(n_splits=n_splits).split(np.zeros(len(same_assay)), y, groups):
        model = HistGradientBoostingRegressor(max_depth=3, learning_rate=0.08, max_iter=120, random_state=20261201)
        model.fit(x[tr], loss[tr])
        oof_reg[te] = model.predict(x[te])
    class_m = auroc_auprc(y.tolist(), oof_reg.tolist())
    vol_m = auroc_auprc(y.tolist(), volume.tolist())
    gate = paired_delta_ci(y.tolist(), volume.tolist(), oof_reg.tolist(), metric="auprc")
    types = {}
    for r in same_assay:
        types[str(r.get("standard_type"))] = types.get(str(r.get("standard_type")), 0) + 1
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if gate["passed"] else "gate_fail",
        "adopted": False,
        "test_accessions_scored": False,
        "n_test_accessions_held_out": len(test),
        "n_rows": len(same_assay),
        "n_types": len(types),
        "type_counts_head": sorted(types.items(), key=lambda kv: -kv[1])[:12],
        "gate": "train OOF AUPRC of predicted (wt-mutant) pChEMBL vs |delta_volume|: delta >= 0.01 and paired bootstrap 95% CI lower > 0",
        "volume": vol_m,
        "regression": class_m,
        "paired_delta": gate,
        "features": FEATURE_TABLE,
        "note": "Primary slice is IC50 only (same assay type). Target is continuous potency loss. Binary y is only used for the AUPRC comparison. Frozen 55 test proteins are not scored. pChEMBL values are not input features.",
    }
    dest = RESULTS / "l3_delta_regression_train.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "n_rows", "volume", "regression", "paired_delta")}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
