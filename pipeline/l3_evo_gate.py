"""L3 train-fold gate: volume rule vs small GBDT that also sees MSA/ESM site scores. Test proteins not scored."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.l3_chembl import MUT_FEATURES, rule_score  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402
from pipeline.l1_conformal import PARAMS  # noqa: E402

COLS = MUT_FEATURES + ["mut_logratio", "msa_depth", "esm_llr", "esm_wt_logp", "esm_missing"]


def _cache_json(folder: Path, acc: str):
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    ensure_dirs()
    per = json.loads((RESULTS / "l3_per_target.json").read_text(encoding="utf-8"))
    test = {row["accession"] for row in per["test"]}
    train = {row["accession"] for row in per["train"]}
    pairs = [r for r in json.loads((SLICES / "l3" / "pairs.json").read_text(encoding="utf-8")) if r.get("accession") in train and r.get("accession") not in test]
    rows = []
    volume = []
    for row in pairs:
        acc = str(row["accession"])
        pos = int(row["first_pos"])
        wt = row.get("first_wt") or "X"
        mut = (row.get("first_mut") or "")[:1] or "X"
        copy = dict(row)
        copy.update(site_scores(_cache_json(CACHE / "swiss_msa", acc), pos, wt, mut))
        copy.update(site_esm(_cache_json(CACHE / "esm", acc), pos, wt, mut))
        rows.append(copy)
        volume.append(float(rule_score(row, kind="volume") or 0.0))
    y = np.array([int(r["y"]) for r in rows])
    groups = np.array([str(r["accession"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    x = matrix(rows, COLS)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        model = _gbdt(**PARAMS)
        model.fit(x[tr], y[tr])
        oof[te] = model.predict_proba(x[te])[:, 1]
    gate = paired_delta_ci(y.tolist(), volume, oof.tolist(), metric="auprc")
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if gate.get("passed") else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l3-small-0.1",
        "official_test_used": False,
        "n": len(rows),
        "n_proteins": len(set(groups.tolist())),
        "volume_rule": auroc_auprc(y.tolist(), volume),
        "gbdt_evo": auroc_auprc(y.tolist(), oof.tolist()),
        "paired_delta": gate,
        "coverage": {
            "msa": sum(1 for r in rows if r.get("mut_logratio") is not None) / max(len(rows), 1),
            "esm": sum(1 for r in rows if r.get("esm_missing") == 0.0) / max(len(rows), 1),
        },
        "note": "Train accessions only. Product remains the volume rule unless this gate passes; frozen test not scored this round.",
    }
    (RESULTS / "l3_evo_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "paired_delta": gate, "coverage": payload["coverage"]}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
