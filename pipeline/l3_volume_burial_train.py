"""Train-fold steric gate: |delta_volume| times burial or cleft. The 55 test proteins are not scored."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import rule_score  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402

GATE = 0.03


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _site(cache: dict, acc: str, pos):
    if acc not in cache:
        path = SLICES / "l3_site_geom" / f"{acc}.json"
        cache[acc] = _load(path) if path.exists() else {}
    block = (cache[acc].get("sites") or {})
    return block.get(str(pos)) or {}


def main() -> int:
    ensure_dirs()
    per = _load(RESULTS / "l3_per_target.json")
    test = {row["accession"] for row in per["test"]}
    train = {row["accession"] for row in per["train"]}
    pairs = [r for r in _load(SLICES / "l3" / "pairs.json") if r.get("accession") in train and r.get("accession") not in test]
    cache: dict = {}
    rows = []
    for row in pairs:
        site = _site(cache, str(row["accession"]), row.get("first_pos"))
        if site.get("burial") is None and site.get("cleft") is None:
            continue
        rows.append((row, float(site.get("burial") or 0.0), float(site.get("cleft") or 0.0)))
    y = np.array([int(r["y"]) for r, _, _ in rows])
    groups = np.array([r["accession"] for r, _, _ in rows])
    volume = np.array([float(rule_score(r, kind="volume") or 0.0) for r, _, _ in rows])
    burial = np.array([b for _, b, _ in rows])
    cleft = np.array([c for _, _, c in rows])
    oof_volume = np.full(len(rows), np.nan)
    oof_chosen = np.full(len(rows), np.nan)
    chosen_folds = []
    candidates = {"volume": volume, "volume_burial": volume * burial, "volume_cleft": volume * cleft}
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        best_name, best_auprc = "volume", -1.0
        for name, score in candidates.items():
            got = auroc_auprc(y[tr].tolist(), score[tr].tolist()).get("auprc") or -1.0
            if got > best_auprc:
                best_name, best_auprc = name, got
        oof_volume[te] = volume[te]
        oof_chosen[te] = candidates[best_name][te]
        chosen_folds.append(best_name)
    metrics = {
        "volume": auroc_auprc(y.tolist(), oof_volume.tolist()),
        "chosen_rule": auroc_auprc(y.tolist(), oof_chosen.tolist()),
    }
    delta = metrics["chosen_rule"]["auprc"] - metrics["volume"]["auprc"]
    passed = delta >= GATE
    payload = {
        "retrieved_at": utc_now(),
        "status": "ok" if passed else "gate_fail",
        "adopted": False,
        "model_version": None,
        "test_accessions_scored": False,
        "n_test_accessions_held_out": len(test),
        "n_rows": len(rows),
        "gate": "train OOF AUPRC must beat |delta_volume| by at least 0.03",
        "folds_chose": chosen_folds,
        "metrics": metrics,
        "delta_auprc": delta,
        "note": "Each fold chooses volume, volume*burial, or volume*cleft on the other train proteins. Burial and cleft are ligand-free. The 55 test proteins are not scored.",
    }
    (RESULTS / "l3_volume_burial_train.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "delta_auprc", "n_rows", "folds_chose")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
