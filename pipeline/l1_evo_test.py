"""Score frozen L1 test once if the train-fold evo gate selected a candidate. Does not overwrite l1-small-0.3."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci, per_group_metrics  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l1_conformal import PARAMS, _features_for, _load  # noqa: E402
from pipeline.l1_evo_gate import FEATURE_BOTH, FEATURE_ESM, FEATURE_MSA  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

VERSION = "l1-evo-0.1"
COLS = {"msa": FEATURE_MSA, "esm": FEATURE_ESM, "msa+esm": FEATURE_BOTH}


def _cache_json(folder: Path, acc: str):
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _overlay(rows: list[dict], candidate: str, uniprot_of: dict[str, str]) -> list[dict]:
    use_msa = candidate in {"msa", "msa+esm"}
    use_esm = candidate in {"esm", "msa+esm"}
    out = []
    for row in rows:
        copy = dict(row)
        acc = copy.get("uniprot") or uniprot_of.get(copy["symbol"], "")
        copy["uniprot"] = acc
        if use_msa:
            copy.update(site_scores(_cache_json(CACHE / "swiss_msa", acc), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        if use_esm:
            copy.update(site_esm(_cache_json(CACHE / "esm", acc), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        out.append(copy)
    return out


def main() -> int:
    ensure_dirs()
    gate = _load(RESULTS / "l1_evo_gate.json")
    candidate = gate.get("candidate")
    if not candidate or gate.get("status") != "ok":
        print(json.dumps({"status": "skipped", "reason": "train-fold gate did not select a candidate"}), flush=True)
        return 0
    cols = COLS[candidate]
    official = _load(RESULTS / "models" / "l1" / "metrics.json")
    official_auroc = (((official.get("test") or {}).get("models") or {}).get("C_gbdt") or {}).get("auroc")
    panel = _load(CONFIG / "train_panel.json")
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    rows = _overlay(_features_for(_load(RESULTS / "models" / "l1" / "rows.json")), candidate, uniprot_of)
    train = [r for r in rows if r.get("split") == "train"]
    test = [r for r in rows if r.get("split") == "test"]
    model = _gbdt(**PARAMS)
    model.fit(matrix(train, cols), [int(r["y"]) for r in train])
    pred = model.predict_proba(matrix(test, cols))[:, 1]
    y = [int(r["y"]) for r in test]
    point = auroc_auprc(y, pred.tolist())
    ci = bootstrap_ci(y, pred.tolist(), n_boot=200, seed=20261201)
    delta = None if point.get("auroc") is None or official_auroc is None else float(point["auroc"]) - float(official_auroc)
    adopt = bool(delta is not None and delta >= 0.01)
    dest_dir = RESULTS / "models" / VERSION
    dest_dir.mkdir(parents=True, exist_ok=True)
    pickle.dump(model, (dest_dir / "gbdt.pkl").open("wb"))
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "model_version": VERSION,
        "candidate": candidate,
        "replaces_l1_small_0_3": False,
        "adopted": adopt,
        "official_test_used": True,
        "frozen_test_use_count": 3,
        "n_train": len(train),
        "n_test": len(test),
        "feature_cols": cols,
        "test": point,
        "test_ci": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "official_gbdt_test_auroc": official_auroc,
        "delta_vs_official": delta,
        "per_gene": per_group_metrics([{**r, "p": float(p)} for r, p in zip(test, pred)], score_key="p"),
        "coverage_test": {
            "msa": None if candidate == "esm" else sum(1 for r in test if r.get("cons") is not None),
            "esm": None if candidate == "msa" else sum(1 for r in test if r.get("esm_missing") == 0.0),
        },
        "train_gate": {k: gate.get(k) for k in ("candidate", "choice", "msa", "esm", "combo", "coverage")},
        "note": "Frozen test scored once. Official results/models/l1/metrics.json not overwritten. ESM pretraining may include homologs of test proteins. AlphaMissense is not a feature.",
    }
    (dest_dir / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (RESULTS / "l1_evo_test.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": "ok", "adopted": adopt, "test": point, "delta_vs_official": delta}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
