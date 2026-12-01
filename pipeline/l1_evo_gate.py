"""Train-fold gate for Swiss-Prot MSA and ESM features. Does not score the frozen L1 test."""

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
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l1_conformal import FEATURE_C, PARAMS, _features_for, _load  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

MSA_EXTRA = ["msa_depth", "msa_gap_frac"]
ESM_EXTRA = ["esm_llr", "esm_wt_logp", "esm_missing"]
FEATURE_MSA = FEATURE_C + MSA_EXTRA
FEATURE_ESM = FEATURE_C + ESM_EXTRA
FEATURE_BOTH = FEATURE_C + MSA_EXTRA + ESM_EXTRA


def _cache_json(folder: Path, acc: str) -> dict | None:
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _oof(rows: list[dict], groups: np.ndarray, cols: list[str]) -> np.ndarray:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    x = matrix(rows, cols)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        model = _gbdt(**PARAMS)
        model.fit(x[tr], y[tr])
        oof[te] = model.predict_proba(x[te])[:, 1]
    return oof


def _attach(rows: list[dict], *, msa: bool, esm: bool, uniprot_of: dict[str, str]) -> list[dict]:
    out = []
    for row in rows:
        copy = dict(row)
        acc = copy.get("uniprot") or uniprot_of.get(copy["symbol"], "")
        copy["uniprot"] = acc
        if msa:
            rec = _cache_json(CACHE / "swiss_msa", acc)
            extra = site_scores(rec, int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"])
            copy.update(extra)
        if esm:
            rec = _cache_json(CACHE / "esm", acc)
            extra = site_esm(rec, int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"])
            copy.update(extra)
        out.append(copy)
    return out


def _cov(rows: list[dict], key: str) -> dict:
    n = len(rows)
    if key == "msa":
        k = sum(1 for r in rows if r.get("cons") is not None and r.get("cons_missing") == 0.0)
    else:
        k = sum(1 for r in rows if r.get("esm_missing") == 0.0)
    return {"n": n, "n_present": k, "frac": None if n == 0 else k / n}


def _pick(msa_gate: dict, esm_gate: dict, combo_gate: dict) -> dict:
    msa_ok = bool(msa_gate.get("passed"))
    esm_ok = bool(esm_gate.get("passed"))
    if msa_ok and esm_ok:
        if combo_gate.get("passed"):
            return {"candidate": "msa+esm", "reason": "both singles passed and combo vs base passed"}
        msa_d = msa_gate.get("delta") or 0.0
        esm_d = esm_gate.get("delta") or 0.0
        if msa_d >= esm_d:
            return {"candidate": "msa", "reason": "combo failed; larger train-fold delta is MSA"}
        return {"candidate": "esm", "reason": "combo failed; larger train-fold delta is ESM"}
    if msa_ok:
        return {"candidate": "msa", "reason": "only MSA passed"}
    if esm_ok:
        return {"candidate": "esm", "reason": "only ESM passed"}
    return {"candidate": None, "reason": "neither MSA nor ESM passed the train-fold gate"}


def main() -> int:
    ensure_dirs()
    saved = [r for r in _load(RESULTS / "models" / "l1" / "rows.json")]
    panel = _load(CONFIG / "train_panel.json")
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    all_rows = _features_for(saved)
    train = [r for r in all_rows if r.get("split") == "train"]
    test = [r for r in all_rows if r.get("split") == "test"]
    groups = np.array([str(r.get("cluster") or r["symbol"]) for r in train])
    y = [int(r["y"]) for r in train]
    msa_train = _attach(train, msa=True, esm=False, uniprot_of=uniprot_of)
    esm_train = _attach(train, msa=False, esm=True, uniprot_of=uniprot_of)
    both_train = _attach(train, msa=True, esm=True, uniprot_of=uniprot_of)
    msa_test = _attach(test, msa=True, esm=False, uniprot_of=uniprot_of)
    esm_test = _attach(test, msa=False, esm=True, uniprot_of=uniprot_of)
    base_oof = _oof(train, groups, FEATURE_C)
    msa_oof = _oof(msa_train, groups, FEATURE_MSA)
    esm_oof = _oof(esm_train, groups, FEATURE_ESM)
    combo_oof = _oof(both_train, groups, FEATURE_BOTH)
    msa_gate = paired_delta_ci(y, base_oof.tolist(), msa_oof.tolist(), metric="auroc")
    esm_gate = paired_delta_ci(y, base_oof.tolist(), esm_oof.tolist(), metric="auroc")
    combo_gate = paired_delta_ci(y, base_oof.tolist(), combo_oof.tolist(), metric="auroc")
    choice = _pick(msa_gate, esm_gate, combo_gate)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if choice["candidate"] else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l1-small-0.3",
        "official_test_used": False,
        "frozen_test_use_count_if_scored": 3,
        "candidate": choice["candidate"],
        "choice": choice,
        "n_train": len(train),
        "n_test_rows_coverage_only": len(test),
        "coverage": {
            "msa_train": _cov(msa_train, "msa"),
            "msa_test": _cov(msa_test, "msa"),
            "esm_train": _cov(esm_train, "esm"),
            "esm_test": _cov(esm_test, "esm"),
        },
        "without_new": auroc_auprc(y, base_oof.tolist()),
        "msa": {"metrics": auroc_auprc(y, msa_oof.tolist()), "paired_delta": msa_gate},
        "esm": {"metrics": auroc_auprc(y, esm_oof.tolist()), "paired_delta": esm_gate},
        "combo": {"metrics": auroc_auprc(y, combo_oof.tolist()), "paired_delta": combo_gate},
        "note": "Train OOF only. Test labels unused. Test rows used only for feature coverage. AlphaMissense is not a feature. ESM pretraining may include homologs of test proteins.",
    }
    dest = RESULTS / "l1_evo_gate.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "candidate": choice["candidate"], "coverage": payload["coverage"], "msa_delta": msa_gate.get("delta"), "esm_delta": esm_gate.get("delta"), "combo_delta": combo_gate.get("delta")}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
