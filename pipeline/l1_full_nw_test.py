"""Score frozen L1 test once with banded-NW columns. Does not overwrite l1-small-0.3."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import per_site_conservation, site_scores  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l1_conformal import FEATURE_C, PARAMS, _features_for, _load, _predict  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

VERSION = "l1-nw-0.1"


def main() -> int:
    ensure_dirs()
    gate = _load(RESULTS / "l1_full_nw_gate.json")
    if not (gate.get("paired_delta") or {}).get("passed"):
        print(json.dumps({"status": "skipped", "reason": "gate not passed"}), flush=True)
        return 0
    saved = _load(RESULTS / "models" / "l1" / "rows.json")
    panel = _load(CONFIG / "train_panel.json")
    uniprot = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    rows = _features_for(saved)
    seqs = {}
    cluster_of = {}
    for row in rows:
        cluster_of[row["symbol"]] = str(row.get("cluster") or row["symbol"])
    for symbol in sorted({r["symbol"] for r in rows}):
        path = _af_path(uniprot.get(symbol, ""))
        if path is None:
            continue
        seqs[symbol] = sequence_from_trace(add_geometry(read_ca_trace(path)))
    docs = per_site_conservation(seqs, cluster_of, max_homologs=8)
    for row in rows:
        extra = site_scores(docs.get(row["symbol"]), int(row["protein_pos"]), row["aa_ref"], row["aa_alt"])
        row["mut_logratio"] = extra.get("mut_logratio")
        if extra.get("cons") is not None:
            row["cons"] = extra.get("cons")
            row["cons_missing"] = extra.get("cons_missing")
        if extra.get("wt_freq") is not None:
            row["wt_freq"] = extra.get("wt_freq")
    train = [r for r in rows if r.get("split") == "train"]
    test = [r for r in rows if r.get("split") == "test"]
    model = _gbdt(**PARAMS)
    model.fit(matrix(train, FEATURE_C), [int(r["y"]) for r in train])
    pred = _predict(model, test)
    y = [int(r["y"]) for r in test]
    point = auroc_auprc(y, pred.tolist())
    ci = bootstrap_ci(y, pred.tolist(), n_boot=200, seed=20261201)
    dest_dir = RESULTS / "models" / VERSION
    dest_dir.mkdir(parents=True, exist_ok=True)
    pickle.dump(model, (dest_dir / "gbdt.pkl").open("wb"))
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "model_version": VERSION,
        "replaces_l1_small_0_3": False,
        "official_test_used": True,
        "frozen_test_use_count": 2,
        "n_train": len(train),
        "n_test": len(test),
        "n_with_logratio_test": sum(1 for r in test if r.get("mut_logratio") is not None),
        "test": point,
        "test_ci": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "train_gate": {
            "delta": (gate.get("paired_delta") or {}).get("delta"),
            "delta_ci": (gate.get("paired_delta") or {}).get("delta_ci"),
        },
        "note": "Second use of the frozen L1 test clusters. Product still serves l1-small-0.3 until explicitly adopted. AlphaMissense is not a feature.",
    }
    (dest_dir / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (RESULTS / "l1_full_nw_test.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"model_version": VERSION, "test": point, "auroc_ci": ci.get("auroc_ci")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
