"""Train-fold gate for untruncated / banded NW column stats. Does not replace l1-small-0.3."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import per_site_conservation, site_scores  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l1_conformal import FEATURE_C, PARAMS, _features_for, _load, _predict  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402


def _oof(rows: list[dict], groups: np.ndarray) -> np.ndarray:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        model = _gbdt(**PARAMS)
        model.fit(matrix([rows[i] for i in tr], FEATURE_C), y[tr])
        oof[te] = _predict(model, [rows[i] for i in te])
    return oof


def main() -> int:
    ensure_dirs()
    saved = [r for r in _load(RESULTS / "models" / "l1" / "rows.json") if r.get("split") == "train"]
    panel = _load(CONFIG / "train_panel.json")
    uniprot = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    base = _features_for(saved)
    seqs = {}
    cluster_of = {}
    for row in base:
        cluster_of[row["symbol"]] = str(row.get("cluster") or row["symbol"])
    symbols = sorted({r["symbol"] for r in base})
    for symbol in symbols:
        path = _af_path(uniprot.get(symbol, ""))
        if path is None:
            continue
        seqs[symbol] = sequence_from_trace(add_geometry(read_ca_trace(path)))
    docs = per_site_conservation(seqs, cluster_of, max_homologs=8)
    n_beyond = 0
    n_beyond_with = 0
    for row in base:
        extra = site_scores(docs.get(row["symbol"]), int(row["protein_pos"]), row["aa_ref"], row["aa_alt"])
        row["mut_logratio"] = extra.get("mut_logratio")
        if int(row["protein_pos"]) > 900:
            n_beyond += 1
            if extra.get("mut_logratio") is not None:
                n_beyond_with += 1
    groups = np.array([str(r.get("cluster") or r["symbol"]) for r in base])
    y = [int(r["y"]) for r in base]
    bare = []
    for row in base:
        copy = dict(row)
        copy["mut_logratio"] = None
        bare.append(copy)
    base_oof = _oof(bare, groups)
    col_oof = _oof(base, groups)
    gate = paired_delta_ci(y, base_oof.tolist(), col_oof.tolist(), metric="auroc")
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if gate["passed"] else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l1-small-0.3",
        "official_test_used": False,
        "frozen_test_use_count_if_scored": 2,
        "gate": "train OOF AUROC delta >= 0.01 and paired bootstrap 95% CI lower bound > 0 vs no mut_logratio",
        "n": len(base),
        "n_with_logratio": sum(1 for r in base if r.get("mut_logratio") is not None),
        "n_pos_gt_900": n_beyond,
        "n_pos_gt_900_with_logratio": n_beyond_with,
        "seq_len_max": max((len(s) for s in seqs.values()), default=0),
        "without_column": auroc_auprc(y, base_oof.tolist()),
        "with_column": auroc_auprc(y, col_oof.tolist()),
        "paired_delta": gate,
        "note": "Banded Needleman–Wunsch of training-panel homologs. AlphaMissense is not a feature. Frozen test not scored.",
    }
    dest = RESULTS / "l1_full_nw_gate.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "n_with_logratio", "n_pos_gt_900", "paired_delta")}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
