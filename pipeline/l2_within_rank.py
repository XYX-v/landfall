"""Within-protein rank gate for L2, train proteins only. Does not rewrite l2-small-0.4."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix, residue_rows  # noqa: E402
from pipeline.train_l1 import _gbdt  # noqa: E402

GATE = 0.03


def _percentile(scores: np.ndarray, symbols: np.ndarray) -> np.ndarray:
    out = np.zeros(len(scores))
    for symbol in set(symbols):
        idx = np.where(symbols == symbol)[0]
        order = scores[idx].argsort().argsort().astype(float)
        out[idx] = (order + 1) / max(len(idx), 1)
    return out


def main() -> int:
    ensure_dirs()
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    test_symbols = set(metrics.get("test_symbols") or [])
    labels = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    frozen = pickle.load((RESULTS / "models" / "l2" / "gbdt.pkl").open("rb"))
    params = {k: frozen.get_params()[k] for k in ("max_depth", "learning_rate", "max_iter", "random_state") if k in frozen.get_params()}
    if "random_state" in params and "seed" not in params:
        params["seed"] = params.pop("random_state")
    rows = []
    for gene in labels.get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or symbol in test_symbols or not gene.get("ok"):
            continue
        path = _af_path(acc)
        if path is None:
            continue
        trace = add_pocket_features(add_geometry(read_ca_trace(path)))
        built = residue_rows(symbol, acc, trace, gene, {})
        if len(built) >= 60 and sum(int(r["y"]) for r in built) >= 8:
            rows.extend(built)
            print(json.dumps({"symbol": symbol, "n": len(built)}, ensure_ascii=False), flush=True)
    if len({r["symbol"] for r in rows}) < 3:
        payload = {"retrieved_at": utc_now(), "status": "stopped", "reason": "too few train proteins", "n": len(rows), "official_test_used": False}
    else:
        y = np.array([int(r["y"]) for r in rows])
        groups = np.array([r["symbol"] for r in rows])
        oof = np.full(len(rows), np.nan)
        x = matrix(rows, L2_FEATURES)
        for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
            model = _gbdt(**{k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")})
            model.fit(x[tr], y[tr])
            oof[te] = model.predict_proba(x[te])[:, 1]
        ranked = _percentile(oof, groups)
        raw_m = auroc_auprc(y.tolist(), oof.tolist())
        rank_m = auroc_auprc(y.tolist(), ranked.tolist())
        delta = rank_m["auprc"] - raw_m["auprc"]
        payload = {
            "retrieved_at": utc_now(),
            "status": "ok" if delta >= GATE else "gate_fail",
            "adopted": False,
            "model_version_unchanged": "l2-small-0.4",
            "official_test_used": False,
            "gate": "train OOF AUPRC must rise by at least 0.03 after within-protein ranking",
            "n": len(rows),
            "n_proteins": len(set(groups)),
            "raw": raw_m,
            "within_protein": rank_m,
            "delta_auprc": delta,
            "note": "Test proteins are excluded. fpocket and P2Rank are not features. Pocket-center localization is not reopened.",
        }
    (RESULTS / "l2_within_protein_train.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "delta_auprc", "n", "n_proteins") if k in payload}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
