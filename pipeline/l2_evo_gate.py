"""L2 train-fold gate: Swiss-Prot conservation + ESM wt logp. Frozen 32 proteins are not scored."""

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

from landfall.evo import residue_wt_logp  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix, residue_rows  # noqa: E402

L2_EVO = L2_FEATURES + ["esm_wt_logp", "esm_missing", "msa_depth"]


def _cache_json(folder: Path, acc: str):
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _overlay(row: dict, acc: str) -> dict:
    copy = dict(row)
    pos = int(copy["protein_pos"])
    msa = _cache_json(CACHE / "swiss_msa", acc)
    if msa:
        idx = pos - 1
        cons = (msa.get("cons") or [])
        wt = (msa.get("wt_freq") or [])
        depth = (msa.get("depth") or [])
        c = cons[idx] if 0 <= idx < len(cons) else None
        copy["cons"] = c
        copy["wt_freq"] = wt[idx] if 0 <= idx < len(wt) else None
        copy["cons_missing"] = 1.0 if c is None else 0.0
        copy["msa_depth"] = None if idx >= len(depth) else depth[idx]
    else:
        copy["msa_depth"] = None
    esm = _cache_json(CACHE / "esm", acc)
    logp = None
    if esm:
        rows = esm.get("logp") or []
        idx = pos - 1
        logp = rows[idx] if 0 <= idx < len(rows) else None
    copy["esm_wt_logp"] = residue_wt_logp(logp, copy.get("aa") or "X")
    copy["esm_missing"] = 1.0 if copy["esm_wt_logp"] is None else 0.0
    return copy


def main() -> int:
    ensure_dirs()
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    test_symbols = set(metrics.get("test_symbols") or [])
    labels = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    frozen = pickle.load((RESULTS / "models" / "l2" / "gbdt.pkl").open("rb"))
    params = {k: frozen.get_params()[k] for k in ("max_depth", "learning_rate", "max_iter", "random_state") if k in frozen.get_params()}
    if "random_state" in params:
        params["seed"] = params.pop("random_state")
    base_rows = []
    evo_rows = []
    for gene in labels.get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or symbol in test_symbols or not gene.get("ok"):
            continue
        path = _af_path(acc)
        if path is None:
            continue
        trace = add_pocket_features(add_geometry(read_ca_trace(path)))
        built = residue_rows(symbol, acc, trace, gene, {})
        if len(built) < 60 or sum(int(r["y"]) for r in built) < 8:
            continue
        base_rows.extend(built)
        evo_rows.extend(_overlay(r, acc) for r in built)
        print({"symbol": symbol, "n": len(built)}, flush=True)
    y = np.array([int(r["y"]) for r in base_rows])
    groups = np.array([r["symbol"] for r in base_rows])
    oof_base = np.full(len(base_rows), np.nan)
    oof_evo = np.full(len(base_rows), np.nan)
    x0 = matrix(base_rows, L2_FEATURES)
    x1 = matrix(evo_rows, L2_EVO)
    gbdt_kw = {k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")}
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(base_rows)), y, groups):
        m0 = _gbdt(**gbdt_kw)
        m0.fit(x0[tr], y[tr])
        oof_base[te] = m0.predict_proba(x0[te])[:, 1]
        m1 = _gbdt(**gbdt_kw)
        m1.fit(x1[tr], y[tr])
        oof_evo[te] = m1.predict_proba(x1[te])[:, 1]
    gate = paired_delta_ci(y.tolist(), oof_base.tolist(), oof_evo.tolist(), metric="auprc")
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if gate.get("passed") else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l2-small-0.4",
        "official_test_used": False,
        "n": len(base_rows),
        "n_proteins": len(set(groups)),
        "without_evo": auroc_auprc(y.tolist(), oof_base.tolist()),
        "with_evo": auroc_auprc(y.tolist(), oof_evo.tolist()),
        "paired_delta": gate,
        "coverage": {
            "msa": sum(1 for r in evo_rows if r.get("cons_missing") == 0.0) / max(len(evo_rows), 1),
            "esm": sum(1 for r in evo_rows if r.get("esm_missing") == 0.0) / max(len(evo_rows), 1),
        },
        "note": "Train proteins only. fpocket/P2Rank are not features. Frozen 32 not scored.",
    }
    (RESULTS / "l2_evo_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "paired_delta": gate, "coverage": payload["coverage"]}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
