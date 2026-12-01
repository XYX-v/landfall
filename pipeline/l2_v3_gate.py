"""L2 v3 train-fold gate: spatial / ESM PCA / rank-z / nested pocket stage. Frozen 32 not scored."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import cols_for  # noqa: E402
from landfall.l2_v3_features import (  # noqa: E402
    POCKET2S_FEATURES,
    apply_fold_pca,
    attach_l2_v3_row_features,
    cols_for_v3,
    embedding_matrix,
    fit_fold_pca,
    pca_column_names,
    pocket_stage_feature_rows,
)
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO, _cache_json  # noqa: E402
from pipeline.l2_v2_gate import (  # noqa: E402
    _clean_gate,
    _frozen_gbdt_params,
    _inner_search,
    _oof,
    build_train,
    pocket_train,
)
from pipeline.l2_v3_embed import ensure_hidden, load_hidden  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import GBDT_GRID, _gbdt  # noqa: E402
from pipeline.train_l2 import matrix  # noqa: E402

BOOT_SEED = 20261201
N_BOOT = 200
BASELINE_ID = "seq+struct+zscore+search"

CANDIDATES: list[dict[str, Any]] = [
    {"id": "spatial", "spatial": True, "rankz": False, "embed": 0, "pocket2s": False, "search": True},
    {"id": "embed16", "spatial": False, "rankz": False, "embed": 16, "pocket2s": False, "search": True},
    {"id": "embed32", "spatial": False, "rankz": False, "embed": 32, "pocket2s": False, "search": True},
    {"id": "rankz", "spatial": False, "rankz": True, "embed": 0, "pocket2s": False, "search": True},
    {"id": "pocket2s", "spatial": False, "rankz": False, "embed": 0, "pocket2s": True, "search": True},
    {"id": "spatial+rankz", "spatial": True, "rankz": True, "embed": 0, "pocket2s": False, "search": True},
    {"id": "spatial+embed32", "spatial": True, "rankz": False, "embed": 32, "pocket2s": False, "search": True},
    {"id": "embed32+rankz", "spatial": False, "rankz": True, "embed": 32, "pocket2s": False, "search": True},
    {"id": "spatial+rankz+embed32", "spatial": True, "rankz": True, "embed": 32, "pocket2s": False, "search": True},
    {"id": "spatial+rankz+pocket2s", "spatial": True, "rankz": True, "embed": 0, "pocket2s": True, "search": True},
    {"id": "spatial+rankz+embed32+pocket2s", "spatial": True, "rankz": True, "embed": 32, "pocket2s": True, "search": True},
]


def _metric_payload(y: np.ndarray, pred: np.ndarray) -> dict[str, Any]:
    scores = [None if not np.isfinite(p) else float(p) for p in pred]
    labels = [int(v) for v in y]
    return auroc_auprc(labels, scores)


def _gbdt_fit(x: np.ndarray, y: np.ndarray, params: dict[str, Any]):
    clf = _gbdt(**{k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")})
    clf.set_params(early_stopping=False)
    clf.fit(x, y)
    return clf


def _logp_tables(rows: list[dict[str, Any]]) -> dict[str, list]:
    out: dict[str, list] = {}
    for row in rows:
        acc = str(row.get("uniprot") or "")
        if not acc or acc in out:
            continue
        esm = _cache_json(CACHE / "esm", acc)
        out[acc] = (esm.get("logp") or []) if esm else []
    return out


def _attach_pca(x: np.ndarray, embed: np.ndarray | None, tr: np.ndarray, n_pca: int) -> np.ndarray:
    if not n_pca or embed is None:
        return x
    pca = fit_fold_pca(embed[tr], n_pca)
    pcs = apply_fold_pca(pca, embed, n_pca)
    miss = np.where(np.all(np.isfinite(embed), axis=1), 0.0, 1.0).reshape(-1, 1)
    return np.hstack([x, pcs, miss])


def _oof_v3(
    rows: list[dict[str, Any]],
    y: np.ndarray,
    groups: np.ndarray,
    traces: dict[str, list],
    *,
    cols: list[str],
    embed: np.ndarray | None,
    n_pca: int,
    pocket2s: bool,
    search: bool,
    params: dict[str, Any],
) -> tuple[np.ndarray, list[dict[str, Any]]]:
    n = len(y)
    oof = np.full(n, np.nan)
    fold_params: list[dict[str, Any]] = []
    seed = int(params.get("seed") or 20261119)
    x_base = matrix(rows, cols)
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), y, groups)):
        x = _attach_pca(x_base, embed, tr, n_pca)
        if pocket2s:
            inner, _ = _oof(x[tr], y[tr], groups[tr], params=params, search=False)
            clf1 = _gbdt_fit(x[tr], y[tr], params)
            pred_te = clf1.predict_proba(x[te])[:, 1]
            p2 = np.full((n, len(POCKET2S_FEATURES)), np.nan, dtype=float)
            p2[tr] = pocket_stage_feature_rows(rows, tr, inner, traces)
            p2[te] = pocket_stage_feature_rows(rows, te, pred_te, traces)
            x = np.hstack([x, p2])
        chosen = dict(params)
        if search:
            chosen = _inner_search(x[tr], y[tr], groups[tr], seed=seed)
            fold_params.append({"fold": fold, "params": chosen})
        clf = _gbdt_fit(x[tr], y[tr], chosen)
        oof[te] = clf.predict_proba(x[te])[:, 1]
    return oof, fold_params


def evaluate(pack: dict[str, Any], params: dict[str, Any], embed: np.ndarray | None) -> dict[str, Any]:
    rows: list[dict[str, Any]] = pack["rows"]
    traces: dict[str, list] = pack["traces"]
    y = np.array([int(r["y"]) for r in rows], dtype=np.int32)
    groups = np.array([r["symbol"] for r in rows])
    base_cols = list(L2_EVO) + cols_for(seq=True, struct=True, zscore=True)
    leak = [c for c in base_cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    print({"stage": "baseline", "n_features": len(base_cols)}, flush=True)
    oof_base, base_fold = _oof(matrix(rows, base_cols), y, groups, params=params, search=True)
    base_metrics = _metric_payload(y, oof_base)
    print({"id": BASELINE_ID, "auprc": base_metrics.get("auprc"), "auroc": base_metrics.get("auroc")}, flush=True)
    results = []
    oofs = {BASELINE_ID: oof_base}
    for cand in CANDIDATES:
        extra = cols_for_v3(spatial=cand["spatial"], rankz=cand["rankz"], pocket2s=False)
        cols = base_cols + extra
        leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
        if leak:
            raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
        n_pca = int(cand["embed"] or 0)
        print({"stage": "candidate", "id": cand["id"], "n_cols": len(cols), "n_pca": n_pca, "pocket2s": cand["pocket2s"]}, flush=True)
        pred, fold_params = _oof_v3(
            rows,
            y,
            groups,
            traces,
            cols=cols,
            embed=embed if n_pca else None,
            n_pca=n_pca,
            pocket2s=bool(cand["pocket2s"]),
            search=bool(cand["search"]),
            params=params,
        )
        gate = paired_delta_ci(
            y.tolist(),
            oof_base.tolist(),
            pred.tolist(),
            metric="auprc",
            seed=BOOT_SEED,
            n_boot=N_BOOT,
        )
        n_features = len(cols) + (n_pca + 1 if n_pca else 0) + (len(POCKET2S_FEATURES) if cand["pocket2s"] else 0)
        rec = {
            "id": cand["id"],
            "features": cols + (pca_column_names(n_pca) if n_pca else []) + (list(POCKET2S_FEATURES) if cand["pocket2s"] else []),
            "n_features": n_features,
            "search": bool(cand["search"]),
            "embed_pca": n_pca or None,
            "pocket2s": bool(cand["pocket2s"]),
            "fold_params": fold_params,
            "metrics": _metric_payload(y, pred),
            "paired_delta": _clean_gate(gate),
            "passed": bool(gate.get("passed")),
        }
        results.append(rec)
        oofs[cand["id"]] = pred
        print(
            {
                "id": cand["id"],
                "auroc": rec["metrics"].get("auroc"),
                "auprc": rec["metrics"].get("auprc"),
                "delta": rec["paired_delta"].get("delta"),
                "ci": rec["paired_delta"].get("delta_ci"),
                "passed": rec["passed"],
            },
            flush=True,
        )
    passed = [r for r in results if r["passed"]]
    ranked = sorted(
        results,
        key=lambda r: (-1 if r["paired_delta"].get("delta") is None else -float(r["paired_delta"]["delta"])),
    )
    best = max(passed, key=lambda r: float(r["paired_delta"]["delta"])) if passed else (ranked[0] if ranked else None)
    return {
        "y": y,
        "groups": groups,
        "oofs": oofs,
        "baseline": {
            "id": BASELINE_ID,
            "features": base_cols,
            "n_features": len(base_cols),
            "search": True,
            "fold_params": base_fold,
            "metrics": base_metrics,
        },
        "candidates": results,
        "best_id": None if best is None else best["id"],
        "best_passed": False if best is None else bool(best["passed"]),
    }


def main() -> int:
    ensure_dirs()
    params = _frozen_gbdt_params()
    print({"stage": "build", "params": params}, flush=True)
    pack = build_train()
    rows = pack["rows"]
    logp_by_acc = _logp_tables(rows)
    attach_l2_v3_row_features(rows, logp_by_acc)
    accs = sorted({str(r.get("uniprot") or "") for r in rows if r.get("uniprot")})
    print({"stage": "embed", "n_acc": len(accs)}, flush=True)
    embed_info = ensure_hidden(accs)
    (RESULTS / "l2_v3_embed.json").write_text(json.dumps(embed_info, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    hidden_by_acc = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            hidden_by_acc[acc] = arr
    embed = embedding_matrix(rows, hidden_by_acc)
    n_emb = int(np.all(np.isfinite(embed), axis=1).sum()) if embed.size else 0
    print({"stage": "oof", "n": len(rows), "n_proteins": len(pack["train_symbols"]), "embed_rows": n_emb, "embed_status": embed_info.get("status")}, flush=True)
    evaled = evaluate(pack, params, embed)
    n_spatial = sum(1 for r in rows if r.get("sasa_nb10_missing") == 0.0) / max(len(rows), 1)
    n_llr = sum(1 for r in rows if r.get("esm_llr_missing") == 0.0) / max(len(rows), 1)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "plan": "docs/l2-v3-plan.md",
        "status": "ok" if any(c["passed"] for c in evaled["candidates"]) else "gate_fail",
        "adopted": False,
        "official_test_used": False,
        "model_version_unchanged": "l2-evo-0.1",
        "n": len(rows),
        "n_proteins": len(pack["train_symbols"]),
        "n_pos": int(sum(int(r["y"]) for r in rows)),
        "skipped_frozen_label_rows": pack["skipped_frozen"],
        "frozen_test_symbols": pack["frozen"],
        "train_symbols": pack["train_symbols"],
        "gbdt_params_frozen": params,
        "gbdt_grid": GBDT_GRID,
        "embed": {k: embed_info.get(k) for k in ("status", "model", "device", "gpu", "n_requested", "n_reused", "n_written", "n_skipped")},
        "baseline": evaled["baseline"],
        "candidates": [
            {
                k: c[k]
                for k in (
                    "id",
                    "n_features",
                    "search",
                    "embed_pca",
                    "pocket2s",
                    "fold_params",
                    "metrics",
                    "paired_delta",
                    "passed",
                )
            }
            for c in evaled["candidates"]
        ],
        "best_id": evaled["best_id"],
        "best_passed": evaled["best_passed"],
        "gate": {
            "metric": "auprc",
            "delta_min": 0.01,
            "ci_lower_must_be_positive": True,
            "seed": BOOT_SEED,
            "n_boot": N_BOOT,
            "baseline_id": BASELINE_ID,
        },
        "coverage": {
            "esm_llr": n_llr,
            "spatial_sasa_nb10": n_spatial,
            "esm_hidden_rows": n_emb / max(len(rows), 1),
        },
        "note": "Train proteins only; split.test_symbols excluded. Missing features left as NaN with missing indicators. fpocket/P2Rank are not features. Frozen 32 not scored. PCA fit on outer train fold only. Pocket-stage scores nested in train fold.",
    }
    (RESULTS / "l2_v3_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    pocket = None
    if evaled["best_passed"]:
        evaled["oofs"]["l2-evo-0.1"] = evaled["oofs"][BASELINE_ID]
        pocket = pocket_train(pack, evaled)
        pocket["baseline_id"] = BASELINE_ID
        pocket["note"] = "Train proteins only. Frozen 32 not scored. Missing tool caches omitted. Research/teaching only. Compared with results/l2_v2_pocket_train.json 5→4/116."
        # pocket_train labels baseline as l2-evo-0.1; remap to v2-best OOF stored as BASELINE_ID.
        pocket["landfall_v2_best"] = pocket.get("landfall_l2_evo_0_1")
        (RESULTS / "l2_v3_pocket_train.json").write_text(json.dumps(pocket, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    summary = {
        "status": payload["status"],
        "n": payload["n"],
        "n_proteins": payload["n_proteins"],
        "best_id": payload["best_id"],
        "best_passed": payload["best_passed"],
        "baseline_auprc": evaled["baseline"]["metrics"].get("auprc"),
        "candidates": [
            {
                "id": c["id"],
                "auprc": (c["metrics"] or {}).get("auprc"),
                "delta": (c["paired_delta"] or {}).get("delta"),
                "ci": (c["paired_delta"] or {}).get("delta_ci"),
                "passed": c["passed"],
            }
            for c in payload["candidates"]
        ],
        "pocket": None
        if pocket is None
        else {
            "v2_best": pocket.get("landfall_v2_best") or pocket.get("landfall_l2_evo_0_1"),
            "best": pocket.get("landfall_best"),
        },
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
