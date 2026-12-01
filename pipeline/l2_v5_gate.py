"""L2 v5 train-fold gate: MLP / GNN / ensemble / rank-z / soft labels. Frozen 32 not scored."""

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

from landfall.l2_v3_features import POCKET2S_FEATURES, pca_column_names, pocket_stage_feature_rows  # noqa: E402
from landfall.l2_v5_features import (  # noqa: E402
    BASELINE_ID,
    BOOT_SEED,
    DELTA_MIN,
    EMBED_MODES,
    MLP_SEEDS,
    N_BOOT,
    RANK_MODES,
    apply_impute_keep,
    apply_rank_mode,
    apply_standardize,
    ca8_sequence_edges,
    embed_block,
    embed_feature_names,
    fit_impute_keep,
    fit_standardize,
    leak_names,
    nan_mean_stack,
    predict_gnn,
    predict_mlp,
    residue_ligand_dists,
    soft_train_labels,
    train_residue_gnn,
    train_residue_mlp,
)
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_v2_gate import _clean_gate, _gbdt, _oof  # noqa: E402
from pipeline.l2_v3_gate import _attach_pca  # noqa: E402
from pipeline.l2_v4_data import (  # noqa: E402
    BEST_V3_ID,
    load_pack,
    residue_feature_cols,
    v3_best_cols,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import GBDT_GRID  # noqa: E402

assert BEST_V3_ID == BASELINE_ID

CANDIDATES = ["A", "B", "C", "D", "E", "F"]
OOF_V5 = RESULTS / "l2_v5_oof_v3best.npz"
OOF_V4 = RESULTS / "l2_v4_oof_v3best.npz"
MLP_GRID = [
    {"embed": "full", "hidden": 128, "dropout": 0.1, "lr": 1e-3},
    {"embed": "pca128", "hidden": 128, "dropout": 0.3, "lr": 1e-3},
    {"embed": "pca64", "hidden": 64, "dropout": 0.3, "lr": 3e-4},
]
EPOCHS = 40
PATIENCE = 8


def _metric_payload(y: np.ndarray, pred: np.ndarray) -> dict[str, Any]:
    scores = [None if not np.isfinite(p) else float(p) for p in pred]
    return auroc_auprc([int(v) for v in y], scores)


def _gbdt_fit(x: np.ndarray, y: np.ndarray, params: dict[str, Any]):
    clf = _gbdt(**{k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")})
    clf.set_params(early_stopping=False)
    clf.fit(x, y)
    return clf


def _load_v3_oof(pack: dict[str, Any]) -> np.ndarray:
    symbols = np.array([str(r["symbol"]) for r in pack["rows"]])
    positions = np.array([int(r["protein_pos"]) for r in pack["rows"]], dtype=np.int32)
    for path in (OOF_V5, OOF_V4):
        if not path.exists():
            continue
        data = np.load(path, allow_pickle=True)
        oof = np.asarray(data["oof"], dtype=np.float64)
        if oof.shape[0] != len(pack["rows"]):
            continue
        cached_sym = np.asarray(data["symbols"]).astype(str)
        cached_pos = np.asarray(data["positions"], dtype=np.int32)
        if np.array_equal(cached_sym, symbols) and np.array_equal(cached_pos, positions):
            print({"stage": "v3_best_oof", "cache": str(path), "write": False}, flush=True)
            return oof
    from pipeline.l2_v4_data import compute_v3_best_oof

    oof = compute_v3_best_oof(pack)
    RESULTS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OOF_V5, oof=np.asarray(oof, dtype=np.float64), y=np.asarray(pack["y"], dtype=np.int32), positions=positions, symbols=symbols)
    print({"stage": "v3_best_oof", "cache": str(OOF_V5), "write": True}, flush=True)
    return oof


def _val_idx(groups: np.ndarray, tr: np.ndarray, seed: int) -> np.ndarray | None:
    uniq = np.unique(groups[tr])
    if len(uniq) < 4:
        return None
    rng = np.random.default_rng(seed)
    n_va = max(1, len(uniq) // 5)
    va_g = set(rng.choice(uniq, size=n_va, replace=False).tolist())
    va = np.array([i for i in tr if groups[i] in va_g], dtype=int)
    fit = np.array([i for i in tr if groups[i] not in va_g], dtype=int)
    if len(va) < 8 or len(fit) < 8:
        return None
    return va


def _prepare_x(tab: np.ndarray, p2: np.ndarray, embed: np.ndarray, tr: np.ndarray, mode: str) -> np.ndarray:
    block = embed_block(embed, tr, mode)
    return np.hstack([tab, p2, block])


def _fold_ready(x_raw: np.ndarray, tr: np.ndarray) -> tuple[np.ndarray, dict[str, Any]]:
    med, keep = fit_impute_keep(x_raw[tr])
    x_imp = apply_impute_keep(x_raw, med, keep)
    mean, std = fit_standardize(x_imp[tr])
    x = apply_standardize(x_imp, mean, std)
    return x, {"n_in": int(x.shape[1]), "n_kept": int(keep.sum()), "n_dropped": int((~keep).sum())}


def _inner_search_mlp(
    tab: np.ndarray,
    p2: np.ndarray,
    embed: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    groups: np.ndarray,
    tr: np.ndarray,
    *,
    device: str | None,
    seed: int,
) -> dict[str, Any]:
    uniq = np.unique(groups[tr])
    n_splits = min(3, int(len(uniq)))
    if n_splits < 2:
        return dict(MLP_GRID[0])
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    dummy = np.zeros(len(tr))
    for grid in MLP_GRID:
        scores: list[float] = []
        for inner_tr, inner_va in gkf.split(dummy, y_hard[tr], groups[tr]):
            tr_i = tr[inner_tr]
            va_i = tr[inner_va]
            if len(set(y_hard[tr_i].tolist())) < 2 or len(set(y_hard[va_i].tolist())) < 2:
                continue
            x_raw = _prepare_x(tab, p2, embed, tr_i, grid["embed"])
            x, _meta = _fold_ready(x_raw, tr_i)
            model = train_residue_mlp(
                x,
                y_train,
                y_hard,
                tr_i,
                va_i,
                hidden=grid["hidden"],
                dropout=grid["dropout"],
                lr=grid["lr"],
                seed=seed,
                epochs=EPOCHS,
                patience=PATIENCE,
                device=device,
            )
            pred = predict_mlp(model, x, device=device)
            rec = auroc_auprc(y_hard[va_i], pred[va_i])
            if rec.get("auprc") is not None:
                scores.append(float(rec["auprc"]))
        mean = float(np.mean(scores)) if scores else None
        print({"inner_mlp": grid, "inner_auprc": mean, "n_folds": len(scores)}, flush=True)
        if mean is not None and (best is None or mean > best["inner_auprc"]):
            best = {"params": dict(grid), "inner_auprc": mean, "n_folds_used": len(scores)}
    return best["params"] if best else dict(MLP_GRID[0])


def _inner_search_rank(pred: np.ndarray, y_hard: np.ndarray, groups: np.ndarray, tr: np.ndarray) -> str:
    best_mode = "rank"
    best_score = -1.0
    for mode in RANK_MODES:
        transformed = apply_rank_mode(pred, groups, mode)
        rec = auroc_auprc(y_hard[tr], transformed[tr])
        score = -1.0 if rec.get("auprc") is None else float(rec["auprc"])
        if score > best_score:
            best_score = score
            best_mode = mode
    return best_mode


def _fit_predict_mlp(
    tab: np.ndarray,
    p2: np.ndarray,
    embed: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    groups: np.ndarray,
    tr: np.ndarray,
    te: np.ndarray,
    grid: dict[str, Any],
    *,
    seed: int,
    device: str | None,
) -> np.ndarray:
    x_raw = _prepare_x(tab, p2, embed, tr, grid["embed"])
    x, _meta = _fold_ready(x_raw, tr)
    va = _val_idx(groups, tr, seed)
    fit = tr if va is None else np.array([i for i in tr if i not in set(va.tolist())], dtype=int)
    if va is not None and (len(fit) < 8 or len(set(y_hard[fit].tolist())) < 2):
        fit, va = tr, None
    model = train_residue_mlp(
        x,
        y_train,
        y_hard,
        fit,
        va,
        hidden=grid["hidden"],
        dropout=grid["dropout"],
        lr=grid["lr"],
        seed=seed,
        epochs=EPOCHS,
        patience=PATIENCE,
        device=device,
    )
    pred = np.full(len(y_hard), np.nan, dtype=float)
    pred[te] = predict_mlp(model, x, device=device)[te]
    pred[tr] = predict_mlp(model, x, device=device)[tr]
    return pred


def _fit_predict_gnn(
    tab: np.ndarray,
    p2: np.ndarray,
    embed: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    groups: np.ndarray,
    rows: list[dict[str, Any]],
    tr: np.ndarray,
    te: np.ndarray,
    grid: dict[str, Any],
    *,
    seed: int,
    device: str | None,
) -> np.ndarray:
    x_raw = _prepare_x(tab, p2, embed, tr, grid["embed"])
    x, _meta = _fold_ready(x_raw, tr)
    src, dst = ca8_sequence_edges(rows)
    va = _val_idx(groups, tr, seed)
    fit = tr if va is None else np.array([i for i in tr if i not in set(va.tolist())], dtype=int)
    if va is not None and (len(fit) < 8 or len(set(y_hard[fit].tolist())) < 2):
        fit, va = tr, None
    model = train_residue_gnn(
        x,
        y_train,
        y_hard,
        src,
        dst,
        fit,
        va,
        hidden=grid["hidden"],
        dropout=grid["dropout"],
        lr=grid["lr"],
        seed=seed,
        epochs=EPOCHS,
        patience=PATIENCE,
        device=device,
    )
    pred = predict_gnn(model, x, src, dst, device=device)
    return pred


def _pocket2s_matrix(pack: dict[str, Any], y: np.ndarray, groups: np.ndarray, params: dict[str, Any], embed: np.ndarray) -> np.ndarray:
    rows = pack["rows"]
    traces = pack["traces"]
    cols = residue_feature_cols()
    banned = leak_names(cols)
    if banned:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {banned}")
    x_tab = np.asarray(pack["x_tab"], dtype=float)
    n = len(y)
    p2 = np.full((n, len(POCKET2S_FEATURES)), np.nan, dtype=float)
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), y, groups)):
        x = _attach_pca(x_tab, embed, tr, 32)
        inner, _ = _oof(x[tr], y[tr], groups[tr], params=params, search=False)
        clf1 = _gbdt_fit(x[tr], y[tr], params)
        pred_te = clf1.predict_proba(x[te])[:, 1]
        p2[tr] = pocket_stage_feature_rows(rows, tr, inner, traces)
        p2[te] = pocket_stage_feature_rows(rows, te, pred_te, traces)
        print({"stage": "pocket2s", "fold": fold, "n_tr": int(len(tr)), "n_te": int(len(te))}, flush=True)
    return p2


def evaluate(pack: dict[str, Any], oof_base: np.ndarray, device: str | None) -> dict[str, Any]:
    rows = pack["rows"]
    y = np.asarray(pack["y"], dtype=np.int32)
    groups = np.asarray(pack["groups"])
    embed = pack["embed"]
    params = pack["params"]
    tab = np.asarray(pack["x_tab"], dtype=float)
    dist = residue_ligand_dists(rows, pack.get("genes") or {})
    y_soft = soft_train_labels(y, dist)
    p2 = _pocket2s_matrix(pack, y, groups, params, embed)
    n = len(y)
    oofs = {BASELINE_ID: np.asarray(oof_base, dtype=float)}
    fold_logs: dict[str, list[dict[str, Any]]] = {cid: [] for cid in CANDIDATES}
    pred = {cid: np.full(n, np.nan, dtype=float) for cid in CANDIDATES}
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), y, groups)):
        print({"stage": "fold", "fold": fold, "n_tr": int(len(tr)), "n_te": int(len(te)), "device": device}, flush=True)
        grid = _inner_search_mlp(tab, p2, embed, y.astype(float), y, groups, tr, device=device, seed=BOOT_SEED + fold)
        print({"fold": fold, "chosen_A": grid}, flush=True)
        a = _fit_predict_mlp(tab, p2, embed, y.astype(float), y, groups, tr, te, grid, seed=MLP_SEEDS[0], device=device)
        pred["A"][te] = a[te]
        fold_logs["A"].append({"fold": fold, "params": grid, "seed": MLP_SEEDS[0]})
        b = _fit_predict_gnn(tab, p2, embed, y.astype(float), y, groups, rows, tr, te, grid, seed=MLP_SEEDS[0], device=device)
        pred["B"][te] = b[te]
        fold_logs["B"].append({"fold": fold, "params": grid, "n_layers": 1, "edges": "seq+ca8"})
        seed_preds = [a]
        for seed in MLP_SEEDS[1:]:
            extra = _fit_predict_mlp(tab, p2, embed, y.astype(float), y, groups, tr, te, grid, seed=seed, device=device)
            seed_preds.append(extra)
        mlp_ens = nan_mean_stack(seed_preds)
        c = nan_mean_stack([mlp_ens, oof_base])
        pred["C"][te] = c[te]
        fold_logs["C"].append({"fold": fold, "params": grid, "seeds": list(MLP_SEEDS), "blend": "mlp_seeds+v3_gbdt"})
        rank_hold = _val_idx(groups, tr, BOOT_SEED + fold)
        rank_mode = _inner_search_rank(a, y, groups, rank_hold if rank_hold is not None else tr)
        d = apply_rank_mode(a, groups, rank_mode)
        pred["D"][te] = d[te]
        fold_logs["D"].append({"fold": fold, "params": grid, "rank_mode": rank_mode})
        e = _fit_predict_mlp(tab, p2, embed, y_soft, y, groups, tr, te, grid, seed=MLP_SEEDS[0], device=device)
        pred["E"][te] = e[te]
        fold_logs["E"].append({"fold": fold, "params": grid, "soft_radius": 5.0, "eval": "hard_labels"})
        g_soft = _fit_predict_gnn(tab, p2, embed, y_soft, y, groups, rows, tr, te, grid, seed=MLP_SEEDS[0], device=device)
        f_ens = nan_mean_stack([g_soft, mlp_ens, oof_base])
        f_mode = _inner_search_rank(f_ens, y, groups, tr)
        f = apply_rank_mode(f_ens, groups, f_mode)
        pred["F"][te] = f[te]
        fold_logs["F"].append({"fold": fold, "params": grid, "rank_mode": f_mode, "blend": "gnn_soft+mlp_seeds+v3_gbdt"})
        print(
            {
                "fold": fold,
                "auprc_A": _metric_payload(y[te], pred["A"][te]).get("auprc"),
                "auprc_B": _metric_payload(y[te], pred["B"][te]).get("auprc"),
            },
            flush=True,
        )
    oofs.update(pred)
    results = []
    for cid in CANDIDATES:
        gate = paired_delta_ci(y.tolist(), oof_base.tolist(), pred[cid].tolist(), metric="auprc", seed=BOOT_SEED, n_boot=N_BOOT)
        rec = {
            "id": cid,
            "fold_params": fold_logs[cid],
            "metrics": _metric_payload(y, pred[cid]),
            "paired_delta": _clean_gate(gate),
            "passed": bool(gate.get("passed") and float(gate.get("delta") or 0) >= DELTA_MIN),
        }
        results.append(rec)
        print(
            {
                "id": cid,
                "auroc": rec["metrics"].get("auroc"),
                "auprc": rec["metrics"].get("auprc"),
                "delta": rec["paired_delta"].get("delta"),
                "ci": rec["paired_delta"].get("delta_ci"),
                "passed": rec["passed"],
            },
            flush=True,
        )
    passed = [r for r in results if r["passed"]]
    ranked = sorted(results, key=lambda r: (-1 if r["paired_delta"].get("delta") is None else -float(r["paired_delta"]["delta"])))
    best = max(passed, key=lambda r: float(r["paired_delta"]["delta"])) if passed else (ranked[0] if ranked else None)
    return {
        "y": y,
        "groups": groups,
        "oofs": oofs,
        "dist_coverage": float(np.isfinite(dist).mean()) if len(dist) else 0.0,
        "n_soft_changed": int(np.sum(np.abs(y_soft - y.astype(float)) > 1e-12)),
        "baseline": {"id": BASELINE_ID, "metrics": _metric_payload(y, oof_base)},
        "candidates": results,
        "best_id": None if best is None else best["id"],
        "best_passed": False if best is None else bool(best["passed"]),
    }


def main() -> int:
    ensure_dirs()
    print({"stage": "build"}, flush=True)
    pack = load_pack()
    frozen = set(pack.get("frozen") or [])
    if any(str(s) in frozen for s in pack["train_symbols"]):
        raise RuntimeError("frozen test symbols leaked into train pack")
    cols = v3_best_cols()
    banned = leak_names(cols + embed_feature_names("pca128") + list(POCKET2S_FEATURES) + pca_column_names(32))
    if banned:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {banned}")
    from pipeline.train_l2 import matrix

    pack["x_tab"] = matrix(pack["rows"], residue_feature_cols())
    oof_base = _load_v3_oof(pack)
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    gpu = torch.cuda.get_device_name(0) if device == "cuda" else None
    print({"stage": "oof", "n": len(pack["rows"]), "n_proteins": len(pack["train_symbols"]), "device": device, "gpu": gpu}, flush=True)
    evaled = evaluate(pack, oof_base, device)
    embed_info = pack.get("embed_info") or {}
    n_emb = int(np.all(np.isfinite(pack["embed"]), axis=1).sum()) if pack["embed"].size else 0
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "plan": "docs/l2-v5-plan.md",
        "status": "ok" if any(c["passed"] for c in evaled["candidates"]) else "gate_fail",
        "adopted": False,
        "official_test_used": False,
        "model_version_unchanged": "l2-evo-0.2",
        "n": len(pack["rows"]),
        "n_proteins": len(pack["train_symbols"]),
        "n_pos": int(sum(int(r["y"]) for r in pack["rows"])),
        "skipped_frozen_label_rows": pack["skipped_frozen"],
        "frozen_test_symbols": pack["frozen"],
        "train_symbols": pack["train_symbols"],
        "gbdt_params_frozen": pack["params"],
        "gbdt_grid": GBDT_GRID,
        "mlp_grid": MLP_GRID,
        "embed": {k: embed_info.get(k) for k in ("status", "model", "device", "gpu", "n_requested", "n_reused", "n_written", "n_skipped")},
        "device": device,
        "gpu": gpu,
        "baseline": evaled["baseline"],
        "candidates": evaled["candidates"],
        "best_id": evaled["best_id"],
        "best_passed": evaled["best_passed"],
        "gate": {
            "metric": "auprc",
            "delta_min": DELTA_MIN,
            "ci_lower_must_be_positive": True,
            "seed": BOOT_SEED,
            "n_boot": N_BOOT,
            "baseline_id": BASELINE_ID,
        },
        "coverage": {
            "esm_hidden_rows": n_emb / max(len(pack["rows"]), 1),
            "ligand_dist": evaled["dist_coverage"],
            "n_soft_changed": evaled["n_soft_changed"],
        },
        "note": "Train proteins only; split.test_symbols excluded. Missing features left as NaN; MLP/GNN use train-fold median of finite values, never 0-fill. fpocket/P2Rank are not features. Frozen 32 not scored. ESM cache reused. Soft labels train-only; eval uses hard labels.",
    }
    (RESULTS / "l2_v5_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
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
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    plan = (ROOT / "docs" / "l2-v5-plan.md").read_text(encoding="utf-8")
    lines = [
        f"基线 AUPRC {evaled['baseline']['metrics'].get('auprc')}.",
    ]
    for c in payload["candidates"]:
        d = (c.get("paired_delta") or {}).get("delta")
        ci = (c.get("paired_delta") or {}).get("delta_ci")
        flag = "过" if c["passed"] else "不过"
        lines.append(f"{c['id']} Δ{d:+.6f} CI {ci} {flag}。")
    lines.append(f"最佳 {payload['best_id']} passed={payload['best_passed']}。未打冻结测试。")
    filled = plan.replace("（实验后填写）", " ".join(lines))
    (ROOT / "docs" / "l2-v5-plan.md").write_text(filled, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
