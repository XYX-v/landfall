"""Score frozen L2 32 once after the L2 v5 train-fold gate. Does not overwrite l2-evo-0.1/0.2."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l2_v3_features import (  # noqa: E402
    POCKET2S_FEATURES,
    apply_fold_pca,
    attach_l2_v3_row_features,
    embedding_matrix,
    pocket_stage_feature_rows,
)
from landfall.l2_v5_features import (  # noqa: E402
    MLP_SEEDS,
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
from landfall.ml_metrics import auroc_auprc, bootstrap_ci, paired_delta_ci, per_group_metrics  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_evo_test import _ensure_af, _external_baselines, _fill_missing_caches, _metric_slice  # noqa: E402
from pipeline.l2_v2_gate import _frozen_gbdt_params, _frozen_test_set, _is_frozen, build_train  # noqa: E402
from pipeline.l2_v3_embed import ensure_hidden, load_hidden  # noqa: E402
from pipeline.l2_v3_gate import _logp_tables  # noqa: E402
from pipeline.l2_v3_test import (  # noqa: E402
    _assert_unchanged,
    _embed_available,
    _embed_missing,
    _snapshot,
    _train_embed_dim,
    build_test,
    fit_predict as fit_predict_v3,
)
from pipeline.l2_v4_data import residue_feature_cols  # noqa: E402
from pipeline.l2_v5_gate import CANDIDATES, EPOCHS, PATIENCE, _prepare_x, _val_idx  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import matrix  # noqa: E402

VERSION = "l2-evo-0.3"
FROZEN_USE_COUNT = 5
BOOT_SEED = 20261201
N_BOOT = 200
MIN_DELTA = 0.01
PREREGISTERED_AT = "2026-12-02T02:04:55+08:00"
V3_SPEC = {"spatial": True, "rankz": True, "embed": 32, "pocket2s": True}
OFFICIAL_METRIC_PATHS = (
    RESULTS / "models" / "l2" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.1" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.2" / "metrics.json",
)
V3_MODEL_DIR = RESULTS / "models" / "l2-evo-0.2"


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def candidate_usable(cid: str, *, embed_available: bool, gbdt_available: bool) -> bool:
    cid = str(cid)
    if cid in {"A", "B", "D", "E"}:
        return bool(embed_available)
    if cid in {"C", "F"}:
        return bool(embed_available) and bool(gbdt_available)
    return False


def select_best_candidate(
    gate: dict[str, Any],
    *,
    embed_available: bool,
    gbdt_available: bool = True,
) -> dict[str, Any]:
    """Prefer gate best_id (C) when its test-protein deps exist; else max-Δ usable candidate."""
    ranked: list[tuple[float, dict[str, Any]]] = []
    for rec in gate.get("candidates") or []:
        cid = str(rec.get("id") or "")
        if cid not in CANDIDATES:
            continue
        if not candidate_usable(cid, embed_available=embed_available, gbdt_available=gbdt_available):
            continue
        delta = (rec.get("paired_delta") or {}).get("delta")
        if delta is None:
            continue
        ranked.append((float(delta), rec))
    if not ranked:
        raise RuntimeError("no L2 v5 candidate with usable test-protein dependencies")
    preferred = str(gate.get("best_id") or "")
    for delta, rec in ranked:
        if str(rec.get("id")) == preferred:
            return {"id": preferred, "gate": rec, "delta": delta, "fallback": False}
    ranked.sort(key=lambda item: -item[0])
    delta, rec = ranked[0]
    return {"id": str(rec["id"]), "gate": rec, "delta": delta, "fallback": True}


def frozen_mlp_params(gate_rec: dict[str, Any] | None) -> dict[str, Any]:
    folds = list((gate_rec or {}).get("fold_params") or [])
    if not folds:
        return {"embed": "full", "hidden": 128, "dropout": 0.1, "lr": 0.001}
    return dict(folds[0].get("params") or {"embed": "full", "hidden": 128, "dropout": 0.1, "lr": 0.001})


def frozen_rank_mode(gate_rec: dict[str, Any] | None) -> str:
    folds = list((gate_rec or {}).get("fold_params") or [])
    modes = [str(f.get("rank_mode") or "rank") for f in folds]
    if not modes:
        return "rank"
    return max(set(modes), key=modes.count)


def adoption_decision(
    *,
    test_auprc: float | None,
    baseline_auprc: float | None,
    paired_ci_lower: float | None,
    min_delta: float = MIN_DELTA,
) -> bool:
    if test_auprc is None or baseline_auprc is None or paired_ci_lower is None:
        return False
    return bool(float(test_auprc) >= float(baseline_auprc) + float(min_delta) and float(paired_ci_lower) > 0.0)


def attach_norm_train_test(x_tr: np.ndarray, x_te: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Impute + standardize using train finite-value stats only. Never 0-fill missing."""
    med, keep = fit_impute_keep(x_tr)
    x_tr_i = apply_impute_keep(x_tr, med, keep)
    x_te_i = apply_impute_keep(x_te, med, keep)
    mean, std = fit_standardize(x_tr_i)
    return (
        apply_standardize(x_tr_i, mean, std),
        apply_standardize(x_te_i, mean, std),
        {"med": med, "keep": keep, "mean": mean, "std": std},
    )


def attach_embed_train_test(embed_tr: np.ndarray, embed_te: np.ndarray, mode: str) -> tuple[np.ndarray, np.ndarray]:
    """PCA / full embed: PCA fit on train rows only. Missing rows stay NaN."""
    n_tr = int(embed_tr.shape[0])
    stacked = np.vstack([embed_tr, embed_te])
    block = embed_block(stacked, np.arange(n_tr), mode)
    return block[:n_tr], block[n_tr:]


def v3_models_available() -> bool:
    return (V3_MODEL_DIR / "gbdt.pkl").exists() and (V3_MODEL_DIR / "gbdt_stage1.pkl").exists() and (V3_MODEL_DIR / "pca.pkl").exists()


def _n_in(model: Any) -> int | None:
    n = getattr(model, "n_features_in_", None)
    return None if n is None else int(n)


def score_saved_v3(
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    train_traces: dict[str, list],
    test_traces: dict[str, list],
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
) -> dict[str, Any] | None:
    """Score the frozen l2-evo-0.2 GBDT on the same rows. None if feature width mismatches."""
    try:
        pca = pickle.load((V3_MODEL_DIR / "pca.pkl").open("rb"))
        stage1 = pickle.load((V3_MODEL_DIR / "gbdt_stage1.pkl").open("rb"))
        gbdt = pickle.load((V3_MODEL_DIR / "gbdt.pkl").open("rb"))
    except OSError:
        return None
    cols = residue_feature_cols()
    leak = leak_names(cols)
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    x_tr = matrix(train_rows, cols)
    x_te = matrix(test_rows, cols)
    pcs_tr = apply_fold_pca(pca, embed_tr, 32)
    pcs_te = apply_fold_pca(pca, embed_te, 32)
    x1_tr = np.hstack([x_tr, pcs_tr, _embed_missing(embed_tr)])
    x1_te = np.hstack([x_te, pcs_te, _embed_missing(embed_te)])
    want1 = _n_in(stage1)
    if want1 is not None and want1 != x1_tr.shape[1]:
        return None
    p_tr = stage1.predict_proba(x1_tr)[:, 1]
    p_te = stage1.predict_proba(x1_te)[:, 1]
    p2_tr = pocket_stage_feature_rows(train_rows, range(len(train_rows)), p_tr, train_traces)
    p2_te = pocket_stage_feature_rows(test_rows, range(len(test_rows)), p_te, test_traces)
    x2_tr = np.hstack([x1_tr, p2_tr])
    x2_te = np.hstack([x1_te, p2_te])
    want2 = _n_in(gbdt)
    if want2 is not None and want2 != x2_te.shape[1]:
        return None
    pred = gbdt.predict_proba(x2_te)[:, 1]
    return {
        "pred": np.asarray(pred, dtype=float),
        "p2_tr": p2_tr,
        "p2_te": p2_te,
        "tab_tr": x_tr,
        "tab_te": x_te,
        "source": "saved_l2-evo-0.2",
    }


def score_refit_v3(
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    train_traces: dict[str, list],
    test_traces: dict[str, list],
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
) -> dict[str, Any]:
    frozen_params = _frozen_gbdt_params()
    fitted = fit_predict_v3(
        V3_SPEC,
        train_rows,
        test_rows,
        train_traces,
        test_traces,
        embed_tr,
        embed_te,
        frozen_params,
    )
    cols = residue_feature_cols()
    x_tr = matrix(train_rows, cols)
    x_te = matrix(test_rows, cols)
    p_tr = fitted["stage1"].predict_proba(np.hstack([x_tr, apply_fold_pca(fitted["pca"], embed_tr, 32), _embed_missing(embed_tr)]))[:, 1]
    p_te = fitted["stage1"].predict_proba(np.hstack([x_te, apply_fold_pca(fitted["pca"], embed_te, 32), _embed_missing(embed_te)]))[:, 1]
    p2_tr = pocket_stage_feature_rows(train_rows, range(len(train_rows)), p_tr, train_traces)
    p2_te = pocket_stage_feature_rows(test_rows, range(len(test_rows)), p_te, test_traces)
    return {
        "pred": np.asarray(fitted["pred"], dtype=float),
        "p2_tr": p2_tr,
        "p2_te": p2_te,
        "tab_tr": x_tr,
        "tab_te": x_te,
        "source": "refit_v3",
        "fitted": fitted,
    }


def v3_gbdt_bundle(
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    train_traces: dict[str, list],
    test_traces: dict[str, list],
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
) -> dict[str, Any]:
    saved = score_saved_v3(train_rows, test_rows, train_traces, test_traces, embed_tr, embed_te)
    if saved is not None:
        return saved
    print({"stage": "v3_gbdt", "saved": False, "reason": "width_or_missing"}, flush=True)
    return score_refit_v3(train_rows, test_rows, train_traces, test_traces, embed_tr, embed_te)


def _stack_xy(
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    tab_tr: np.ndarray,
    tab_te: np.ndarray,
    p2_tr: np.ndarray,
    p2_te: np.ndarray,
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
) -> dict[str, Any]:
    y_tr = np.array([int(r["y"]) for r in train_rows], dtype=np.int32)
    y_te = np.array([int(r["y"]) for r in test_rows], dtype=np.int32)
    groups_tr = np.array([r["symbol"] for r in train_rows])
    groups_te = np.array([r["symbol"] for r in test_rows])
    n_tr = len(train_rows)
    rows = list(train_rows) + list(test_rows)
    return {
        "rows": rows,
        "y": np.concatenate([y_tr, y_te]),
        "groups": np.concatenate([groups_tr, groups_te]),
        "tab": np.vstack([tab_tr, tab_te]),
        "p2": np.vstack([p2_tr, p2_te]),
        "embed": np.vstack([embed_tr, embed_te]),
        "tr": np.arange(n_tr),
        "te": np.arange(n_tr, n_tr + len(test_rows)),
        "y_tr": y_tr,
        "y_te": y_te,
    }


def _train_mlp(
    x: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    groups: np.ndarray,
    tr: np.ndarray,
    te: np.ndarray,
    grid: dict[str, Any],
    *,
    seed: int,
    device: str | None,
):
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
        hidden=int(grid["hidden"]),
        dropout=float(grid["dropout"]),
        lr=float(grid["lr"]),
        seed=int(seed),
        epochs=EPOCHS,
        patience=PATIENCE,
        device=device,
    )
    out = predict_mlp(model, x, device=device)
    pred = np.full(len(y_hard), np.nan, dtype=float)
    pred[te] = out[te]
    pred[tr] = out[tr]
    return pred, model


def _train_gnn(
    x: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    rows: list[dict[str, Any]],
    tr: np.ndarray,
    te: np.ndarray,
    grid: dict[str, Any],
    *,
    seed: int,
    device: str | None,
):
    src, dst = ca8_sequence_edges(rows)
    groups = np.array([r["symbol"] for r in rows])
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
        hidden=int(grid["hidden"]),
        dropout=float(grid["dropout"]),
        lr=float(grid["lr"]),
        seed=int(seed),
        epochs=EPOCHS,
        patience=PATIENCE,
        device=device,
    )
    out = predict_gnn(model, x, src, dst, device=device)
    pred = np.full(len(y_hard), np.nan, dtype=float)
    pred[te] = out[te]
    pred[tr] = out[tr]
    return pred, model


def _feature_names(mode: str) -> list[str]:
    cols = residue_feature_cols() + list(POCKET2S_FEATURES) + embed_feature_names(mode)
    leak = leak_names(cols)
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    return cols


def fit_predict(
    cand_id: str,
    grid: dict[str, Any],
    packed: dict[str, Any],
    v3: dict[str, Any],
    genes_tr: dict[str, dict[str, Any]],
    rank_mode: str,
    *,
    device: str | None,
) -> dict[str, Any]:
    tab, p2, embed = packed["tab"], packed["p2"], packed["embed"]
    y_hard = packed["y"]
    groups = packed["groups"]
    tr, te = packed["tr"], packed["te"]
    rows = packed["rows"]
    mode = str(grid.get("embed") or "full")
    x_raw = _prepare_x(tab, p2, embed, tr, mode)
    x_tr_n, x_te_n, stats = attach_norm_train_test(x_raw[tr], x_raw[te])
    x = np.vstack([x_tr_n, x_te_n])
    prep_meta = {
        "n_in": int(x.shape[1]),
        "n_kept": int(np.asarray(stats["keep"]).sum()),
        "n_dropped": int((~np.asarray(stats["keep"])).sum()),
        "med": stats["med"],
        "keep": stats["keep"],
        "mean": stats["mean"],
        "std": stats["std"],
    }
    y_hard_f = y_hard.astype(float)
    artifacts: dict[str, Any] = {"preproc": prep_meta, "models": {}, "grid": dict(grid), "embed_mode": mode}
    gbdt_full = np.full(len(y_hard), np.nan, dtype=float)
    gbdt_full[te] = np.asarray(v3["pred"], dtype=float)
    y_soft = y_hard_f
    if cand_id in {"E", "F"}:
        dist = residue_ligand_dists(rows, genes_tr)
        y_soft = soft_train_labels(y_hard, dist)

    g_pred = None
    if cand_id in {"B", "F"}:
        g_y = y_soft if cand_id == "F" else y_hard_f
        g_pred, g_model = _train_gnn(x, g_y, y_hard, rows, tr, te, grid, seed=MLP_SEEDS[0], device=device)
        artifacts["models"]["gnn"] = g_model
        if cand_id == "B":
            return {"pred": g_pred[te], "artifacts": artifacts, "n_features": int(x.shape[1]), "feature_cols": _feature_names(mode)}

    seeds = list(MLP_SEEDS) if cand_id in {"C", "F"} else [MLP_SEEDS[0]]
    y_for_mlp = y_soft if cand_id == "E" else y_hard_f
    seed_preds = []
    for seed in seeds:
        pred, model = _train_mlp(x, y_for_mlp, y_hard, groups, tr, te, grid, seed=int(seed), device=device)
        seed_preds.append(pred)
        artifacts["models"][f"mlp_{seed}"] = model
    mlp_one = seed_preds[0]
    mlp_ens = nan_mean_stack(seed_preds) if len(seed_preds) > 1 else mlp_one

    if cand_id in {"A", "E"}:
        return {"pred": mlp_one[te], "artifacts": artifacts, "n_features": int(x.shape[1]), "feature_cols": _feature_names(mode)}
    if cand_id == "C":
        blended = nan_mean_stack([mlp_ens, gbdt_full])
        artifacts["blend"] = "mlp_seeds+v3_gbdt"
        artifacts["seeds"] = list(MLP_SEEDS)
        return {"pred": blended[te], "artifacts": artifacts, "n_features": int(x.shape[1]), "feature_cols": _feature_names(mode)}
    if cand_id == "D":
        ranked = apply_rank_mode(mlp_one, groups, rank_mode)
        artifacts["rank_mode"] = rank_mode
        return {"pred": ranked[te], "artifacts": artifacts, "n_features": int(x.shape[1]), "feature_cols": _feature_names(mode)}
    if cand_id == "F":
        f_ens = nan_mean_stack([g_pred, mlp_ens, gbdt_full])
        ranked = apply_rank_mode(f_ens, groups, rank_mode)
        artifacts["rank_mode"] = rank_mode
        artifacts["blend"] = "gnn_soft+mlp_seeds+v3_gbdt"
        artifacts["seeds"] = list(MLP_SEEDS)
        return {"pred": ranked[te], "artifacts": artifacts, "n_features": int(x.shape[1]), "feature_cols": _feature_names(mode)}
    raise RuntimeError(f"unsupported candidate {cand_id}")


def _save_models(dest_dir: Path, artifacts: dict[str, Any]) -> list[str]:
    import torch

    dest_dir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    bundle = {
        "grid": artifacts.get("grid"),
        "embed_mode": artifacts.get("embed_mode"),
        "blend": artifacts.get("blend"),
        "seeds": artifacts.get("seeds") or [MLP_SEEDS[0]],
        "rank_mode": artifacts.get("rank_mode"),
        "preproc": artifacts.get("preproc"),
        "mlp_seeds_frozen": list(MLP_SEEDS),
    }
    pickle.dump(bundle, (dest_dir / "preproc.pkl").open("wb"))
    written.append("preproc.pkl")
    for name, model in (artifacts.get("models") or {}).items():
        path = dest_dir / f"{name}.pt"
        payload = model.state_dict()
        if isinstance(payload, dict) and payload and hasattr(next(iter(payload.values())), "detach"):
            payload = {k: v.detach().cpu() for k, v in payload.items()}
        elif isinstance(payload, dict):
            cpu = {}
            for key, sub in payload.items():
                if isinstance(sub, dict):
                    cpu[key] = {k: v.detach().cpu() if hasattr(v, "detach") else v for k, v in sub.items()}
                else:
                    cpu[key] = sub.detach().cpu() if hasattr(sub, "detach") else sub
            payload = cpu
        torch.save(payload, path)
        written.append(path.name)
    return written


def main() -> int:
    ensure_dirs()
    dest = RESULTS / "l2_v5_test.json"
    dest_dir = RESULTS / "models" / VERSION
    if dest.exists():
        print(json.dumps({"status": "skipped", "reason": "frozen 32 already scored; results/l2_v5_test.json exists"}), flush=True)
        return 0
    official_before = _snapshot(OFFICIAL_METRIC_PATHS)
    gate = _load(RESULTS / "l2_v5_gate.json")
    if not gate.get("best_passed"):
        print(json.dumps({"status": "skipped", "reason": "train-fold gate did not pass"}), flush=True)
        return 0
    v3_test = _load(RESULTS / "l2_v3_test.json")
    baseline_auprc = float((v3_test.get("test") or {}).get("auprc"))
    baseline_auroc = float((v3_test.get("test") or {}).get("auroc"))
    official = _load(RESULTS / "models" / "l2" / "metrics.json")
    frozen = _frozen_test_set(official)
    labels = _load(RESULTS / "l2_labels.json")
    test_genes = []
    for gene in labels.get("genes") or []:
        if _is_frozen(gene.get("symbol"), gene.get("uniprot"), frozen):
            test_genes.append(gene)
    test_accs = [str(g["uniprot"]) for g in test_genes if g.get("uniprot")]
    cache_log = _fill_missing_caches(test_accs)
    _ensure_af(test_accs)
    print({"stage": "build_train"}, flush=True)
    train_pack = build_train()
    train_rows = train_pack["rows"]
    print({"stage": "build_test", "n_frozen": len(frozen)}, flush=True)
    test_pack = build_test(frozen, labels)
    test_rows = test_pack["rows"]
    if not train_rows or not test_rows:
        raise RuntimeError(f"empty split: n_train={len(train_rows)} n_test={len(test_rows)}")
    logp_by_acc = _logp_tables(train_rows + test_rows)
    attach_l2_v3_row_features(train_rows, logp_by_acc)
    attach_l2_v3_row_features(test_rows, logp_by_acc)
    train_accs = sorted({str(r.get("uniprot") or "") for r in train_rows if r.get("uniprot")})
    accs = sorted(set(train_accs) | set(test_accs))
    print({"stage": "embed", "n_acc": len(accs), "n_test_acc": len(test_accs)}, flush=True)
    embed_info = ensure_hidden(accs)
    train_dim = _train_embed_dim(train_accs)
    embed_ok = _embed_available(test_accs, train_dim)
    gbdt_ok = v3_models_available()
    chosen = select_best_candidate(gate, embed_available=embed_ok, gbdt_available=gbdt_ok)
    grid = frozen_mlp_params(chosen.get("gate"))
    rank_mode = frozen_rank_mode(chosen.get("gate"))
    print(
        {
            "stage": "candidate",
            "id": chosen["id"],
            "embed_available": embed_ok,
            "gbdt_available": gbdt_ok,
            "fallback": chosen["fallback"],
            "train_delta": chosen["delta"],
            "params": grid,
            "seeds": list(MLP_SEEDS),
        },
        flush=True,
    )
    hidden_by_acc = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            hidden_by_acc[acc] = arr
    embed_tr = embedding_matrix(train_rows, hidden_by_acc)
    embed_te = embedding_matrix(test_rows, hidden_by_acc)
    print({"stage": "v3_gbdt"}, flush=True)
    v3 = v3_gbdt_bundle(train_rows, test_rows, train_pack["traces"], test_pack["traces"], embed_tr, embed_te)
    packed = _stack_xy(
        train_rows,
        test_rows,
        v3["tab_tr"],
        v3["tab_te"],
        v3["p2_tr"],
        v3["p2_te"],
        embed_tr,
        embed_te,
    )
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    gpu = torch.cuda.get_device_name(0) if device == "cuda" else None
    print({"stage": "fit", "device": device, "gpu": gpu, "n_train": len(train_rows), "n_test": len(test_rows)}, flush=True)
    fitted = fit_predict(
        chosen["id"],
        grid,
        packed,
        v3,
        train_pack.get("genes") or {},
        rank_mode,
        device=device,
    )
    pred = np.asarray(fitted["pred"], dtype=float)
    pred_base = np.asarray(v3["pred"], dtype=float)
    y_test = [int(r["y"]) for r in test_rows]
    point = auroc_auprc(y_test, pred.tolist())
    ci = bootstrap_ci(y_test, pred.tolist(), n_boot=N_BOOT, seed=BOOT_SEED)
    paired = paired_delta_ci(y_test, pred_base.tolist(), pred.tolist(), metric="auprc", seed=BOOT_SEED, n_boot=N_BOOT)
    base_point = auroc_auprc(y_test, pred_base.tolist())
    ci_lower = None if not paired.get("delta_ci") else float(paired["delta_ci"][0])
    adopt = adoption_decision(
        test_auprc=None if point.get("auprc") is None else float(point["auprc"]),
        baseline_auprc=baseline_auprc,
        paired_ci_lower=ci_lower,
    )
    scored = [{**r, "p": float(p)} for r, p in zip(test_rows, pred)]
    n_llr = sum(1 for r in test_rows if r.get("esm_llr_missing") == 0.0) / max(len(test_rows), 1)
    n_emb = int(np.all(np.isfinite(embed_te), axis=1).sum()) / max(len(test_rows), 1) if embed_te.size else 0.0
    dest_dir.mkdir(parents=True, exist_ok=True)
    saved_files = _save_models(dest_dir, fitted["artifacts"])
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "preregistered_at": PREREGISTERED_AT,
        "model_version": VERSION,
        "replaces_l2_evo_0_2": adopt,
        "adopted": adopt,
        "official_test_used": True,
        "frozen_test_use_count": FROZEN_USE_COUNT,
        "candidate_id": chosen["id"],
        "candidate_fallback": chosen["fallback"],
        "candidate_train_delta": chosen["delta"],
        "embed_available": embed_ok,
        "gbdt_available": gbdt_ok,
        "mlp_seeds": list(MLP_SEEDS),
        "params": grid,
        "n_train": len(train_rows),
        "n_test": len(test_rows),
        "n_train_proteins": len({r["symbol"] for r in train_rows}),
        "n_test_proteins": len({r["symbol"] for r in test_rows}),
        "feature_cols": fitted["feature_cols"],
        "n_features": fitted["n_features"],
        "v3_gbdt_source": v3.get("source"),
        "saved_files": saved_files,
        "test": point,
        "test_ci": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "l2_evo_0_2_test": {
            "auroc": baseline_auroc,
            "auprc": baseline_auprc,
            "rescored": base_point,
        },
        "delta_vs_l2_evo_0_2": {
            "auroc": None if point.get("auroc") is None else float(point["auroc"]) - baseline_auroc,
            "auprc": None if point.get("auprc") is None else float(point["auprc"]) - baseline_auprc,
        },
        "paired_vs_l2_evo_0_2": {
            "n": paired.get("n"),
            "metric": paired.get("metric"),
            "delta": paired.get("delta"),
            "delta_ci": paired.get("delta_ci"),
            "n_boot": paired.get("n_boot"),
            "passed": paired.get("passed"),
            "base": paired.get("base"),
            "new": paired.get("new"),
        },
        "per_gene": per_group_metrics(scored, score_key="p"),
        "comparison": {
            "l2_evo_0_3": {**point, "auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
            "l2_evo_0_2": _metric_slice(v3_test.get("test")),
            "external_baselines": _external_baselines(),
        },
        "coverage_train": {
            "msa": sum(1 for r in train_rows if r.get("cons_missing") == 0.0) / max(len(train_rows), 1),
            "esm": sum(1 for r in train_rows if r.get("esm_missing") == 0.0) / max(len(train_rows), 1),
            "esm_llr": sum(1 for r in train_rows if r.get("esm_llr_missing") == 0.0) / max(len(train_rows), 1),
            "esm_hidden_rows": int(np.all(np.isfinite(embed_tr), axis=1).sum()) / max(len(train_rows), 1) if embed_tr.size else 0.0,
        },
        "coverage_test": {
            "msa": sum(1 for r in test_rows if r.get("cons_missing") == 0.0) / max(len(test_rows), 1),
            "esm": sum(1 for r in test_rows if r.get("esm_missing") == 0.0) / max(len(test_rows), 1),
            "esm_llr": n_llr,
            "esm_hidden_rows": n_emb,
        },
        "cache_fill": cache_log,
        "embed": {k: embed_info.get(k) for k in ("status", "model", "device", "gpu", "n_requested", "n_reused", "n_written", "n_skipped")},
        "device": device,
        "gpu": gpu,
        "train_gate": {
            k: gate.get(k)
            for k in ("status", "n", "n_proteins", "best_id", "best_passed", "gate", "coverage")
        },
        "adoption_rule": {
            "test_auprc_min": baseline_auprc + MIN_DELTA,
            "baseline_auprc": baseline_auprc,
            "baseline_auroc": baseline_auroc,
            "paired_ci_lower_must_be_positive": True,
            "seed": BOOT_SEED,
            "n_boot": N_BOOT,
            "fpocket_auprc_reference_only": 0.360,
            "mlp_seeds_frozen": list(MLP_SEEDS),
        },
        "tests": {
            "frozen_test_use_count": FROZEN_USE_COUNT,
            "same_32_scorings": ["l2-small-0.4", "l2-small-0.5", "l2-evo-0.1", "l2-evo-0.2", "l2-evo-0.3"],
            "pocket_center_hit": "l2-small-0.4 0/32; not scored this round",
            "note": "Fifth scoring of the same 32 proteins. ESM pretraining may include homologs of test proteins. MLP seeds are frozen and were not changed after seeing results. fpocket/P2Rank are external baselines, not Landfall features.",
        },
        "note": "Frozen test scored once. Official results/models/l2/metrics.json and results/models/l2-evo-0.1/metrics.json and results/models/l2-evo-0.2/metrics.json not overwritten. Missing features left as NaN. PCA and normalization fit on train data only. ESM pretraining may include homologs of test proteins. MLP seeds fixed. fpocket/P2Rank are external baselines.",
    }
    text = json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n"
    (dest_dir / "metrics.json").write_text(text, encoding="utf-8")
    dest.write_text(text, encoding="utf-8")
    _assert_unchanged(official_before, OFFICIAL_METRIC_PATHS)
    print(
        json.dumps(
            {
                "status": "ok",
                "adopted": adopt,
                "candidate_id": chosen["id"],
                "test": point,
                "delta_vs_l2_evo_0_2": payload["delta_vs_l2_evo_0_2"],
                "paired_ci": paired.get("delta_ci"),
            },
            ensure_ascii=False,
            default=str,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
