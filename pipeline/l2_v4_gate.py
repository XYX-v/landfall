"""L2 v4 train-fold pocket-center gate. Frozen 32 not scored. Plan: docs/l2-v4-plan.md."""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l2_v3_features import apply_fold_pca, fit_fold_pca  # noqa: E402
from landfall.l2_v4_pockets import (  # noqa: E402
    CLUSTER_FEATURE_NAMES,
    HIT_RADIUS,
    KDE_BANDWIDTHS,
    PROXIMITY_R,
    TOP_FRAC,
    cluster_feature_row,
    cluster_shape_features,
    kde_peak_pockets,
    nearest_ligand_dist,
    paired_hit_delta_ci,
    protein_hit,
    proximity_label,
    rerank_pockets,
    score_from_distance,
    shape_rank_score,
)
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_v2_gate import _agg_loc, _load_tool_pockets, _loc_row  # noqa: E402
from pipeline.l2_v4_data import (  # noqa: E402
    BEST_V3_ID,
    feature_matrix,
    load_or_compute_v3_oof,
    load_pack,
    residue_feature_cols,
    scores_by_symbol,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt  # noqa: E402
from pipeline.train_l2 import pockets_from_scores  # noqa: E402

BOOT_SEED = 20261201
N_BOOT = 200
DELTA_MIN = 0.05
CENTER_MODE = "mean"
N_PCA = 16
CANDIDATE_IDS = ["A", "A6", "A8", "A10", "B", "B_sum", "B_shape", "C", "D", "E"]


def _xyz_row(row: dict[str, Any]) -> tuple[float, float, float] | None:
    try:
        return (float(row["ca_x"]), float(row["ca_y"]), float(row["ca_z"]))
    except (TypeError, ValueError, KeyError):
        return None


def _gbdt_reg(params: dict[str, Any]) -> HistGradientBoostingRegressor:
    return HistGradientBoostingRegressor(
        random_state=int(params.get("seed") or 0),
        max_depth=params["max_depth"],
        learning_rate=params["learning_rate"],
        max_iter=params["max_iter"],
        min_samples_leaf=8,
    )


def _gbdt_clf(params: dict[str, Any]):
    clf = _gbdt(**{k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")})
    clf.set_params(early_stopping=False)
    return clf


def residue_dists(pack: dict[str, Any]) -> np.ndarray:
    rows = pack["rows"]
    genes = pack["genes"]
    out = np.full(len(rows), np.nan, dtype=float)
    by_sym: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_sym[str(row["symbol"])].append(i)
    for symbol, idxs in by_sym.items():
        centers = list((genes.get(symbol) or {}).get("ligand_centers_af") or [])
        if not centers:
            continue
        for i in idxs:
            xyz = _xyz_row(rows[i])
            if xyz is None:
                continue
            d = nearest_ligand_dist(xyz, centers)
            if d is not None:
                out[i] = d
    return out


def attach_pca_oof(x: np.ndarray, embed: np.ndarray, oof: np.ndarray, tr: np.ndarray) -> np.ndarray:
    pca = fit_fold_pca(embed[tr], N_PCA)
    pcs = apply_fold_pca(pca, embed, N_PCA)
    miss = np.where(np.all(np.isfinite(embed), axis=1), 0.0, 1.0).reshape(-1, 1)
    extra = np.asarray(oof, dtype=float).reshape(-1, 1)
    extra_m = np.where(np.isfinite(extra), 0.0, 1.0)
    return np.hstack([x, pcs, miss, extra, extra_m])


def baseline_pockets(trace: list[dict[str, Any]], scores: dict[int, float]) -> list[dict[str, Any]]:
    if not scores:
        return []
    return pockets_from_scores(trace, scores, top_frac=TOP_FRAC, center_mode=CENTER_MODE)


def protein_index(pack: dict[str, Any]) -> dict[str, dict[str, Any]]:
    rows = pack["rows"]
    by_sym: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_sym[str(row["symbol"])].append(i)
    out = {}
    for symbol, idxs in by_sym.items():
        gene = pack["genes"].get(symbol) or {}
        positives = {int(x) for x in gene.get("positive_positions") or []}
        if not positives:
            positives = {int(rows[i]["protein_pos"]) for i in idxs if int(rows[i]["y"]) == 1}
        out[symbol] = {
            "idxs": idxs,
            "trace": pack["traces"].get(symbol) or [],
            "centers": list(gene.get("ligand_centers_af") or []),
            "positives": positives,
            "acc": gene.get("uniprot") or rows[idxs[0]].get("uniprot"),
        }
    return out


def hit_record(pockets: list[dict[str, Any]], info: dict[str, Any]) -> dict[str, Any]:
    centers = info["centers"]
    rec = _loc_row(pockets, info["positives"], centers)
    rec["hit_top1"] = protein_hit(pockets, centers, top_n=1)
    rec["hit_top3"] = protein_hit(pockets, centers, top_n=3)
    rec["hit_top5"] = protein_hit(pockets, centers, top_n=5)
    rec["n_pred"] = len(pockets)
    return rec


def summarize_hits(rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    def rate(key: str) -> dict[str, Any]:
        n_hit = sum(int(r.get(key) or 0) for r in rows)
        return {"n": n, "n_hit": n_hit, "rate": None if n == 0 else n_hit / n}
    loc = _agg_loc(rows)
    return {
        **loc,
        "hit_top1": rate("hit_top1"),
        "hit_top3": rate("hit_top3"),
        "hit_top5": rate("hit_top5"),
    }


def make_cluster_table(
    symbols: list[str],
    index: dict[str, dict[str, Any]],
    score_maps: dict[str, dict[int, float]],
) -> tuple[np.ndarray, np.ndarray, list[tuple[str, int]]]:
    xs = []
    ys = []
    keys = []
    for symbol in symbols:
        info = index[symbol]
        scores = score_maps.get(symbol) or {}
        pockets = baseline_pockets(info["trace"], scores)
        for j, pocket in enumerate(pockets):
            feat = cluster_shape_features(pocket, info["trace"], scores)
            xs.append(cluster_feature_row(feat))
            ys.append(protein_hit([pocket], info["centers"], top_n=1))
            keys.append((symbol, j))
    if not xs:
        return np.zeros((0, len(CLUSTER_FEATURE_NAMES))), np.zeros((0,), dtype=np.int32), []
    return np.vstack(xs), np.asarray(ys, dtype=np.int32), keys


def rerank_with_mode(
    pockets: list[dict[str, Any]],
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    mode: str,
    proba: list[float] | None = None,
) -> list[dict[str, Any]]:
    if not pockets:
        return []
    if mode == "sum":
        keys = []
        for pocket in pockets:
            feat = cluster_shape_features(pocket, trace, scores)
            keys.append(feat.get("score_sum"))
        return rerank_pockets(pockets, keys)
    if mode == "shape":
        keys = [shape_rank_score(cluster_shape_features(p, trace, scores)) for p in pockets]
        return rerank_pockets(pockets, keys)
    if mode == "learn":
        if proba is None:
            return pockets
        return rerank_pockets(pockets, list(proba))
    return pockets


def pick_bandwidth(train_syms: list[str], index: dict[str, dict[str, Any]], score_maps: dict[str, dict[int, float]]) -> float:
    best_h = KDE_BANDWIDTHS[1]
    best_hit = -1
    for h in KDE_BANDWIDTHS:
        n_hit = 0
        for symbol in train_syms:
            info = index[symbol]
            pockets = kde_peak_pockets(info["trace"], score_maps.get(symbol) or {}, bandwidth=h, top_n=8)
            n_hit += protein_hit(pockets, info["centers"], top_n=3)
        if n_hit > best_hit:
            best_hit = n_hit
            best_h = h
    return float(best_h)


def evaluate(pack: dict[str, Any], oof: np.ndarray) -> dict[str, Any]:
    rows = pack["rows"]
    y = pack["y"]
    groups = pack["groups"]
    embed = pack["embed"]
    params = pack["params"]
    index = protein_index(pack)
    score_maps = scores_by_symbol(pack, oof)
    symbols = sorted(index)
    dist = residue_dists(pack)
    x_res = feature_matrix(pack, residue_feature_cols())
    leak = [c for c in residue_feature_cols() if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")

    baseline_rows: dict[str, dict[str, Any]] = {}
    for symbol in symbols:
        info = index[symbol]
        pockets = baseline_pockets(info["trace"], score_maps.get(symbol) or {})
        baseline_rows[symbol] = {"symbol": symbol, **hit_record(pockets, info)}

    fixed: dict[str, dict[str, dict[str, Any]]] = {k: {} for k in ("A6", "A8", "A10", "B_sum", "B_shape")}
    for symbol in symbols:
        info = index[symbol]
        scores = score_maps.get(symbol) or {}
        base_p = baseline_pockets(info["trace"], scores)
        fixed["A6"][symbol] = {"symbol": symbol, **hit_record(kde_peak_pockets(info["trace"], scores, bandwidth=6.0, top_n=8), info)}
        fixed["A8"][symbol] = {"symbol": symbol, **hit_record(kde_peak_pockets(info["trace"], scores, bandwidth=8.0, top_n=8), info)}
        fixed["A10"][symbol] = {"symbol": symbol, **hit_record(kde_peak_pockets(info["trace"], scores, bandwidth=10.0, top_n=8), info)}
        fixed["B_sum"][symbol] = {"symbol": symbol, **hit_record(rerank_with_mode(base_p, info["trace"], scores, mode="sum"), info)}
        fixed["B_shape"][symbol] = {"symbol": symbol, **hit_record(rerank_with_mode(base_p, info["trace"], scores, mode="shape"), info)}

    learned: dict[str, dict[str, dict[str, Any]]] = {k: {} for k in ("A", "B", "C", "D", "E")}
    fold_info: list[dict[str, Any]] = []
    n = len(rows)
    pred_c = np.full(n, np.nan)
    pred_d = np.full(n, np.nan)
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), y, groups)):
        train_syms = sorted(set(groups[tr].tolist()))
        test_syms = sorted(set(groups[te].tolist()))
        h_a = pick_bandwidth(train_syms, index, score_maps)
        x_fold = attach_pca_oof(x_res, embed, oof, tr)
        d_tr = dist[tr]
        ok_c = np.isfinite(d_tr)
        reg = None
        if int(ok_c.sum()) >= 16:
            reg = _gbdt_reg(params)
            reg.fit(x_fold[tr][ok_c], d_tr[ok_c])
            pred_c[te] = reg.predict(x_fold[te])
        y_d = np.array([proximity_label(v) if np.isfinite(v) else np.nan for v in dist], dtype=float)
        ok_d = np.isfinite(y_d[tr])
        clf_d = None
        if int(ok_d.sum()) >= 16 and len(set(y_d[tr][ok_d].tolist())) >= 2:
            clf_d = _gbdt_clf(params)
            clf_d.fit(x_fold[tr][ok_d], y_d[tr][ok_d].astype(int))
            pred_d[te] = clf_d.predict_proba(x_fold[te])[:, 1]
        x_cl, y_cl, keys_cl = make_cluster_table(train_syms, index, score_maps)
        ranker = None
        if len(y_cl) >= 8 and len(set(y_cl.tolist())) >= 2 and int(y_cl.sum()) >= 2:
            ranker = _gbdt_clf(params)
            ranker.fit(x_cl, y_cl)
        score_c_maps = scores_by_symbol(pack, score_from_distance(pred_c))
        print(
            {
                "fold": fold,
                "n_train_prot": len(train_syms),
                "n_test_prot": len(test_syms),
                "A_bandwidth": h_a,
                "C_fit": reg is not None,
                "D_fit": clf_d is not None,
                "B_fit": ranker is not None,
                "n_pos_clusters": int(y_cl.sum()) if len(y_cl) else 0,
            },
            flush=True,
        )
        fold_info.append(
            {
                "fold": fold,
                "A_bandwidth": h_a,
                "C_fit": reg is not None,
                "D_fit": clf_d is not None,
                "B_fit": ranker is not None,
                "n_train_cluster_hits": int(y_cl.sum()) if len(y_cl) else 0,
            }
        )
        for symbol in test_syms:
            info = index[symbol]
            scores = score_maps.get(symbol) or {}
            learned["A"][symbol] = {
                "symbol": symbol,
                **hit_record(kde_peak_pockets(info["trace"], scores, bandwidth=h_a, top_n=8), info),
            }
            base_p = baseline_pockets(info["trace"], scores)
            proba = None
            if ranker is not None and base_p:
                feats = np.vstack([cluster_feature_row(cluster_shape_features(p, info["trace"], scores)) for p in base_p])
                proba = ranker.predict_proba(feats)[:, 1].tolist()
            learned["B"][symbol] = {
                "symbol": symbol,
                **hit_record(rerank_with_mode(base_p, info["trace"], scores, mode="learn", proba=proba), info),
            }
            scores_c = score_c_maps.get(symbol) or {}
            learned["C"][symbol] = {
                "symbol": symbol,
                **hit_record(baseline_pockets(info["trace"], scores_c), info),
            }
            scores_d = {
                int(rows[i]["protein_pos"]): float(pred_d[i])
                for i in info["idxs"]
                if np.isfinite(pred_d[i])
            }
            learned["D"][symbol] = {
                "symbol": symbol,
                **hit_record(baseline_pockets(info["trace"], scores_d), info),
            }
            kde_e = kde_peak_pockets(info["trace"], scores_c, bandwidth=8.0, top_n=8)
            learned["E"][symbol] = {
                "symbol": symbol,
                **hit_record(rerank_with_mode(kde_e, info["trace"], scores_c, mode="sum"), info),
            }

    ordered = symbols
    def stack(store: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
        return [store[s] for s in ordered if s in store]

    payloads: dict[str, list[dict[str, Any]]] = {"baseline": stack(baseline_rows)}
    for key, store in fixed.items():
        payloads[key] = stack(store)
    for key, store in learned.items():
        payloads[key] = stack(store)

    base_hits = [int(r.get("hit_top3") or 0) for r in payloads["baseline"]]
    results = []
    best = None
    for cid in ["A", "B", "C", "D", "E", "A6", "A8", "A10", "B_sum", "B_shape"]:
        rows_c = payloads[cid]
        hits = [int(r.get("hit_top3") or 0) for r in rows_c]
        gate = paired_hit_delta_ci(base_hits, hits, n_boot=N_BOOT, seed=BOOT_SEED, delta_min=DELTA_MIN)
        rec = {
            "id": cid,
            "metrics": summarize_hits(rows_c),
            "paired_delta": gate,
            "passed": bool(gate.get("passed")),
            "nested": cid in {"A", "B", "C", "D", "E"},
        }
        results.append(rec)
        print(
            {
                "id": cid,
                "top1": rec["metrics"]["hit_top1"],
                "top3": rec["metrics"]["hit_top3"],
                "delta": gate.get("delta"),
                "ci": gate.get("delta_ci"),
                "passed": rec["passed"],
            },
            flush=True,
        )
        if rec["passed"] and rec["id"] in {"A", "B", "C", "D", "E"}:
            if best is None or float(gate["delta"]) > float(best["paired_delta"]["delta"]):
                best = rec

    fp_rows: list[dict[str, Any]] = []
    pr_rows: list[dict[str, Any]] = []
    n_fp = n_pr = 0
    for symbol in symbols:
        info = index[symbol]
        tools = _load_tool_pockets(str(info["acc"])) if info["acc"] else {"fpocket": None, "p2rank": None}
        if tools["fpocket"] is not None:
            n_fp += 1
            rec = {"symbol": symbol, **hit_record(tools["fpocket"], info)}
            fp_rows.append(rec)
        if tools["p2rank"] is not None:
            n_pr += 1
            rec = {"symbol": symbol, **hit_record(tools["p2rank"], info)}
            pr_rows.append(rec)

    return {
        "baseline": {"id": BEST_V3_ID, "metrics": summarize_hits(payloads["baseline"])},
        "candidates": results,
        "best_id": None if best is None else best["id"],
        "best_passed": False if best is None else True,
        "fold_info": fold_info,
        "n_proteins": len(symbols),
        "external_fpocket": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_fp,
            "metrics": None if not fp_rows else summarize_hits(fp_rows),
        },
        "external_p2rank": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_pr,
            "metrics": None if not pr_rows else summarize_hits(pr_rows),
        },
    }


def main() -> int:
    ensure_dirs()
    print({"stage": "build"}, flush=True)
    pack = load_pack()
    print({"stage": "oof", "n": len(pack["rows"]), "n_proteins": len(pack["train_symbols"])}, flush=True)
    oof = load_or_compute_v3_oof(pack)
    print({"stage": "gate"}, flush=True)
    evaled = evaluate(pack, oof)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "plan": "docs/l2-v4-plan.md",
        "status": "ok" if evaled["best_passed"] else "gate_fail",
        "adopted": False,
        "official_test_used": False,
        "model_version_unchanged": "l2-evo-0.1",
        "n": len(pack["rows"]),
        "n_proteins": evaled["n_proteins"],
        "n_pos": int(pack["y"].sum()),
        "skipped_frozen_label_rows": pack["skipped_frozen"],
        "gate": {
            "metric": "protein_center_hit_top3",
            "delta_min": DELTA_MIN,
            "ci_lower_must_be_positive": True,
            "seed": BOOT_SEED,
            "n_boot": N_BOOT,
            "baseline": BEST_V3_ID,
            "protocol": {
                "radius_angstrom": HIT_RADIUS,
                "top_n": 3,
                "top_frac": TOP_FRAC,
                "center_mode": CENTER_MODE,
            },
        },
        "baseline": evaled["baseline"],
        "candidates": evaled["candidates"],
        "best_id": evaled["best_id"],
        "best_passed": evaled["best_passed"],
        "fold_info": evaled["fold_info"],
        "external_fpocket": evaled["external_fpocket"],
        "external_p2rank": evaled["external_p2rank"],
        "note": "Train proteins only. Frozen 32 not scored. Missing left as NaN. fpocket/P2Rank are not features. Research/teaching only.",
    }
    (RESULTS / "l2_v4_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    summary = {
        "status": payload["status"],
        "baseline_top3": payload["baseline"]["metrics"]["hit_top3"],
        "best_id": payload["best_id"],
        "best_passed": payload["best_passed"],
        "candidates": [
            {
                "id": c["id"],
                "top1": c["metrics"]["hit_top1"],
                "top3": c["metrics"]["hit_top3"],
                "delta": (c["paired_delta"] or {}).get("delta"),
                "ci": (c["paired_delta"] or {}).get("delta_ci"),
                "passed": c["passed"],
            }
            for c in payload["candidates"]
        ],
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
