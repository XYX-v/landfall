"""L2 v2 train-fold gate: neighborhood / z-score / nested GBDT. Frozen 32 not scored."""

from __future__ import annotations

import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import attach_l2_v2_features, cols_for  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv, pocket_center_hit, residue_overlap  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO, _overlay  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l1 import GBDT_GRID, _gbdt  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix, pockets_from_scores, residue_rows  # noqa: E402

BOOT_SEED = 20261201
N_BOOT = 200
TOP_FRAC = 0.1
CENTER_MODE = "mean"
HIT_RADIUS = 4.0
TOP_N = 3

CANDIDATES: list[dict[str, Any]] = [
    {"id": "seq", "seq": True, "struct": False, "zscore": False, "search": False},
    {"id": "struct", "seq": False, "struct": True, "zscore": False, "search": False},
    {"id": "zscore", "seq": False, "struct": False, "zscore": True, "search": False},
    {"id": "search", "seq": False, "struct": False, "zscore": False, "search": True},
    {"id": "seq+struct", "seq": True, "struct": True, "zscore": False, "search": False},
    {"id": "seq+zscore", "seq": True, "struct": False, "zscore": True, "search": False},
    {"id": "struct+zscore", "seq": False, "struct": True, "zscore": True, "search": False},
    {"id": "seq+struct+zscore", "seq": True, "struct": True, "zscore": True, "search": False},
    {"id": "seq+struct+zscore+search", "seq": True, "struct": True, "zscore": True, "search": True},
]


def _frozen_test_set(metrics: dict[str, Any]) -> set[str]:
    split = metrics.get("split") or {}
    names = list(split.get("test_symbols") or metrics.get("test_symbols") or [])
    return {str(x) for x in names}


def _is_frozen(symbol: str | None, acc: str | None, frozen: set[str]) -> bool:
    if symbol and str(symbol) in frozen:
        return True
    if acc and str(acc) in frozen:
        return True
    return False


def _frozen_gbdt_params() -> dict[str, Any]:
    frozen = pickle.load((RESULTS / "models" / "l2" / "gbdt.pkl").open("rb"))
    raw = frozen.get_params()
    params = {k: raw[k] for k in ("max_depth", "learning_rate", "max_iter", "random_state") if k in raw}
    if "random_state" in params:
        params["seed"] = params.pop("random_state")
    return {k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")}


def _inner_search(x: np.ndarray, y: np.ndarray, groups: np.ndarray, *, seed: int) -> dict[str, Any]:
    uniq = np.unique(groups)
    n_splits = min(3, int(len(uniq)))
    if n_splits < 2 or len(set(y.tolist())) < 2:
        return dict(GBDT_GRID[0], seed=seed)
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    for grid in GBDT_GRID:
        scores: list[float] = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            clf = _gbdt(**grid, seed=seed)
            clf.set_params(early_stopping=False)
            clf.fit(x[tr], y[tr])
            rec = auroc_auprc(y[va], clf.predict_proba(x[va])[:, 1])
            if rec.get("auprc") is not None:
                scores.append(float(rec["auprc"]))
        mean = float(np.mean(scores)) if scores else None
        if mean is not None and (best is None or mean > best["inner_auprc"]):
            best = {"params": dict(grid, seed=seed), "inner_auprc": mean, "n_folds_used": len(scores)}
    return best["params"] if best else dict(GBDT_GRID[0], seed=seed)


def _oof(
    x: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    *,
    params: dict[str, Any],
    search: bool,
) -> tuple[np.ndarray, list[dict[str, Any]]]:
    oof = np.full(len(y), np.nan)
    fold_params: list[dict[str, Any]] = []
    seed = int(params.get("seed") or 20261119)
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups)):
        chosen = dict(params)
        if search:
            chosen = _inner_search(x[tr], y[tr], groups[tr], seed=seed)
            fold_params.append({"fold": fold, "params": chosen})
        clf = _gbdt(**{k: chosen[k] for k in chosen if k in ("max_depth", "learning_rate", "max_iter", "seed")})
        clf.set_params(early_stopping=False)
        clf.fit(x[tr], y[tr])
        oof[te] = clf.predict_proba(x[te])[:, 1]
    return oof, fold_params


def _loc_row(pockets: list[dict[str, Any]], positives: set[int], centers: list[dict[str, Any]]) -> dict[str, Any]:
    hit = pocket_center_hit(pockets, centers, radius=HIT_RADIUS, top_n=TOP_N) if centers else {}
    overlap = residue_overlap(pockets, positives, top_n=TOP_N) if positives else {}
    return {
        "n_pred": len(pockets),
        "center_hit_4A": hit,
        "overlap_top3": overlap,
        "protein_hit": int((hit.get("n_hit") or 0) > 0),
    }


def _agg_loc(rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    n_hit = sum(int(r.get("protein_hit") or 0) for r in rows)
    lig = sum(int((r.get("center_hit_4A") or {}).get("n_ligand_centers") or 0) for r in rows)
    hits = sum(int((r.get("center_hit_4A") or {}).get("n_hit") or 0) for r in rows)
    recalls = [
        float((r.get("overlap_top3") or {}).get("recall"))
        for r in rows
        if (r.get("overlap_top3") or {}).get("recall") is not None
    ]
    return {
        "n_proteins": n,
        "n_proteins_with_center_hit": n_hit,
        "center_hit_proteins": None if n == 0 else n_hit / n,
        "n_ligand_centers": lig,
        "n_center_hits": hits,
        "center_hit_rate": None if lig == 0 else hits / lig,
        "median_top3_recall": None if not recalls else float(np.median(recalls)),
    }


def _load_tool_pockets(acc: str) -> dict[str, list[dict[str, Any]] | None]:
    fp_dir = SLICES / "pockets" / f"{acc}_out"
    pr_dir = SLICES / "pockets" / "p2rank" / acc
    fp = None
    pr = None
    if fp_dir.exists():
        try:
            fp = parse_fpocket_dir(fp_dir)
        except Exception:  # noqa: BLE001
            fp = None
    csv_hits = list(pr_dir.glob("*_predictions.csv")) if pr_dir.exists() else []
    if csv_hits:
        try:
            pr = parse_p2rank_csv(csv_hits[0])
        except Exception:  # noqa: BLE001
            pr = None
    return {"fpocket": fp, "p2rank": pr}


def _metric_payload(y: np.ndarray, pred: np.ndarray) -> dict[str, Any]:
    scores = [None if not np.isfinite(p) else float(p) for p in pred]
    labels = [int(v) for v in y]
    return auroc_auprc(labels, scores)


def _clean_gate(rec: dict[str, Any]) -> dict[str, Any]:
    return {
        "n": rec.get("n"),
        "metric": rec.get("metric"),
        "delta": rec.get("delta"),
        "delta_ci": rec.get("delta_ci"),
        "n_boot": rec.get("n_boot"),
        "passed": rec.get("passed"),
        "base": rec.get("base"),
        "new": rec.get("new"),
    }


def build_train() -> dict[str, Any]:
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    frozen = _frozen_test_set(metrics)
    labels = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    rows: list[dict[str, Any]] = []
    traces: dict[str, list] = {}
    genes_by_symbol: dict[str, dict[str, Any]] = {}
    skipped_frozen = 0
    for gene in labels.get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or not gene.get("ok"):
            continue
        if _is_frozen(symbol, acc, frozen):
            skipped_frozen += 1
            continue
        path = _af_path(acc)
        if path is None:
            continue
        trace = add_pocket_features(add_geometry(read_ca_trace(path)))
        built = residue_rows(symbol, acc, trace, gene, {})
        if len(built) < 60 or sum(int(r["y"]) for r in built) < 8:
            continue
        by_pos = {int(t["pos"]): t for t in trace}
        evo = []
        for row in built:
            copy = _overlay(row, acc)
            atom = by_pos.get(int(copy["protein_pos"])) or {}
            copy["ca_x"] = atom.get("x")
            copy["ca_y"] = atom.get("y")
            copy["ca_z"] = atom.get("z")
            evo.append(copy)
        traces[symbol] = trace
        genes_by_symbol[symbol] = gene
        rows.extend(evo)
        print({"symbol": symbol, "n": len(evo)}, flush=True)
    attach_l2_v2_features(rows)
    return {
        "rows": rows,
        "traces": traces,
        "genes": genes_by_symbol,
        "frozen": sorted(frozen),
        "skipped_frozen": skipped_frozen,
        "train_symbols": sorted({r["symbol"] for r in rows}),
    }


def evaluate_candidates(pack: dict[str, Any], params: dict[str, Any]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = pack["rows"]
    y = np.array([int(r["y"]) for r in rows], dtype=np.int32)
    uniq = {int(v) for v in np.unique(y).tolist()}
    if uniq - {0, 1}:
        raise RuntimeError(f"label y must be binary 0/1, got {sorted(uniq)[:12]}")
    groups = np.array([r["symbol"] for r in rows])
    print({"y_unique": sorted(uniq), "n_pos": int(y.sum()), "n": int(y.size)}, flush=True)
    x_evo = matrix(rows, L2_EVO)
    oof_evo, _ = _oof(x_evo, y, groups, params=params, search=False)
    print(
        {
            "oof_nan": int(np.isnan(oof_evo).sum()),
            "oof_min": None if np.all(np.isnan(oof_evo)) else float(np.nanmin(oof_evo)),
            "oof_max": None if np.all(np.isnan(oof_evo)) else float(np.nanmax(oof_evo)),
        },
        flush=True,
    )
    base_metrics = _metric_payload(y, oof_evo)
    results: list[dict[str, Any]] = []
    oofs: dict[str, np.ndarray] = {"l2-evo-0.1": oof_evo}
    for cand in CANDIDATES:
        extra = cols_for(seq=cand["seq"], struct=cand["struct"], zscore=cand["zscore"])
        cols = list(L2_EVO) + extra
        leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
        if leak:
            raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
        x = matrix(rows, cols)
        pred, fold_params = _oof(x, y, groups, params=params, search=bool(cand["search"]))
        gate = paired_delta_ci(y.tolist(), oof_evo.tolist(), pred.tolist(), metric="auprc", seed=BOOT_SEED, n_boot=N_BOOT)
        rec = {
            "id": cand["id"],
            "features": cols,
            "n_features": len(cols),
            "search": bool(cand["search"]),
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
                "passed": rec["passed"],
            },
            flush=True,
        )
    passed = [r for r in results if r["passed"]]
    ranked = sorted(results, key=lambda r: (-1 if r["paired_delta"].get("delta") is None else -float(r["paired_delta"]["delta"])))
    best = None
    if passed:
        best = max(passed, key=lambda r: float(r["paired_delta"]["delta"]))
    elif ranked:
        best = ranked[0]
    return {
        "y": y,
        "groups": groups,
        "oofs": oofs,
        "baseline": {
            "id": "l2-evo-0.1",
            "features": list(L2_EVO),
            "n_features": len(L2_EVO),
            "search": False,
            "metrics": base_metrics,
        },
        "candidates": results,
        "best_id": None if best is None else best["id"],
        "best_passed": False if best is None else bool(best["passed"]),
    }


def pocket_train(pack: dict[str, Any], evaled: dict[str, Any]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = pack["rows"]
    traces: dict[str, list] = pack["traces"]
    genes: dict[str, dict[str, Any]] = pack["genes"]
    oof_evo = evaled["oofs"]["l2-evo-0.1"]
    best_id = evaled["best_id"] or "l2-evo-0.1"
    oof_best = evaled["oofs"].get(best_id, oof_evo)
    by_sym_idx: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_sym_idx[row["symbol"]].append(i)
    landfall_evo: list[dict[str, Any]] = []
    landfall_best: list[dict[str, Any]] = []
    fp_rows: list[dict[str, Any]] = []
    pr_rows: list[dict[str, Any]] = []
    evo_on_fp: list[dict[str, Any]] = []
    evo_on_pr: list[dict[str, Any]] = []
    best_on_fp: list[dict[str, Any]] = []
    best_on_pr: list[dict[str, Any]] = []
    n_fp_cache = 0
    n_pr_cache = 0
    for symbol, idxs in sorted(by_sym_idx.items()):
        gene = genes.get(symbol) or {}
        acc = gene.get("uniprot") or rows[idxs[0]].get("uniprot")
        positives = {int(x) for x in gene.get("positive_positions") or []}
        if not positives:
            positives = {int(rows[i]["protein_pos"]) for i in idxs if int(rows[i]["y"]) == 1}
        centers = gene.get("ligand_centers_af") or []
        trace = traces.get(symbol) or []
        scores_evo = {int(rows[i]["protein_pos"]): float(oof_evo[i]) for i in idxs if np.isfinite(oof_evo[i])}
        scores_best = {int(rows[i]["protein_pos"]): float(oof_best[i]) for i in idxs if np.isfinite(oof_best[i])}
        rec_evo = {
            "symbol": symbol,
            **_loc_row(pockets_from_scores(trace, scores_evo, top_frac=TOP_FRAC, center_mode=CENTER_MODE), positives, centers),
        }
        rec_best = {
            "symbol": symbol,
            **_loc_row(pockets_from_scores(trace, scores_best, top_frac=TOP_FRAC, center_mode=CENTER_MODE), positives, centers),
        }
        landfall_evo.append(rec_evo)
        landfall_best.append(rec_best)
        tools = _load_tool_pockets(str(acc)) if acc else {"fpocket": None, "p2rank": None}
        if tools["fpocket"] is not None:
            n_fp_cache += 1
            rec_fp = {"symbol": symbol, **_loc_row(tools["fpocket"], positives, centers)}
            fp_rows.append(rec_fp)
            evo_on_fp.append(rec_evo)
            best_on_fp.append(rec_best)
        if tools["p2rank"] is not None:
            n_pr_cache += 1
            rec_pr = {"symbol": symbol, **_loc_row(tools["p2rank"], positives, centers)}
            pr_rows.append(rec_pr)
            evo_on_pr.append(rec_evo)
            best_on_pr.append(rec_best)
    protocol = {
        "score": "train-fold OOF residue probability",
        "pockets": "pockets_from_scores / cluster_pockets (Landfall own pockets)",
        "top_frac": TOP_FRAC,
        "center_mode": CENTER_MODE,
        "center_hit_radius_angstrom": HIT_RADIUS,
        "top_n": TOP_N,
        "aligned_to": "pipeline/diagnose_l2_geometry.py pocketness_mean + l2-small-0.4 train_l2 defaults",
        "note": "fpocket/P2Rank are external baselines from existing slices cache only; not features and not Landfall pockets.",
    }
    return {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "official_test_used": False,
        "n_train_proteins": len(by_sym_idx),
        "best_candidate": best_id,
        "best_passed": evaled.get("best_passed"),
        "protocol": protocol,
        "landfall_l2_evo_0_1": _agg_loc(landfall_evo),
        "landfall_best": _agg_loc(landfall_best),
        "external_fpocket": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_fp_cache,
            "metrics": None if not fp_rows else _agg_loc(fp_rows),
            "landfall_evo_on_same": None if not evo_on_fp else _agg_loc(evo_on_fp),
            "landfall_best_on_same": None if not best_on_fp else _agg_loc(best_on_fp),
        },
        "external_p2rank": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_pr_cache,
            "metrics": None if not pr_rows else _agg_loc(pr_rows),
            "landfall_evo_on_same": None if not evo_on_pr else _agg_loc(evo_on_pr),
            "landfall_best_on_same": None if not best_on_pr else _agg_loc(best_on_pr),
        },
        "note": "Train proteins only. Frozen 32 not scored. Missing tool caches omitted. Research/teaching only.",
    }


def main() -> int:
    ensure_dirs()
    params = _frozen_gbdt_params()
    print({"stage": "build", "params": params}, flush=True)
    pack = build_train()
    rows = pack["rows"]
    print({"stage": "oof", "n": len(rows), "n_proteins": len(pack["train_symbols"]), "skipped_frozen": pack["skipped_frozen"]}, flush=True)
    evaled = evaluate_candidates(pack, params)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "plan": "docs/l2-v2-plan.md",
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
        "baseline": evaled["baseline"],
        "candidates": [
            {k: c[k] for k in ("id", "n_features", "search", "fold_params", "metrics", "paired_delta", "passed")}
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
        },
        "coverage": {
            "msa": sum(1 for r in rows if r.get("cons_missing") == 0.0) / max(len(rows), 1),
            "esm": sum(1 for r in rows if r.get("esm_missing") == 0.0) / max(len(rows), 1),
            "esm_z": sum(1 for r in rows if r.get("esm_wt_logp_z") is not None) / max(len(rows), 1),
            "cons_z": sum(1 for r in rows if r.get("cons_z") is not None) / max(len(rows), 1),
        },
        "note": "Train proteins only; split.test_symbols excluded by symbol or uniprot. Missing features left as NaN. fpocket/P2Rank are not features. Frozen 32 not scored.",
    }
    (RESULTS / "l2_v2_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    pocket = pocket_train(pack, evaled)
    (RESULTS / "l2_v2_pocket_train.json").write_text(json.dumps(pocket, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "status": payload["status"],
                "n": payload["n"],
                "n_proteins": payload["n_proteins"],
                "best_id": payload["best_id"],
                "best_passed": payload["best_passed"],
                "candidates": [
                    {"id": c["id"], "delta": (c["paired_delta"] or {}).get("delta"), "passed": c["passed"]}
                    for c in payload["candidates"]
                ],
                "pocket": {
                    "evo": pocket["landfall_l2_evo_0_1"],
                    "best": pocket["landfall_best"],
                    "fpocket_cache": pocket["external_fpocket"]["n_proteins_with_cache"],
                    "p2rank_cache": pocket["external_p2rank"]["n_proteins_with_cache"],
                },
            },
            ensure_ascii=False,
            default=str,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
