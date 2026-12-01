"""Train-only: construct coverage diagnosis + nested residue-OOF stacked on surface points.

Does not train l2-small-0.6, does not touch frozen test numbers. P2Rank is a reference.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import L2_TABLE_FEATURES, add_geometry, cluster_sequences, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.surface_points import (  # noqa: E402
    POINT_FEATURES,
    STACK_FEATURES,
    attach_point_features,
    attach_residue_oof_features,
    eval_pockets,
    label_points,
    loc_summary,
    min_dists_to_xyz,
    nms_cluster_pockets,
    sample_sas_points,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.run_l2_surface import _cache_path, _frozen_split, _map_ligands  # noqa: E402
from pipeline.train_l2 import matrix, residue_rows  # noqa: E402

Q_FROZEN = 0.80
R_FROZEN = 5.0


def _pair(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "centroid": loc_summary(rows),
        "dca": loc_summary(rows, hit_key="dca_hit", protein_key="protein_hit_dca"),
    }


def _gbdt(*, depth: int = 3, max_iter: int = 80) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        max_depth=depth,
        learning_rate=0.08,
        max_iter=max_iter,
        min_samples_leaf=40,
        random_state=20261119,
    )


def _held_by_cluster(
    rows: list[dict[str, Any]],
    cols: list[str],
    *,
    depth: int = 3,
    max_iter: int = 80,
    subsample_neg: bool = False,
) -> dict[str, Any]:
    rng = np.random.default_rng(20261119)
    work = rows
    if subsample_neg:
        kept: list[dict[str, Any]] = []
        by_sym: dict[str, list[dict[str, Any]]] = {}
        for row in rows:
            by_sym.setdefault(row["symbol"], []).append(row)
        for group in by_sym.values():
            pos = [r for r in group if r["y"] == 1]
            neg = [r for r in group if r["y"] == 0]
            if not pos:
                continue
            if len(neg) > 8 * len(pos):
                idx = rng.choice(len(neg), size=8 * len(pos), replace=False)
                neg = [neg[int(i)] for i in idx]
            kept.extend(pos)
            kept.extend(neg)
        work = kept
    if not work:
        return {}
    groups = np.array([r["cluster"] for r in work])
    y = np.array([r["y"] for r in work], dtype=int)
    x = matrix(work, cols)
    n_splits = min(3, len(np.unique(groups)))
    if n_splits < 2 or not (0 < int(y.sum()) < len(y)):
        return {}
    gkf = GroupKFold(n_splits=n_splits)
    held: dict[str, Any] = {}
    oof = np.full(len(work), np.nan)
    for tr, va in gkf.split(x, y, groups):
        if len(set(y[tr])) < 2:
            continue
        sw = np.where(y[tr] == 1, (len(tr) - int(y[tr].sum())) / max(int(y[tr].sum()), 1), 1.0)
        clf = _gbdt(depth=depth, max_iter=max_iter)
        clf.fit(x[tr], y[tr], sample_weight=sw)
        oof[va] = clf.predict_proba(x[va])[:, 1]
        for cid in np.unique(groups[va]):
            held[str(cid)] = clf
    return {"held": held, "oof": oof, "y": y, "n": len(work)}


def _score_all(
    rows: list[dict[str, Any]],
    cols: list[str],
    held: dict[str, Any],
    cluster_of: dict[str, str],
) -> dict[str, tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]]:
    by_sym: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        by_sym.setdefault(row["symbol"], []).append(row)
    out: dict[str, tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]] = {}
    for symbol, group in by_sym.items():
        clf = held.get(cluster_of.get(symbol, symbol))
        if clf is None:
            continue
        pred = clf.predict_proba(matrix(group, cols))[:, 1]
        xyz = np.asarray([[r["x"], r["y"], r["z"]] for r in group], dtype=np.float64)
        out[symbol] = (xyz, pred, group)
    return out


def _eval_pred(
    pred_by: dict[str, tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]],
    labels_by: dict[str, dict[str, Any]],
    traces: dict[str, list],
    lig_xyz: dict[str, np.ndarray],
    *,
    q: float,
    cr: float,
    top_n: int,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for symbol, (xyz, pred, _group) in pred_by.items():
        gene = labels_by.get(symbol) or {}
        positives = {int(x) for x in gene.get("positive_positions") or []}
        centers = gene.get("ligand_centers_af") or []
        thresh = float(np.quantile(pred, q)) if len(pred) >= 20 else float(np.mean(pred))
        pockets = nms_cluster_pockets(xyz, pred, traces[symbol], threshold=thresh, cluster_r=cr, top_n=5, source="surface")
        rows.append(
            {
                "symbol": symbol,
                **eval_pockets(
                    pockets,
                    positives,
                    centers,
                    radius=4.0,
                    top_n=top_n,
                    ligand_xyz=lig_xyz.get(symbol),
                ),
            }
        )
    return rows


def _coverage_diag(
    pred_by: dict[str, tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]],
    lig_xyz: dict[str, np.ndarray],
) -> dict[str, Any]:
    n_genes = 0
    frac_in: list[float] = []
    top_out: list[float] = []
    pos_out: list[float] = []
    top_d_in: list[float] = []
    top_d_out: list[float] = []
    n_empty = 0
    for symbol, (xyz, pred, group) in pred_by.items():
        flags = np.array([int(r.get("in_construct") or 0) for r in group], dtype=int)
        known = np.array([int(r.get("construct_known") or 0) for r in group], dtype=int)
        if not known.any():
            n_empty += 1
            continue
        n_genes += 1
        yy = np.array([r["y"] for r in group], dtype=int)
        frac_in.append(float(flags.mean()) if len(flags) else 0.0)
        top = pred >= (np.quantile(pred, 0.9) if len(pred) >= 20 else np.mean(pred))
        if top.any():
            top_out.append(float(1.0 - flags[top].mean()))
        if yy.any():
            pos_out.append(float(1.0 - flags[yy == 1].mean()))
        lig = lig_xyz.get(symbol)
        if lig is None or len(lig) == 0:
            continue
        dmin = min_dists_to_xyz(xyz, lig)
        for i, keep in enumerate(top):
            if not keep or not np.isfinite(dmin[i]):
                continue
            (top_d_in if flags[i] else top_d_out).append(float(dmin[i]))
    def med(xs: list[float]) -> float | None:
        return None if not xs else float(np.median(xs))
    return {
        "n_genes_with_construct": n_genes,
        "n_genes_empty_construct": n_empty,
        "median_frac_points_in_construct": med(frac_in),
        "median_frac_top10_out_construct": med(top_out),
        "median_frac_pos_out_construct": med(pos_out),
        "top10_in_median_min_dist": med(top_d_in),
        "top10_out_median_min_dist": med(top_d_out),
    }


def run() -> dict[str, Any]:
    ensure_dirs()
    train_symbols, test_symbols = _frozen_split()
    labels_doc = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    genes = [g for g in labels_doc.get("genes") or [] if g.get("ok") and g.get("symbol") in train_symbols]
    print(f"  frozen_train={len(train_symbols)} labelled={len(genes)} held_out_test={len(test_symbols)}", flush=True)
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models([g["uniprot"] for g in genes], tar_path=tar if tar.exists() else None)
    paths = af.get("paths") or {}
    cache_path = _cache_path()
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    seqs: dict[str, str] = {}
    traces: dict[str, list] = {}
    lig_xyz: dict[str, np.ndarray] = {}
    point_rows: list[dict[str, Any]] = []
    residue_all: list[dict[str, Any]] = []
    n_construct = 0
    n_empty_c = 0
    for gene in genes:
        symbol, acc = gene["symbol"], gene["uniprot"]
        cif = Path(paths.get(acc) or "")
        if not cif.exists():
            continue
        print(f"  train {symbol} {acc}", flush=True)
        try:
            raw = read_ca_trace(cif, keep_heavy=True)
            tr = add_pocket_features(add_geometry(raw))
        except Exception as exc:  # noqa: BLE001
            print(f"    geometry fail {type(exc).__name__}: {exc}", flush=True)
            continue
        traces[symbol] = tr
        seqs[symbol] = sequence_from_trace(tr)
        lig = _map_ligands(gene, tr, cache)
        lig_xyz[symbol] = lig["xyz"]
        construct = {int(x) for x in (gene.get("construct") or [])}
        if construct:
            n_construct += 1
        else:
            n_empty_c += 1
        res_rows = residue_rows(symbol, acc, tr, gene, {"fpocket": set(), "p2rank": set()})
        residue_all.extend(res_rows)
        points = sample_sas_points(tr, spacing=2.0)
        y = label_points(points, lig["xyz"]) if len(lig["xyz"]) else np.zeros(len(points), dtype=np.int32)
        feats = attach_point_features(points, tr)
        print(f"    pts={len(points)} pos={int(y.sum())} construct={len(construct)} res_rows={len(res_rows)}", flush=True)
        for i, row in enumerate(feats):
            row["symbol"] = symbol
            row["uniprot"] = acc
            row["y"] = int(y[i]) if i < len(y) else 0
            pos = int(row.get("nearest_pos") or 0)
            row["in_construct"] = int(pos in construct) if construct else 0
            row["construct_known"] = int(bool(construct))
            point_rows.append(row)
    cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    for row in point_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
    for row in residue_all:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
    labels_by = {g["symbol"]: g for g in genes}

    res_fit = _held_by_cluster(residue_all, list(L2_TABLE_FEATURES), depth=2, max_iter=80, subsample_neg=False)
    res_scores: dict[str, dict[int, float]] = {}
    if res_fit.get("held"):
        by_sym: dict[str, list[dict[str, Any]]] = {}
        for row in residue_all:
            by_sym.setdefault(row["symbol"], []).append(row)
        for symbol, group in by_sym.items():
            clf = res_fit["held"].get(cluster_of.get(symbol, symbol))
            if clf is None:
                continue
            pred = clf.predict_proba(matrix(group, list(L2_TABLE_FEATURES)))[:, 1]
            res_scores[symbol] = {int(r["protein_pos"]): float(p) for r, p in zip(group, pred)}
    attach_residue_oof_features(point_rows, traces, res_scores)
    res_cv: dict[str, Any] = {}
    if res_fit.get("oof") is not None:
        oof = res_fit["oof"]
        mask = np.isfinite(oof)
        res_cv = auroc_auprc(res_fit["y"][mask], oof[mask])
    print(f"  residue-oof {res_cv}", flush=True)

    geom_fit = _held_by_cluster(point_rows, POINT_FEATURES, subsample_neg=True)
    geom_pred = _score_all(point_rows, POINT_FEATURES, geom_fit.get("held") or {}, cluster_of)
    cover = _coverage_diag(geom_pred, lig_xyz)
    print(f"  coverage {cover}", flush=True)
    geom_rows = _eval_pred(geom_pred, labels_by, traces, lig_xyz, q=Q_FROZEN, cr=R_FROZEN, top_n=3)
    print(f"  geom { _pair(geom_rows) }", flush=True)

    stack_fit = _held_by_cluster(point_rows, STACK_FEATURES, subsample_neg=True)
    stack_pred = _score_all(point_rows, STACK_FEATURES, stack_fit.get("held") or {}, cluster_of)
    stack_rows = _eval_pred(stack_pred, labels_by, traces, lig_xyz, q=Q_FROZEN, cr=R_FROZEN, top_n=3)
    stack5 = _eval_pred(stack_pred, labels_by, traces, lig_xyz, q=Q_FROZEN, cr=R_FROZEN, top_n=5)
    print(f"  stack { _pair(stack_rows) }", flush=True)

    pu_rows_src = [r for r in point_rows if r["y"] == 1 or r.get("in_construct") == 1 or not r.get("construct_known")]
    pu_fit = _held_by_cluster(pu_rows_src, STACK_FEATURES, subsample_neg=True)
    pu_pred = _score_all(point_rows, STACK_FEATURES, pu_fit.get("held") or {}, cluster_of)
    pu_eval = _eval_pred(pu_pred, labels_by, traces, lig_xyz, q=Q_FROZEN, cr=R_FROZEN, top_n=3)
    print(f"  stack_pu { _pair(pu_eval) }", flush=True)

    p2 = {}
    dca_path = RESULTS / "l2_train_dca.json"
    if dca_path.exists():
        prev = json.loads(dca_path.read_text(encoding="utf-8"))
        p2 = {"p2rank": prev.get("p2rank"), "oracle": prev.get("oracle"), "surface_oof_top3": prev.get("surface_oof_top3")}

    payload = {
        "retrieved_at": utc_now(),
        "note": (
            "Train-only nested residue-OOF stacked on native surface points. "
            "Residue model uses L2 table features, GroupKFold by 4-mer cluster, not the frozen 0.4 weights. "
            "PU drops out-of-construct negatives. Threshold frozen at q=0.80 cluster_r=5 Å. "
            "Test proteins were not used. Not l2-small-0.6."
        ),
        "n_train_proteins": len(traces),
        "n_points": len(point_rows),
        "n_pos_points": sum(int(r["y"]) for r in point_rows),
        "n_genes_with_construct": n_construct,
        "n_genes_empty_construct": n_empty_c,
        "features_point": POINT_FEATURES,
        "features_stack": STACK_FEATURES,
        "residue_oof_cv": res_cv,
        "coverage": cover,
        "geom": _pair(geom_rows),
        "stack": _pair(stack_rows),
        "stack_top5": _pair(stack5),
        "stack_pu": _pair(pu_eval),
        "frozen_surface": {"quantile": Q_FROZEN, "cluster_r": R_FROZEN},
        "reference_from_l2_train_dca": p2,
        "held_out_test_symbols": sorted(test_symbols),
    }
    out = RESULTS / "l2_surface_stack_train.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(out),
                "coverage": cover,
                "geom_dca": (payload["geom"] or {}).get("dca"),
                "stack_dca": (payload["stack"] or {}).get("dca"),
                "stack_pu_dca": (payload["stack_pu"] or {}).get("dca"),
            },
            default=str,
        ),
        flush=True,
    )
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
