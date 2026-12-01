"""Train-only geometry / pocket-center diagnostic. Does not touch the frozen 0.4 test numbers."""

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
from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.pockets import pocket_center_hit, residue_overlap  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    L2_NEIGHBOR_FEATURES,
    L2_TABLE_FEATURES,
    add_geometry,
    cluster_sequences,
    read_ca_trace,
    sequence_from_trace,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import matrix  # noqa: E402
from pipeline.train_l2 import pockets_from_scores, residue_rows  # noqa: E402

GEOM = ["sasa_z", "ligsite_z", "hemisphere_z", "pocketness_z", "win_ligsite_z", "burial_z", "cleft_z"]
NB = list(L2_NEIGHBOR_FEATURES)


def _quantile_bins(values: np.ndarray, y: np.ndarray, *, n_bins: int = 6) -> list[dict[str, Any]]:
    finite = values[np.isfinite(values)]
    if finite.size < n_bins:
        return []
    edges = np.unique(np.quantile(finite, np.linspace(0.0, 1.0, n_bins + 1)))
    if edges.size < 3:
        return []
    out: list[dict[str, Any]] = []
    for i in range(len(edges) - 1):
        lo, hi = float(edges[i]), float(edges[i + 1])
        if i < len(edges) - 2:
            mask = (values >= lo) & (values < hi) & np.isfinite(values)
        else:
            mask = (values >= lo) & (values <= hi) & np.isfinite(values)
        n = int(mask.sum())
        n_pos = int(y[mask].sum()) if n else 0
        out.append(
            {
                "bin": i,
                "lo": lo,
                "hi": hi,
                "n": n,
                "n_pos": n_pos,
                "rate": None if n == 0 else n_pos / n,
            }
        )
    return out


def _cv_small_tree(rows: list[dict[str, Any]], cols: list[str], *, seed: int) -> dict[str, Any]:
    groups = np.array([r["cluster"] for r in rows])
    y = np.array([r["y"] for r in rows], dtype=int)
    x = matrix(rows, cols)
    uniq = np.unique(groups)
    n_splits = min(3, len(uniq))
    if n_splits < 2 or int(y.sum()) == 0 or int(y.sum()) == len(y):
        return {"n": len(rows), "n_pos": int(y.sum()), "n_folds": 0, "auroc_mean": None, "auprc_mean": None}
    gkf = GroupKFold(n_splits=n_splits)
    aurocs: list[float] = []
    auprcs: list[float] = []
    for tr, va in gkf.split(x, y, groups):
        if len(set(y[tr])) < 2 or len(set(y[va])) < 2:
            continue
        clf = HistGradientBoostingClassifier(
            max_depth=3,
            learning_rate=0.08,
            max_iter=80,
            min_samples_leaf=40,
            random_state=seed,
        )
        clf.fit(x[tr], y[tr])
        pred = clf.predict_proba(x[va])[:, 1]
        rec = auroc_auprc(y[va], pred)
        if rec.get("auroc") is not None:
            aurocs.append(float(rec["auroc"]))
        if rec.get("auprc") is not None:
            auprcs.append(float(rec["auprc"]))
    return {
        "n": len(rows),
        "n_pos": int(y.sum()),
        "n_folds": len(aurocs),
        "auroc_mean": None if not aurocs else float(np.mean(aurocs)),
        "auprc_mean": None if not auprcs else float(np.mean(auprcs)),
        "cols": cols,
    }


def _score_map(trace: list[dict[str, Any]], key: str) -> dict[int, float]:
    return {int(a["pos"]): float(a.get(key) or 0.0) for a in trace}


def _loc_row(pockets: list[dict[str, Any]], positives: set[int], centers: list[dict[str, Any]]) -> dict[str, Any]:
    hit = pocket_center_hit(pockets, centers, radius=4.0, top_n=3) if centers else {}
    overlap = residue_overlap(pockets, positives, top_n=3) if positives else {}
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
    recalls = [float((r.get("overlap_top3") or {}).get("recall")) for r in rows if (r.get("overlap_top3") or {}).get("recall") is not None]
    return {
        "n_proteins": n,
        "n_proteins_with_center_hit": n_hit,
        "center_hit_proteins": None if n == 0 else n_hit / n,
        "n_ligand_centers": lig,
        "n_center_hits": hits,
        "center_hit_rate": None if lig == 0 else hits / lig,
        "median_top3_recall": None if not recalls else float(np.median(recalls)),
    }


def run() -> dict[str, Any]:
    ensure_dirs()
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    train_symbols = set((metrics.get("split") or {}).get("train_symbols") or [])
    labels_doc = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    genes = [g for g in labels_doc.get("genes") or [] if g.get("ok") and g.get("symbol")]
    accessions = [g["uniprot"] for g in genes if g.get("uniprot")]
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models(accessions, tar_path=tar if tar.exists() else None)
    paths = af.get("paths") or {}
    seqs: dict[str, str] = {}
    traces: dict[str, list] = {}
    print(f"  train_symbols={len(train_symbols)} labelled={len(genes)}", flush=True)
    for gene in genes:
        symbol, acc = gene["symbol"], gene["uniprot"]
        cif = Path(paths.get(acc) or "")
        if not cif.exists():
            continue
        raw = read_ca_trace(cif, keep_heavy=False)
        if len(raw) < 40:
            continue
        tr = add_geometry(raw)
        seqs[symbol] = sequence_from_trace(tr)
        traces[symbol] = tr
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    rows: list[dict[str, Any]] = []
    loc_methods: dict[str, list[dict[str, Any]]] = {
        "pocketness_mean": [],
        "pocketness_weighted": [],
        "pocketness_argmax": [],
        "pocketness_surface_weighted": [],
        "ligsite_grid": [],
    }
    n_train_geom = 0
    for gene in genes:
        symbol = gene["symbol"]
        if symbol not in train_symbols or symbol not in traces:
            continue
        acc = gene["uniprot"]
        cif = Path(paths.get(acc) or "")
        print(f"  train {symbol} {acc}", flush=True)
        try:
            raw = read_ca_trace(cif, keep_heavy=True)
            tr = add_pocket_features(add_geometry(raw))
        except Exception as exc:  # noqa: BLE001
            print(f"    geometry fail {type(exc).__name__}: {exc}", flush=True)
            continue
        traces[symbol] = tr
        rec_rows = residue_rows(symbol, acc, tr, gene, {"fpocket": set(), "p2rank": set()})
        for row in rec_rows:
            row["cluster"] = cluster_of.get(symbol, symbol)
            row["split"] = "train"
        rows.extend(rec_rows)
        n_train_geom += 1
        positives = {int(x) for x in gene.get("positive_positions") or []}
        centers = gene.get("ligand_centers_af") or []
        pocketness = _score_map(tr, "pocketness")
        sasa_vals = [float(a.get("sasa") or 0.0) for a in tr]
        med_sasa = float(np.median(sasa_vals)) if sasa_vals else 0.0
        loc_methods["pocketness_mean"].append(
            {"symbol": symbol, **_loc_row(pockets_from_scores(tr, pocketness, top_frac=0.1, center_mode="mean"), positives, centers)}
        )
        loc_methods["pocketness_weighted"].append(
            {"symbol": symbol, **_loc_row(pockets_from_scores(tr, pocketness, top_frac=0.1, center_mode="weighted"), positives, centers)}
        )
        loc_methods["pocketness_argmax"].append(
            {"symbol": symbol, **_loc_row(pockets_from_scores(tr, pocketness, top_frac=0.1, center_mode="argmax"), positives, centers)}
        )
        loc_methods["pocketness_surface_weighted"].append(
            {
                "symbol": symbol,
                **_loc_row(
                    pockets_from_scores(tr, pocketness, top_frac=0.1, center_mode="weighted", min_sasa=med_sasa),
                    positives,
                    centers,
                ),
            }
        )
        loc_methods["ligsite_grid"].append({"symbol": symbol, **_loc_row(ligsite_grid_pockets(tr, top_n=3), positives, centers)})
        print(f"    n={len(rec_rows)} pos={sum(r['y'] for r in rec_rows)}", flush=True)
    y = np.array([r["y"] for r in rows], dtype=int)
    single: dict[str, Any] = {}
    bins: dict[str, Any] = {}
    for feat in GEOM + NB + ["sasa", "ligsite", "burial"]:
        vals = np.array([float(r[feat]) if r.get(feat) is not None else np.nan for r in rows], dtype=float)
        rec = auroc_auprc(y, np.nan_to_num(vals, nan=0.0))
        single[feat] = rec
        bins[feat] = _quantile_bins(vals, y)
    cv = {
        "geom": _cv_small_tree(rows, GEOM, seed=20261119),
        "geom_nb": _cv_small_tree(rows, GEOM + NB, seed=20261119),
        "table": _cv_small_tree(rows, list(L2_TABLE_FEATURES), seed=20261119),
        "table_nb": _cv_small_tree(rows, list(L2_TABLE_FEATURES) + NB, seed=20261119),
    }
    payload = {
        "retrieved_at": utc_now(),
        "note": "Train-cluster diagnostic only. Frozen l2-small-0.4 test numbers are not recomputed.",
        "n_train_proteins_geometry": n_train_geom,
        "n_rows": len(rows),
        "n_pos": int(y.sum()) if len(rows) else 0,
        "n_clusters": len({r["cluster"] for r in rows}),
        "single_feature": single,
        "binding_rate_bins": bins,
        "cluster_cv_small_tree": cv,
        "pocket_localization_train": {name: _agg_loc(items) for name, items in loc_methods.items()},
    }
    out = RESULTS / "l2_geometry_diag.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"out": str(out), "cv": cv, "loc": payload["pocket_localization_train"]}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
