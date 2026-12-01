"""Train-only ligsite pocket ranker. Geometry NMS is not used. Test set unused. Not 0.6."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.pockets import parse_p2rank_csv, pocket_dca_hit  # noqa: E402
from landfall.structure_features import add_geometry, cluster_sequences, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.surface_points import attach_point_features, eval_pockets, loc_summary  # noqa: E402
from pipeline.eval_l2_train_dca import WORK, _find_p2rank_csv  # noqa: E402
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.run_l2_surface import _cache_path, _frozen_split, _map_ligands  # noqa: E402
from pipeline.train_l2 import matrix  # noqa: E402

N_CAND = 10
POCKET_FEATURES = [
    "ligsite_score",
    "n_residues",
    "enclose",
    "ray_hit",
    "n_heavy_8",
    "local_hydro",
    "plddt",
    "pocketness",
    "dist_protein",
    "local_arom",
]


def _pair(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "centroid": loc_summary(rows),
        "dca": loc_summary(rows, hit_key="dca_hit", protein_key="protein_hit_dca"),
    }


def _pocket_row(pocket: dict[str, Any], feat: dict[str, Any], *, symbol: str, cluster: str, y: int) -> dict[str, Any]:
    row = {
        "symbol": symbol,
        "cluster": cluster,
        "y": y,
        "ligsite_score": float(pocket.get("score") or 0.0),
        "n_residues": float(pocket.get("n_residues") or len(pocket.get("residues") or [])),
        "pocket": pocket,
    }
    for key in POCKET_FEATURES:
        if key in row:
            continue
        val = feat.get(key)
        row[key] = float(val) if val is not None else float("nan")
    return row


def _eval_ranked(
    pockets_by: dict[str, list[dict[str, Any]]],
    labels_by: dict[str, dict[str, Any]],
    lig_xyz: dict[str, np.ndarray],
    *,
    top_n: int,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for symbol, pockets in pockets_by.items():
        gene = labels_by.get(symbol) or {}
        positives = {int(x) for x in gene.get("positive_positions") or []}
        centers = gene.get("ligand_centers_af") or []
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


def _models() -> dict[str, Any]:
    return {
        "logreg": Pipeline(
            [
                ("impute", SimpleImputer(strategy="median")),
                ("scaler", StandardScaler()),
                ("clf", LogisticRegression(max_iter=400, class_weight="balanced", random_state=20261119)),
            ]
        ),
        "gbdt2": HistGradientBoostingClassifier(
            max_depth=2,
            learning_rate=0.08,
            max_iter=80,
            min_samples_leaf=20,
            random_state=20261119,
        ),
    }


def _oof_scores(rows: list[dict[str, Any]], name: str) -> np.ndarray:
    groups = np.array([r["cluster"] for r in rows])
    y = np.array([r["y"] for r in rows], dtype=int)
    x = matrix(rows, POCKET_FEATURES)
    n_splits = min(3, len(np.unique(groups)))
    oof = np.full(len(rows), np.nan)
    if n_splits < 2 or not (0 < int(y.sum()) < len(y)):
        return oof
    gkf = GroupKFold(n_splits=n_splits)
    for tr, va in gkf.split(x, y, groups):
        if len(set(y[tr])) < 2:
            continue
        model = _models()[name]
        if name == "gbdt2":
            sw = np.where(y[tr] == 1, (len(tr) - int(y[tr].sum())) / max(int(y[tr].sum()), 1), 1.0)
            model.fit(x[tr], y[tr], sample_weight=sw)
        else:
            model.fit(x[tr], y[tr])
        proba = model.predict_proba(x[va])
        pos = list(model.classes_).index(1) if 1 in list(model.classes_) else -1
        oof[va] = proba[:, pos] if pos >= 0 else 0.0
    return oof


def _rank_by_score(rows: list[dict[str, Any]], scores: np.ndarray) -> dict[str, list[dict[str, Any]]]:
    by: dict[str, list[tuple[float, dict[str, Any]]]] = {}
    for row, sc in zip(rows, scores):
        val = float(sc) if np.isfinite(sc) else float(row.get("ligsite_score") or 0.0)
        by.setdefault(row["symbol"], []).append((val, row["pocket"]))
    out: dict[str, list[dict[str, Any]]] = {}
    for symbol, items in by.items():
        items.sort(key=lambda t: -t[0])
        ranked = []
        for i, (_, pocket) in enumerate(items, start=1):
            rec = dict(pocket)
            rec["id"] = f"ranker_{i}"
            rec["source"] = "ligsite_ranker"
            ranked.append(rec)
        out[symbol] = ranked
    return out


def _protein_hits(eval_rows: list[dict[str, Any]]) -> dict[str, int]:
    return {str(r.get("symbol")): int(r.get("protein_hit_dca") or 0) for r in eval_rows}


def _paired_bootstrap(a: dict[str, int], b: dict[str, int], *, n_boot: int = 200) -> dict[str, Any]:
    keys = sorted(set(a) & set(b))
    if not keys:
        return {}
    va = np.array([a[k] for k in keys], dtype=float)
    vb = np.array([b[k] for k in keys], dtype=float)
    diff = va - vb
    rng = np.random.default_rng(20261119)
    means = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(diff), size=len(diff))
        means.append(float(diff[idx].mean()))
    lo, hi = np.percentile(means, [2.5, 97.5])
    return {
        "n": len(keys),
        "hit_a": int(va.sum()),
        "hit_b": int(vb.sum()),
        "mean_diff": float(diff.mean()),
        "ci95": [float(lo), float(hi)],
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
    lig_xyz: dict[str, np.ndarray] = {}
    native_pockets: dict[str, list[dict[str, Any]]] = {}
    p2_pockets: dict[str, list[dict[str, Any]]] = {}
    pocket_rows: list[dict[str, Any]] = []
    labels_by = {g["symbol"]: g for g in genes}
    n_pos_pockets = 0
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
        seqs[symbol] = sequence_from_trace(tr)
        lig = _map_ligands(gene, tr, cache)
        xyz = lig["xyz"]
        lig_xyz[symbol] = xyz
        pockets = ligsite_grid_pockets(tr, top_n=N_CAND)
        native_pockets[symbol] = pockets
        csv = _find_p2rank_csv(acc, WORK / "p2rank" / acc)
        p2_pockets[symbol] = parse_p2rank_csv(csv) if csv is not None else []
        centers = np.asarray(
            [[float(p["center"]["x"]), float(p["center"]["y"]), float(p["center"]["z"])] for p in pockets if p.get("center")],
            dtype=np.float64,
        )
        feats = attach_point_features(centers, tr) if len(centers) else []
        n_hit = 0
        for i, pocket in enumerate(pockets):
            feat = feats[i] if i < len(feats) else {}
            dca = pocket_dca_hit([pocket], xyz, radius=4.0, top_n=1) if len(xyz) else {}
            y = int((dca.get("n_hit") or 0) > 0)
            n_hit += y
            pocket_rows.append(_pocket_row(pocket, feat, symbol=symbol, cluster=symbol, y=y))
        print(f"    n_pockets={len(pockets)} dca_pos={n_hit} p2rank={symbol in p2_pockets}", flush=True)
        n_pos_pockets += n_hit
    cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    for row in pocket_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])

    native3 = _eval_ranked(native_pockets, labels_by, lig_xyz, top_n=3)
    native5 = _eval_ranked(native_pockets, labels_by, lig_xyz, top_n=5)
    p2_3 = _eval_ranked(p2_pockets, labels_by, lig_xyz, top_n=3)
    print(f"  ligsite_native {_pair(native3)}", flush=True)
    print(f"  p2rank {_pair(p2_3)}", flush=True)

    search: list[dict[str, Any]] = []
    best_name = "gbdt2"
    best_hits = -1
    best_scores = np.full(len(pocket_rows), np.nan)
    for name in ("logreg", "gbdt2"):
        scores = _oof_scores(pocket_rows, name)
        ranked = _rank_by_score(pocket_rows, scores)
        ev = _eval_ranked(ranked, labels_by, lig_xyz, top_n=3)
        dca = _pair(ev)["dca"]
        hits = int(dca.get("n_proteins_with_center_hit") or 0)
        search.append({"model": name, "top3_dca": dca})
        print(f"    search {name} top3_dca={hits}", flush=True)
        if hits > best_hits:
            best_hits = hits
            best_name = name
            best_scores = scores
    ranked = _rank_by_score(pocket_rows, best_scores)
    rank3 = _eval_ranked(ranked, labels_by, lig_xyz, top_n=3)
    rank5 = _eval_ranked(ranked, labels_by, lig_xyz, top_n=5)
    paired = _paired_bootstrap(_protein_hits(rank3), _protein_hits(p2_3))
    y_pt = np.array([r["y"] for r in pocket_rows], dtype=int)
    finite = np.isfinite(best_scores)
    pocket_cv = auroc_auprc(y_pt[finite], best_scores[finite]) if finite.any() else {}
    payload = {
        "retrieved_at": utc_now(),
        "note": (
            "Train-only ranker over LIGSITE grid candidates (N=10). Geometry NMS was not used. "
            "Features are ligand-free descriptors at the candidate center. "
            "Model chosen on train OOF protein-level DCA top-3. P2Rank is a reference, never a feature. "
            "Test proteins unused. Not l2-small-0.6."
        ),
        "n_train_proteins": len(native_pockets),
        "n_pocket_rows": len(pocket_rows),
        "n_pos_pockets": n_pos_pockets,
        "n_cand": N_CAND,
        "features": POCKET_FEATURES,
        "selected_model": best_name,
        "search": search,
        "pocket_cv": pocket_cv,
        "ligsite_native_top3": _pair(native3),
        "ligsite_native_top5": _pair(native5),
        "ranker_top3": _pair(rank3),
        "ranker_top5": _pair(rank5),
        "p2rank_top3": _pair(p2_3),
        "paired_ranker_minus_p2rank": paired,
        "held_out_test_symbols": sorted(test_symbols),
    }
    out = RESULTS / "l2_pocket_ranker_train.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(out),
                "selected": best_name,
                "ligsite_top3_dca": payload["ligsite_native_top3"]["dca"],
                "ranker_top3_dca": payload["ranker_top3"]["dca"],
                "p2rank_top3_dca": payload["p2rank_top3"]["dca"],
                "paired": paired,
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
