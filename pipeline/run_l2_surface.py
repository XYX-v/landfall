"""Train-only surface-point pocket layer. Does not touch frozen 0.4/0.5 test numbers."""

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
from landfall.mmcif import read_atoms  # noqa: E402
from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.structure_features import add_geometry, cluster_sequences, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.surface_points import (  # noqa: E402
    POINT_FEATURES,
    attach_point_features,
    eval_pockets,
    label_points,
    loc_summary,
    map_ligand_heavies_af,
    min_dists_to_xyz,
    nms_cluster_pockets,
    sample_sas_points,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.fetch_structures import fetch_pdb_mmcif  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import matrix  # noqa: E402
from pipeline.train_l2 import pockets_from_scores  # noqa: E402


def _frozen_split() -> tuple[set[str], set[str]]:
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    split = metrics.get("split") or {}
    return set(split.get("train_symbols") or []), set(split.get("test_symbols") or [])


def _cache_path() -> Path:
    return RESULTS / "l2_ligand_heavies_train.json"


def _map_ligands(gene: dict[str, Any], trace: list[dict[str, Any]], cache: dict[str, Any]) -> dict[str, Any]:
    symbol = gene["symbol"]
    hit = cache.get(symbol)
    if hit and hit.get("xyz"):
        return {
            "xyz": np.asarray(hit["xyz"], dtype=np.float64),
            "centers": hit.get("centers") or list(gene.get("ligand_centers_af") or []),
            "n_cif": int(hit.get("n_cif") or 0),
            "cached": True,
        }
    acc = gene["uniprot"]
    xyz_all: list[list[float]] = []
    centers: list[dict[str, Any]] = list(gene.get("ligand_centers_af") or [])
    n_ok = 0
    for pdb_id in (gene.get("pdb_ids") or ([gene.get("pdb_id")] if gene.get("pdb_id") else [])):
        if not pdb_id:
            continue
        got = fetch_pdb_mmcif(str(pdb_id))
        path = Path(got.get("path") or "")
        if not got.get("ok") or not path.exists():
            continue
        try:
            atoms = read_atoms(path)
            mapped = map_ligand_heavies_af(atoms, acc, trace)
        except Exception as exc:  # noqa: BLE001
            print(f"    ligand-map fail {pdb_id} {type(exc).__name__}: {exc}", flush=True)
            continue
        n_ok += 1
        if len(mapped["xyz"]):
            xyz_all.extend(mapped["xyz"].tolist())
        if mapped.get("centers") and not (gene.get("ligand_centers_af")):
            centers = mapped["centers"]
    xyz = np.asarray(xyz_all, dtype=np.float64) if xyz_all else np.zeros((0, 3), dtype=np.float64)
    cache[symbol] = {"xyz": xyz.tolist(), "centers": centers, "n_cif": n_ok}
    return {"xyz": xyz, "centers": centers, "n_cif": n_ok, "cached": False}


def run() -> dict[str, Any]:
    ensure_dirs()
    train_symbols, test_symbols = _frozen_split()
    labels_doc = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    genes = [g for g in labels_doc.get("genes") or [] if g.get("ok") and g.get("symbol") in train_symbols]
    print(f"  frozen_train={len(train_symbols)} labelled_train={len(genes)} held_out_test={len(test_symbols)}", flush=True)
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models([g["uniprot"] for g in genes], tar_path=tar if tar.exists() else None)
    paths = af.get("paths") or {}
    seqs: dict[str, str] = {}
    traces: dict[str, list] = {}
    lig_xyz: dict[str, np.ndarray] = {}
    point_rows: list[dict[str, Any]] = []
    per_gene: dict[str, dict[str, Any]] = {}
    oracle_by_r: dict[float, list[dict[str, Any]]] = {4.0: [], 6.0: [], 8.0: []}
    ligsite_rows: list[dict[str, Any]] = []
    residue_rows_loc: list[dict[str, Any]] = []
    cache_path = _cache_path()
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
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
        if not lig.get("cached"):
            cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
        lig_xyz[symbol] = lig["xyz"]
        points = sample_sas_points(tr, spacing=2.0)
        y = label_points(points, lig["xyz"]) if len(lig["xyz"]) else np.zeros(len(points), dtype=np.int32)
        feats = attach_point_features(points, tr)
        positives = {int(x) for x in gene.get("positive_positions") or []}
        centers = gene.get("ligand_centers_af") or lig["centers"] or []
        print(
            f"    points={len(points)} pos_pts={int(y.sum())} lig_atoms={len(lig['xyz'])} n_cif={lig['n_cif']} cached={lig.get('cached')}",
            flush=True,
        )
        rec = {
            "symbol": symbol,
            "n_points": int(len(points)),
            "n_pos_points": int(y.sum()),
            "n_ligand_atoms": int(len(lig["xyz"])),
            "n_centers": len(centers),
        }
        if len(points) and int(y.sum()) >= 1:
            oracle = nms_cluster_pockets(points, y.astype(float), tr, threshold=0.5, cluster_r=6.0, top_n=5, source="oracle")
            rec["oracle"] = eval_pockets(oracle, positives, centers, radius=4.0, top_n=3)
            for rad in (4.0, 6.0, 8.0):
                oracle_by_r[rad].append({"symbol": symbol, **eval_pockets(oracle, positives, centers, radius=rad, top_n=3)})
        pocketness = {int(a["pos"]): float(a.get("pocketness") or 0.0) for a in tr}
        residue_rows_loc.append(
            {"symbol": symbol, **eval_pockets(pockets_from_scores(tr, pocketness, top_frac=0.1, center_mode="mean"), positives, centers)}
        )
        ligsite_rows.append({"symbol": symbol, **eval_pockets(ligsite_grid_pockets(tr, top_n=3), positives, centers)})
        per_gene[symbol] = rec
        for i, row in enumerate(feats):
            row["symbol"] = symbol
            row["uniprot"] = acc
            row["y"] = int(y[i]) if i < len(y) else 0
            point_rows.append(row)
    cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    for row in point_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
    oracle_sum = {str(int(r)): loc_summary(rows) for r, rows in oracle_by_r.items()}
    print(f"  oracle {oracle_sum}", flush=True)
    cv: dict[str, Any] = {}
    surface_rows: list[dict[str, Any]] = []
    if point_rows and (oracle_sum.get("4") or {}).get("n_proteins", 0) >= 8:
        rng = np.random.default_rng(20261119)
        kept: list[dict[str, Any]] = []
        by_sym: dict[str, list[dict[str, Any]]] = {}
        for row in point_rows:
            by_sym.setdefault(row["symbol"], []).append(row)
        for symbol, group in by_sym.items():
            pos = [r for r in group if r["y"] == 1]
            neg = [r for r in group if r["y"] == 0]
            if not pos:
                continue
            if len(neg) > 8 * len(pos):
                idx = rng.choice(len(neg), size=8 * len(pos), replace=False)
                neg = [neg[int(i)] for i in idx]
            kept.extend(pos)
            kept.extend(neg)
        groups = np.array([r["cluster"] for r in kept])
        y = np.array([r["y"] for r in kept], dtype=int)
        x = matrix(kept, POINT_FEATURES)
        n_splits = min(3, len(np.unique(groups)))
        oof = np.full(len(kept), np.nan)
        gkf = GroupKFold(n_splits=n_splits) if n_splits >= 2 and 0 < int(y.sum()) < len(y) else None
        if gkf is not None:
            for tr, va in gkf.split(x, y, groups):
                if len(set(y[tr])) < 2:
                    continue
                sw = np.where(y[tr] == 1, (len(tr) - int(y[tr].sum())) / max(int(y[tr].sum()), 1), 1.0)
                clf = HistGradientBoostingClassifier(
                    max_depth=3,
                    learning_rate=0.08,
                    max_iter=80,
                    min_samples_leaf=40,
                    random_state=20261119,
                )
                clf.fit(x[tr], y[tr], sample_weight=sw)
                oof[va] = clf.predict_proba(x[va])[:, 1]
        cv = auroc_auprc(y[np.isfinite(oof)], oof[np.isfinite(oof)])
        print(f"  point-cv {cv}", flush=True)
        pred_by_symbol: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        if gkf is not None:
            all_by: dict[str, list[dict[str, Any]]] = {}
            for row in point_rows:
                all_by.setdefault(row["symbol"], []).append(row)
            held_models: dict[str, Any] = {}
            for tr, va in gkf.split(x, y, groups):
                if len(set(y[tr])) < 2:
                    continue
                sw = np.where(y[tr] == 1, (len(tr) - int(y[tr].sum())) / max(int(y[tr].sum()), 1), 1.0)
                clf = HistGradientBoostingClassifier(
                    max_depth=3,
                    learning_rate=0.08,
                    max_iter=80,
                    min_samples_leaf=40,
                    random_state=20261119,
                )
                clf.fit(x[tr], y[tr], sample_weight=sw)
                for cid in np.unique(groups[va]):
                    held_models[str(cid)] = clf
            for symbol, group in all_by.items():
                clf = held_models.get(cluster_of.get(symbol, symbol))
                if clf is None:
                    continue
                pred = clf.predict_proba(matrix(group, POINT_FEATURES))[:, 1]
                xyz = np.asarray([[r["x"], r["y"], r["z"]] for r in group], dtype=np.float64)
                pred_by_symbol[symbol] = (xyz, pred)
        labels_by = {g["symbol"]: g for g in genes}
        search: list[dict[str, Any]] = []
        diagnose: dict[str, Any] = {}
        if not pred_by_symbol:
            diagnose = {"n_genes_auroc": 0, "note": "no held-out models"}
        else:
            for q in (0.80, 0.88, 0.94):
                for cr in (5.0, 6.0, 8.0):
                    rows3: list[dict[str, Any]] = []
                    rows5: list[dict[str, Any]] = []
                    for symbol, (xyz, pred) in pred_by_symbol.items():
                        gene = labels_by.get(symbol) or {}
                        positives = {int(x) for x in gene.get("positive_positions") or []}
                        centers = gene.get("ligand_centers_af") or []
                        thresh = float(np.quantile(pred, q)) if len(pred) >= 20 else float(np.mean(pred))
                        pockets = nms_cluster_pockets(
                            xyz, pred, traces[symbol], threshold=thresh, cluster_r=cr, top_n=5, source="surface"
                        )
                        rows3.append({"symbol": symbol, **eval_pockets(pockets, positives, centers, radius=4.0, top_n=3)})
                        rows5.append({"symbol": symbol, **eval_pockets(pockets, positives, centers, radius=4.0, top_n=5)})
                    rec = {"quantile": q, "cluster_r": cr, "top3": loc_summary(rows3), "top5": loc_summary(rows5)}
                    search.append(rec)
                    print(
                        f"    search q={q} r={cr} top3={rec['top3']['n_proteins_with_center_hit']} top5={rec['top5']['n_proteins_with_center_hit']}",
                        flush=True,
                    )
            best = max(search, key=lambda r: (r["top3"]["n_proteins_with_center_hit"] or 0, r["top3"]["n_center_hits"] or 0))
            q_b, cr_b = float(best["quantile"]), float(best["cluster_r"])
            diagnose_auroc: list[float] = []
            top_d: list[float] = []
            pos_d: list[float] = []
            for symbol, (xyz, pred) in pred_by_symbol.items():
                gene = labels_by.get(symbol) or {}
                positives = {int(x) for x in gene.get("positive_positions") or []}
                centers = gene.get("ligand_centers_af") or []
                group = all_by.get(symbol) or []
                yy = [r["y"] for r in group]
                rec_g = auroc_auprc(yy, pred)
                if rec_g.get("auroc") is not None:
                    diagnose_auroc.append(float(rec_g["auroc"]))
                lig = lig_xyz.get(symbol)
                if lig is not None and len(lig):
                    dmin = min_dists_to_xyz(xyz, lig)
                    top = pred >= (np.quantile(pred, 0.9) if len(pred) >= 20 else np.mean(pred))
                    top_d.extend([float(v) for v in dmin[top] if np.isfinite(v)])
                    pos_mask = np.array(yy, dtype=int) == 1
                    pos_d.extend([float(v) for v in dmin[pos_mask] if np.isfinite(v)])
                thresh = float(np.quantile(pred, q_b)) if len(pred) >= 20 else float(np.mean(pred))
                pockets = nms_cluster_pockets(
                    xyz, pred, traces[symbol], threshold=thresh, cluster_r=cr_b, top_n=5, source="surface"
                )
                rec = eval_pockets(pockets, positives, centers, radius=4.0, top_n=3)
                surface_rows.append({"symbol": symbol, **rec})
                per_gene.setdefault(symbol, {})["surface_oof"] = rec
            diagnose = {
                "n_genes_auroc": len(diagnose_auroc),
                "median_gene_auroc": None if not diagnose_auroc else float(np.median(diagnose_auroc)),
                "top10_median_min_dist": None if not top_d else float(np.median(top_d)),
                "pos_median_min_dist": None if not pos_d else float(np.median(pos_d)),
                "selected": best,
                "search": search,
            }
            print(
                "  diagnose "
                + json.dumps({k: diagnose[k] for k in diagnose if k != "search"}, default=str),
                flush=True,
            )
    else:
        diagnose = {}
        best = {}
    payload = {
        "retrieved_at": utc_now(),
        "note": "Train-only native surface-point diagnostic on frozen l2-small-0.4 train proteins. Test proteins were not used.",
        "n_train_proteins": len(per_gene),
        "n_points": len(point_rows),
        "n_pos_points": sum(int(r["y"]) for r in point_rows),
        "features": POINT_FEATURES,
        "oracle": oracle_sum,
        "ligsite_grid": loc_summary(ligsite_rows),
        "residue_pocketness": loc_summary(residue_rows_loc),
        "surface_oof": loc_summary(surface_rows),
        "point_cv": cv,
        "diagnose": diagnose,
        "held_out_test_symbols": sorted(test_symbols),
    }
    out = RESULTS / "l2_surface_train.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(out),
                "summary": {
                    k: payload[k]
                    for k in ("oracle", "ligsite_grid", "residue_pocketness", "surface_oof", "point_cv")
                },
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
