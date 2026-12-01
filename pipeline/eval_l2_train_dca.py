"""Train-only DCA re-evaluation. Does not retrain 0.4/0.5 or touch the frozen test set.

Compares centroid-to-centroid vs DCA (any ligand heavy, 4 Å) after clustering ligand
heavies into sites. Surface OOF uses the frozen train-selected q=0.80, cluster_r=5 Å.
P2Rank/fpocket are references, never features.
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

from landfall.mmcif import read_atoms, write_pdb  # noqa: E402
from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv  # noqa: E402
from landfall.structure_features import add_geometry, cluster_sequences, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.surface_points import (  # noqa: E402
    POINT_FEATURES,
    attach_point_features,
    eval_pockets,
    label_points,
    loc_summary,
    nms_cluster_pockets,
    sample_sas_points,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.run_l2_surface import _cache_path, _frozen_split, _map_ligands  # noqa: E402
from pipeline.train_l1 import matrix  # noqa: E402
from pipeline.train_l2 import _java_home, _run_p2rank_local, pockets_from_scores  # noqa: E402

Q_FROZEN = 0.80
R_FROZEN = 5.0
WORK = SLICES / "pockets" / "l2_train"


def _pair(rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "centroid": loc_summary(rows),
        "dca": loc_summary(rows, hit_key="dca_hit", protein_key="protein_hit_dca"),
    }


def _find_p2rank_csv(acc: str, pr_dir: Path) -> Path | None:
    for base in (pr_dir, SLICES / "pockets" / "p2rank" / acc, SLICES / "pockets" / "l2_test" / "p2rank" / acc):
        if not base.exists():
            continue
        csvs = list(base.glob("*predictions.csv")) + list(base.glob("**/*predictions.csv"))
        if csvs:
            return csvs[0]
    return None


def _run_tools(acc: str, cif: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    WORK.mkdir(parents=True, exist_ok=True)
    pdb = WORK / f"{acc}.pdb"
    log: dict[str, Any] = {"p2rank": {}, "fpocket": {}}
    if not pdb.exists():
        write_pdb(read_atoms(cif), pdb)
    pr_dir = WORK / "p2rank" / acc
    csv = _find_p2rank_csv(acc, pr_dir)
    pr_pockets: list[dict[str, Any]] = []
    if csv is None:
        try:
            log["p2rank"] = _run_p2rank_local(pdb, pr_dir)
            csv = _find_p2rank_csv(acc, pr_dir)
        except Exception as exc:  # noqa: BLE001
            log["p2rank"] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
    if csv is not None:
        pr_pockets = parse_p2rank_csv(csv)
        log["p2rank"] = {**(log.get("p2rank") or {}), "ok": True, "n_pockets": len(pr_pockets), "csv": str(csv)}
    else:
        log["p2rank"] = {**(log.get("p2rank") or {}), "ok": False}
    fp_pockets: list[dict[str, Any]] = []
    fp_dir = WORK / f"{acc}_out"
    if fp_dir.exists():
        fp_pockets = parse_fpocket_dir(fp_dir)
        log["fpocket"] = {"ok": bool(fp_pockets), "reused": True, "n_pockets": len(fp_pockets)}
    else:
        log["fpocket"] = {
            "ok": False,
            "skipped": True,
            "error": "docker fpocket skipped on the 116-protein train set; per-protein timeout was ~3 min",
        }
    return pr_pockets, fp_pockets, log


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
    oracle_rows: list[dict[str, Any]] = []
    ligsite_rows: list[dict[str, Any]] = []
    residue_rows: list[dict[str, Any]] = []
    p2rank_rows: list[dict[str, Any]] = []
    fpocket_rows: list[dict[str, Any]] = []
    tool_logs: dict[str, Any] = {}
    n_sites = 0
    n_centers = 0
    n_heavies = 0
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
        xyz = lig["xyz"]
        lig_xyz[symbol] = xyz
        positives = {int(x) for x in gene.get("positive_positions") or []}
        centers = gene.get("ligand_centers_af") or lig["centers"] or []
        n_centers += len(centers)
        n_heavies += int(len(xyz))
        points = sample_sas_points(tr, spacing=2.0)
        y = label_points(points, xyz) if len(xyz) else np.zeros(len(points), dtype=np.int32)
        feats = attach_point_features(points, tr)
        kw = dict(positives=positives, centers=centers, radius=4.0, ligand_xyz=xyz)
        if len(points) and int(y.sum()) >= 1:
            oracle = nms_cluster_pockets(points, y.astype(float), tr, threshold=0.5, cluster_r=6.0, top_n=5, source="oracle")
            oracle_rows.append({"symbol": symbol, **eval_pockets(oracle, top_n=3, **kw)})
        residue_rows.append(
            {
                "symbol": symbol,
                **eval_pockets(
                    pockets_from_scores(tr, {int(a["pos"]): float(a.get("pocketness") or 0.0) for a in tr}, top_frac=0.1, center_mode="mean"),
                    top_n=3,
                    **kw,
                ),
            }
        )
        ligsite_rows.append({"symbol": symbol, **eval_pockets(ligsite_grid_pockets(tr, top_n=3), top_n=3, **kw)})
        pr_pockets, fp_pockets, tlog = _run_tools(acc, cif)
        tool_logs[symbol] = tlog
        p2rank_rows.append({"symbol": symbol, **eval_pockets(pr_pockets, top_n=3, **kw)})
        fpocket_rows.append({"symbol": symbol, **eval_pockets(fp_pockets, top_n=3, **kw)})
        dca = (p2rank_rows[-1].get("dca_hit") or {})
        n_sites += int(dca.get("n_ligand_sites") or 0)
        print(
            f"    pts={len(points)} pos={int(y.sum())} heavies={len(xyz)} sites={dca.get('n_ligand_sites')} "
            f"p2rank={tlog.get('p2rank', {}).get('ok')} fpocket={tlog.get('fpocket', {}).get('ok')}",
            flush=True,
        )
        for i, row in enumerate(feats):
            row["symbol"] = symbol
            row["uniprot"] = acc
            row["y"] = int(y[i]) if i < len(y) else 0
            point_rows.append(row)
    cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    for row in point_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
    surface3: list[dict[str, Any]] = []
    surface5: list[dict[str, Any]] = []
    labels_by = {g["symbol"]: g for g in genes}
    if point_rows:
        rng = np.random.default_rng(20261119)
        kept: list[dict[str, Any]] = []
        by_sym: dict[str, list[dict[str, Any]]] = {}
        for row in point_rows:
            by_sym.setdefault(row["symbol"], []).append(row)
        for _symbol, group in by_sym.items():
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
        gkf = GroupKFold(n_splits=n_splits) if n_splits >= 2 and 0 < int(y.sum()) < len(y) else None
        pred_by_symbol: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        if gkf is not None:
            held: dict[str, Any] = {}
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
                    held[str(cid)] = clf
            for symbol, group in by_sym.items():
                clf = held.get(cluster_of.get(symbol, symbol))
                if clf is None:
                    continue
                pred = clf.predict_proba(matrix(group, POINT_FEATURES))[:, 1]
                xyzp = np.asarray([[r["x"], r["y"], r["z"]] for r in group], dtype=np.float64)
                pred_by_symbol[symbol] = (xyzp, pred)
        for symbol, (xyzp, pred) in pred_by_symbol.items():
            gene = labels_by.get(symbol) or {}
            positives = {int(x) for x in gene.get("positive_positions") or []}
            centers = gene.get("ligand_centers_af") or []
            thresh = float(np.quantile(pred, Q_FROZEN)) if len(pred) >= 20 else float(np.mean(pred))
            pockets = nms_cluster_pockets(
                xyzp, pred, traces[symbol], threshold=thresh, cluster_r=R_FROZEN, top_n=5, source="surface"
            )
            kw = dict(positives=positives, centers=centers, radius=4.0, ligand_xyz=lig_xyz.get(symbol))
            surface3.append({"symbol": symbol, **eval_pockets(pockets, top_n=3, **kw)})
            surface5.append({"symbol": symbol, **eval_pockets(pockets, top_n=5, **kw)})
        print(f"  surface_oof top3 {_pair(surface3)}", flush=True)
    payload = {
        "retrieved_at": utc_now(),
        "note": (
            "Train-only re-evaluation on frozen l2-small-0.4 train proteins. "
            "DCA = pocket center within 4 Å of any mapped ligand heavy atom; sites clustered at 4 Å. "
            "Surface OOF uses frozen q=0.80 cluster_r=5 Å from the previous train search. "
            "Not a new model. Test proteins were not used. P2Rank/fpocket are references, never features."
        ),
        "n_train_proteins": len(oracle_rows) or len(ligsite_rows),
        "n_ligand_centroids_raw": n_centers,
        "n_ligand_heavies": n_heavies,
        "n_ligand_sites_dca": n_sites,
        "frozen_surface": {"quantile": Q_FROZEN, "cluster_r": R_FROZEN},
        "oracle": _pair(oracle_rows),
        "ligsite_grid": _pair(ligsite_rows),
        "residue_pocketness": _pair(residue_rows),
        "surface_oof_top3": _pair(surface3),
        "surface_oof_top5": _pair(surface5),
        "p2rank": _pair(p2rank_rows),
        "fpocket": _pair(fpocket_rows),
        "held_out_test_symbols": sorted(test_symbols),
        "tool_n_ok": {
            "p2rank": sum(1 for r in p2rank_rows if (r.get("n_pred") or 0) > 0),
            "fpocket": sum(1 for r in fpocket_rows if (r.get("n_pred") or 0) > 0),
        },
        "fpocket_note": "Train-set docker fpocket skipped after ~3 min/protein hangs. Test-set fpocket remains in l2_external_baselines.json.",
    }
    out = RESULTS / "l2_train_dca.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    summary = {k: payload[k] for k in ("oracle", "ligsite_grid", "residue_pocketness", "surface_oof_top3", "p2rank", "fpocket", "n_ligand_centroids_raw", "n_ligand_sites_dca")}
    print(json.dumps({"out": str(out), "summary": summary}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
