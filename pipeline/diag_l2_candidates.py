"""Train-only candidate-recall and distance baselines. No new model. Test set unused."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.pockets import nms_pocket_list, pocket_dca_hit  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.surface_points import (  # noqa: E402
    attach_point_features,
    label_points,
    min_dists_to_xyz,
    nms_cluster_pockets,
    sample_sas_points,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.run_l2_surface import _cache_path, _frozen_split, _map_ligands  # noqa: E402

NS = (3, 5, 10, 15)
P2RANK_DCA_PROTEIN_HITS = 63
P2RANK_N = 116


def _med(xs: list[float]) -> float | None:
    clean = [float(v) for v in xs if v is not None and np.isfinite(v)]
    if not clean:
        return None
    return float(np.median(clean))


def _points_as_pockets(xyz: np.ndarray, scores: np.ndarray, *, top_n: int, source: str) -> list[dict[str, Any]]:
    if len(xyz) == 0:
        return []
    order = np.argsort(-scores)
    out: list[dict[str, Any]] = []
    for i in order[:top_n]:
        out.append(
            {
                "source": source,
                "score": float(scores[i]),
                "center": {"x": float(xyz[i, 0]), "y": float(xyz[i, 1]), "z": float(xyz[i, 2])},
            }
        )
    return out


def _center_min_dist(pockets: list[dict[str, Any]], lig: np.ndarray, *, top_n: int = 1) -> float:
    if not pockets or lig is None or len(lig) == 0:
        return float("nan")
    best = float("inf")
    for pocket in pockets[:top_n]:
        c = pocket.get("center") or {}
        pc = np.asarray([float(c.get("x") or 0.0), float(c.get("y") or 0.0), float(c.get("z") or 0.0)])
        d = float(np.sqrt(np.min(np.sum((lig - pc) ** 2, axis=1))))
        if d < best:
            best = d
    return best


def _recall_row(pockets: list[dict[str, Any]], lig: np.ndarray) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for n in NS:
        rec = pocket_dca_hit(pockets, lig, radius=4.0, top_n=n) if len(lig) else {}
        out[str(n)] = {
            "protein_hit": int((rec.get("n_hit") or 0) > 0),
            "n_hit_sites": int(rec.get("n_hit") or 0),
            "n_sites": int(rec.get("n_ligand_sites") or 0),
            "n_pred": min(n, len(pockets)),
        }
    return out


def _sum_recall(rows: list[dict[str, Any]], key: str) -> dict[str, Any]:
    n_prot = len(rows)
    out: dict[str, Any] = {}
    for n in NS:
        hits = sum(int((r.get(key) or {}).get(str(n), {}).get("protein_hit") or 0) for r in rows)
        out[str(n)] = {
            "n_proteins": n_prot,
            "n_proteins_with_center_hit": hits,
            "center_hit_proteins": None if n_prot == 0 else hits / n_prot,
        }
    return out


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
    rng = np.random.default_rng(20261119)
    per: list[dict[str, Any]] = []
    d_all: list[float] = []
    d_rand10: list[float] = []
    d_geom10: list[float] = []
    d_pos: list[float] = []
    d_top1_ligsite: list[float] = []
    d_top1_geom: list[float] = []
    d_top1_union: list[float] = []
    d_top1_random: list[float] = []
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
        lig = _map_ligands(gene, tr, cache)
        xyz_lig = lig["xyz"]
        if xyz_lig is None or len(xyz_lig) == 0:
            print("    skip no ligand heavies", flush=True)
            continue
        points = sample_sas_points(tr, spacing=2.0)
        if len(points) == 0:
            continue
        feats = attach_point_features(points, tr)
        geom_score = np.asarray(
            [0.5 * float(r.get("ray_hit") or 0.0) + 0.5 * float(r.get("enclose") or 0.0) for r in feats],
            dtype=np.float64,
        )
        dmin = min_dists_to_xyz(points, xyz_lig)
        finite = dmin[np.isfinite(dmin)]
        if finite.size:
            d_all.append(float(np.median(finite)))
        top = geom_score >= (np.quantile(geom_score, 0.9) if len(geom_score) >= 20 else np.mean(geom_score))
        if np.any(top):
            vals = dmin[top]
            vals = vals[np.isfinite(vals)]
            if vals.size:
                d_geom10.append(float(np.median(vals)))
        n_rand = max(int(0.1 * len(points)), 1)
        idx = rng.choice(len(points), size=min(n_rand, len(points)), replace=False)
        vals = dmin[idx]
        vals = vals[np.isfinite(vals)]
        if vals.size:
            d_rand10.append(float(np.median(vals)))
        y = label_points(points, xyz_lig)
        if int(y.sum()):
            vals = dmin[y == 1]
            vals = vals[np.isfinite(vals)]
            if vals.size:
                d_pos.append(float(np.median(vals)))
        ligsite = ligsite_grid_pockets(tr, top_n=15)
        thresh = float(np.quantile(geom_score, 0.5)) if len(geom_score) >= 20 else 0.0
        geom = nms_cluster_pockets(points, geom_score, tr, threshold=thresh, cluster_r=5.0, top_n=15, source="geom")
        union = nms_pocket_list(list(ligsite) + list(geom), cluster_r=4.0, top_n=15)
        rand_scores = rng.random(len(points))
        random_pockets = nms_cluster_pockets(points, rand_scores, tr, threshold=0.0, cluster_r=5.0, top_n=15, source="random")
        rec = {
            "symbol": symbol,
            "n_points": int(len(points)),
            "n_ligand_heavies": int(len(xyz_lig)),
            "ligsite": _recall_row(ligsite, xyz_lig),
            "geom": _recall_row(geom, xyz_lig),
            "union": _recall_row(union, xyz_lig),
            "random": _recall_row(random_pockets, xyz_lig),
        }
        per.append(rec)
        d_top1_ligsite.append(_center_min_dist(ligsite, xyz_lig, top_n=1))
        d_top1_geom.append(_center_min_dist(geom, xyz_lig, top_n=1))
        d_top1_union.append(_center_min_dist(union, xyz_lig, top_n=1))
        d_top1_random.append(_center_min_dist(random_pockets, xyz_lig, top_n=1))
        print(
            f"    pts={len(points)} ligsite10={rec['ligsite']['10']['protein_hit']} "
            f"geom10={rec['geom']['10']['protein_hit']} union10={rec['union']['10']['protein_hit']}",
            flush=True,
        )
    cache_path.write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")
    recall = {
        "ligsite": _sum_recall(per, "ligsite"),
        "geom": _sum_recall(per, "geom"),
        "union": _sum_recall(per, "union"),
        "random": _sum_recall(per, "random"),
    }
    union10 = (recall["union"].get("10") or {}).get("n_proteins_with_center_hit") or 0
    n_prot = (recall["union"].get("10") or {}).get("n_proteins") or 0
    gate_pass = bool(n_prot and union10 > P2RANK_DCA_PROTEIN_HITS)
    distances = {
        "median_all_sas_to_ligand": _med(d_all),
        "median_random10_sas_to_ligand": _med(d_rand10),
        "median_geom_top10_sas_to_ligand": _med(d_geom10),
        "median_pos_sas_to_ligand": _med(d_pos),
        "median_top1_ligsite_to_ligand": _med(d_top1_ligsite),
        "median_top1_geom_to_ligand": _med(d_top1_geom),
        "median_top1_union_to_ligand": _med(d_top1_union),
        "median_top1_random_to_ligand": _med(d_top1_random),
        "n_proteins": len(per),
    }
    payload = {
        "retrieved_at": utc_now(),
        "note": (
            "Train-only ligand-free candidate diagnosis. No new model. "
            "Candidates = LIGSITE grid (top 15) and NMS of (ray_hit+enclose)/2. "
            "DCA = pocket center within 4 Å of any mapped ligand heavy. "
            "Gate: union recall@10 protein-hit must exceed P2Rank 63/116. Test unused."
        ),
        "n_train_proteins": len(per),
        "distances": distances,
        "candidate_recall": recall,
        "gate": {
            "metric": "union_dca_protein_hit_at_N=10",
            "n_hit": union10,
            "n_proteins": n_prot,
            "p2rank_dca_protein_hit_top3": f"{P2RANK_DCA_PROTEIN_HITS}/{P2RANK_N}",
            "pass": gate_pass,
            "next": "pocket-level ranker" if gate_pass else "stop pocket localization; report residue ranking vs external pocket tools",
        },
        "held_out_test_symbols": sorted(test_symbols),
    }
    out = RESULTS / "l2_candidate_diag.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"out": str(out), "distances": distances, "recall": recall, "gate": payload["gate"]}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
