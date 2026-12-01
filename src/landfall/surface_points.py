"""Ligand-free solvent-accessible surface points for pocket localization."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from landfall.ligands import classify_comp, n_heavy_atoms
from landfall.pocket_geometry import _heavy_arrays, _SPHERE
from landfall.pockets import MAX_DRUGLIKE_HEAVY, pocket_center_hit, pocket_dca_hit, residue_overlap
from landfall.structure_features import CHARGE, HYDRO, POLAR, apply_rt, kabsch

AROMATIC = set("FYWH")
_RAYS = _SPHERE[np.linspace(0, len(_SPHERE) - 1, 14, endpoint=False).astype(int)]

POINT_FEATURES = [
    "n_heavy_6",
    "n_heavy_8",
    "n_heavy_10",
    "enclose",
    "ray_hit",
    "ray_mean",
    "ray_min",
    "dist_protein",
    "local_hydro",
    "local_arom",
    "local_polar",
    "local_charge",
    "nb5_enclose",
    "nb5_ray_hit",
    "plddt",
    "hydro",
    "ligsite",
    "pocketness",
]

STACK_FEATURES = POINT_FEATURES + ["res_oof_nearest", "res_oof_max8", "res_oof_mean8"]


def sample_sas_points(
    trace: list[dict[str, Any]],
    *,
    spacing: float = 1.8,
    n_sphere: int = 32,
) -> np.ndarray:
    """Unburied probe points on the SAS, voxel-downsampled. Ligand-free."""
    packed = _heavy_arrays(trace)
    if packed is None:
        return np.zeros((0, 3), dtype=np.float64)
    coords, radii, _res = packed
    sphere = _SPHERE if n_sphere >= len(_SPHERE) else _SPHERE[np.linspace(0, len(_SPHERE) - 1, n_sphere).astype(int)]
    inv = 1.0 / 4.6
    buckets: dict[tuple[int, int, int], list[int]] = {}
    keys = np.floor(coords * inv).astype(int)
    for i, key in enumerate(keys):
        buckets.setdefault((int(key[0]), int(key[1]), int(key[2])), []).append(i)
    kept: list[list[float]] = []
    for i in range(len(coords)):
        c = coords[i]
        ri = radii[i]
        ix, iy, iz = int(keys[i, 0]), int(keys[i, 1]), int(keys[i, 2])
        neigh: list[int] = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neigh.extend(buckets.get((ix + dx, iy + dy, iz + dz), ()))
        if not neigh:
            continue
        pts = c + sphere * ri
        sel = coords[neigh]
        rad2 = (radii[neigh] * radii[neigh])[:, None]
        d2 = np.sum((pts[None, :, :] - sel[:, None, :]) ** 2, axis=2)
        self_mask = np.array(neigh) == i
        d2[self_mask, :] = np.inf
        buried = np.any(d2 <= rad2, axis=0)
        for p in pts[~buried]:
            kept.append([float(p[0]), float(p[1]), float(p[2])])
    if not kept:
        return np.zeros((0, 3), dtype=np.float64)
    arr = np.asarray(kept, dtype=np.float64)
    bins = np.floor(arr / spacing).astype(int)
    seen: set[tuple[int, int, int]] = set()
    uniq: list[int] = []
    for i, key in enumerate(bins):
        t = (int(key[0]), int(key[1]), int(key[2]))
        if t in seen:
            continue
        seen.add(t)
        uniq.append(i)
    return arr[uniq]


def label_points(points: np.ndarray, ligand_xyz: np.ndarray, *, radius: float = 4.0) -> np.ndarray:
    """Positive if a surface point is within radius Å of any ligand heavy atom."""
    y = np.zeros(len(points), dtype=np.int32)
    if len(points) == 0 or len(ligand_xyz) == 0:
        return y
    r2 = radius * radius
    inv = 1.0 / radius
    buckets: dict[tuple[int, int, int], list[int]] = {}
    keys = np.floor(ligand_xyz * inv).astype(int)
    for i, key in enumerate(keys):
        buckets.setdefault((int(key[0]), int(key[1]), int(key[2])), []).append(i)
    for i, p in enumerate(points):
        ix, iy, iz = (int(math.floor(p[0] * inv)), int(math.floor(p[1] * inv)), int(math.floor(p[2] * inv)))
        hit = False
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    idxs = buckets.get((ix + dx, iy + dy, iz + dz))
                    if not idxs:
                        continue
                    d2 = np.sum((ligand_xyz[idxs] - p) ** 2, axis=1)
                    if np.any(d2 <= r2):
                        hit = True
                        break
                if hit:
                    break
            if hit:
                break
        if hit:
            y[i] = 1
    return y


def _hash_coords(coords: np.ndarray, cell: float) -> dict[tuple[int, int, int], list[int]]:
    buckets: dict[tuple[int, int, int], list[int]] = {}
    if len(coords) == 0:
        return buckets
    keys = np.floor(coords / cell).astype(int)
    for i, key in enumerate(keys):
        buckets.setdefault((int(key[0]), int(key[1]), int(key[2])), []).append(i)
    return buckets


def _nearby_idxs(
    p: np.ndarray,
    coords: np.ndarray,
    buckets: dict[tuple[int, int, int], list[int]],
    *,
    cell: float,
    radius: float,
) -> np.ndarray:
    if len(coords) == 0:
        return np.zeros(0, dtype=int)
    reach = int(math.ceil(radius / cell))
    ix, iy, iz = (int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell)), int(math.floor(p[2] / cell)))
    idxs: list[int] = []
    for dx in range(-reach, reach + 1):
        for dy in range(-reach, reach + 1):
            for dz in range(-reach, reach + 1):
                idxs.extend(buckets.get((ix + dx, iy + dy, iz + dz), ()))
    if not idxs:
        return np.zeros(0, dtype=int)
    sel = np.asarray(idxs, dtype=int)
    d2 = np.sum((coords[sel] - p) ** 2, axis=1)
    return sel[d2 <= radius * radius]


def attach_residue_oof_features(
    point_rows: list[dict[str, Any]],
    traces: dict[str, list[dict[str, Any]]],
    scores_by_symbol: dict[str, dict[int, float]],
    *,
    radius: float = 8.0,
) -> None:
    """Add nested residue-OOF scores to surface points. Ligand-free at inference."""
    from sklearn.neighbors import NearestNeighbors

    by_sym: dict[str, list[dict[str, Any]]] = {}
    for row in point_rows:
        by_sym.setdefault(str(row.get("symbol") or ""), []).append(row)
    for symbol, group in by_sym.items():
        tr = traces.get(symbol) or []
        scores = scores_by_symbol.get(symbol) or {}
        if not tr or not group:
            for row in group:
                row["res_oof_nearest"] = float("nan")
                row["res_oof_max8"] = float("nan")
                row["res_oof_mean8"] = float("nan")
            continue
        ca = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in tr], dtype=np.float64)
        sc = np.asarray([float(scores.get(int(a["pos"]), np.nan)) for a in tr], dtype=np.float64)
        nn = NearestNeighbors(algorithm="kd_tree", metric="euclidean")
        nn.fit(ca)
        pts = np.asarray([[float(r["x"]), float(r["y"]), float(r["z"])] for r in group], dtype=np.float64)
        _, j_near = nn.kneighbors(pts, n_neighbors=1)
        _, neigh = nn.radius_neighbors(pts, radius=radius, return_distance=True)
        for i, row in enumerate(group):
            j = int(j_near[i, 0])
            row["res_oof_nearest"] = float(sc[j]) if np.isfinite(sc[j]) else float("nan")
            idxs = neigh[i]
            vals = sc[idxs] if idxs.size else sc[0:0]
            vals = vals[np.isfinite(vals)]
            row["res_oof_max8"] = float(np.max(vals)) if vals.size else float("nan")
            row["res_oof_mean8"] = float(np.mean(vals)) if vals.size else float("nan")


def min_dists_to_xyz(points: np.ndarray, ref: np.ndarray) -> np.ndarray:
    out = np.full(len(points), np.nan, dtype=np.float64)
    if len(points) == 0 or len(ref) == 0:
        return out
    buckets = _hash_coords(ref, 4.0)
    for i, p in enumerate(points):
        idxs = _nearby_idxs(p, ref, buckets, cell=4.0, radius=12.0)
        if idxs.size:
            out[i] = float(np.sqrt(np.min(np.sum((ref[idxs] - p) ** 2, axis=1))))
            continue
        out[i] = float(np.sqrt(np.min(np.sum((ref - p) ** 2, axis=1))))
    return out


def _occupancy(coords: np.ndarray, cell: float = 1.6) -> set[tuple[int, int, int]]:
    occ: set[tuple[int, int, int]] = set()
    if len(coords) == 0:
        return occ
    keys = np.floor(coords / cell).astype(int)
    for key in keys:
        ix, iy, iz = int(key[0]), int(key[1]), int(key[2])
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    occ.add((ix + dx, iy + dy, iz + dz))
    return occ


def attach_point_features(points: np.ndarray, trace: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Ligand-free features at the surface point, not copies of the nearest CA only."""
    rows: list[dict[str, Any]] = []
    if len(points) == 0 or not trace:
        return rows
    packed = _heavy_arrays(trace)
    if packed is None:
        return rows
    coords, _radii, _res_of = packed
    ca = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in trace], dtype=np.float64)
    from sklearn.neighbors import NearestNeighbors

    nn_h = NearestNeighbors(algorithm="kd_tree", metric="euclidean")
    nn_h.fit(coords)
    dist_p, _ = nn_h.kneighbors(points, n_neighbors=1)
    dist_p = dist_p[:, 0]
    d10_list, _idx10 = nn_h.radius_neighbors(points, radius=10.0, return_distance=True)
    nn_ca = NearestNeighbors(algorithm="kd_tree", metric="euclidean")
    nn_ca.fit(ca)
    dist_ca, j_ca = nn_ca.kneighbors(points, n_neighbors=1)
    dist_ca = dist_ca[:, 0]
    j_ca = j_ca[:, 0]
    _, ca_near = nn_ca.radius_neighbors(points, radius=8.0, return_distance=True)
    occ = _occupancy(coords, cell=1.6)
    rays = _RAYS
    steps = np.linspace(1.6, 8.0, 5)
    inv = 1.0 / 1.6
    for i, p in enumerate(points):
        d10 = d10_list[i]
        if len(d10):
            n6 = float(np.sum(d10 <= 6.0))
            n8 = float(np.sum(d10 <= 8.0))
            n10 = float(len(d10))
            dp = float(dist_p[i])
        else:
            n6 = n8 = n10 = 0.0
            dp = 12.0
        enclose = float(n8 / n10) if n10 else 0.0
        hit = 0
        lengths: list[float] = []
        for ray in rays:
            travelled = 8.0
            blocked = False
            for t in steps:
                q = p + ray * float(t)
                key = (int(math.floor(q[0] * inv)), int(math.floor(q[1] * inv)), int(math.floor(q[2] * inv)))
                if key in occ:
                    travelled = float(t)
                    blocked = True
                    break
            if blocked:
                hit += 1
            lengths.append(travelled)
        ray_hit = hit / len(rays)
        hydros: list[float] = []
        aroms: list[float] = []
        polars: list[float] = []
        charges: list[float] = []
        for j in ca_near[i]:
            aa = str(trace[int(j)].get("aa") or "X")
            hydros.append(float(HYDRO.get(aa, 0.0)))
            aroms.append(1.0 if aa in AROMATIC else 0.0)
            polars.append(1.0 if aa in POLAR else 0.0)
            charges.append(float(CHARGE.get(aa, 0.0)))
        atom = trace[int(j_ca[i])]
        row = {
            "x": float(p[0]),
            "y": float(p[1]),
            "z": float(p[2]),
            "nearest_pos": int(atom["pos"]),
            "n_heavy_6": n6,
            "n_heavy_8": n8,
            "n_heavy_10": n10,
            "enclose": enclose,
            "ray_hit": float(ray_hit),
            "ray_mean": float(sum(lengths) / len(lengths)),
            "ray_min": float(min(lengths)),
            "dist_protein": dp,
            "local_hydro": float(sum(hydros) / len(hydros)) if hydros else float(HYDRO.get(str(atom.get("aa") or "X"), 0.0)),
            "local_arom": float(sum(aroms) / len(aroms)) if aroms else 0.0,
            "local_polar": float(sum(polars) / len(polars)) if polars else 0.0,
            "local_charge": float(sum(charges) / len(charges)) if charges else float(atom.get("charge") or 0.0),
            "nb5_enclose": enclose,
            "nb5_ray_hit": float(ray_hit),
            "plddt": float(atom.get("plddt") or 0.0),
            "hydro": float(atom.get("hydro") or HYDRO.get(str(atom.get("aa") or "X"), 0.0)),
            "ligsite": float(atom.get("ligsite") or 0.0),
            "pocketness": float(atom.get("pocketness") or 0.0),
            "dist_ca": float(dist_ca[i]),
        }
        rows.append(row)
    if len(rows) >= 2:
        pts = np.asarray([[r["x"], r["y"], r["z"]] for r in rows], dtype=np.float64)
        nn_p = NearestNeighbors(algorithm="kd_tree", metric="euclidean")
        nn_p.fit(pts)
        _, nb = nn_p.radius_neighbors(pts, radius=5.0, return_distance=True)
        for i, row in enumerate(rows):
            idxs = nb[i]
            idxs = idxs[idxs != i]
            if idxs.size == 0:
                continue
            row["nb5_enclose"] = float(np.mean([rows[int(j)]["enclose"] for j in idxs]))
            row["nb5_ray_hit"] = float(np.mean([rows[int(j)]["ray_hit"] for j in idxs]))
    return rows


def nms_cluster_pockets(
    points: np.ndarray,
    scores: np.ndarray,
    trace: list[dict[str, Any]],
    *,
    threshold: float,
    cluster_r: float = 6.0,
    top_n: int = 5,
    topk: int = 8,
    source: str = "surface",
) -> list[dict[str, Any]]:
    """Non-max suppression then score pockets by the sum of their top-k point scores."""
    if len(points) == 0:
        return []
    order = np.argsort(-scores)
    r2 = cluster_r * cluster_r
    suppressed = np.zeros(len(points), dtype=bool)
    seeds: list[int] = []
    for i in order:
        if scores[i] < threshold:
            break
        if suppressed[i]:
            continue
        seeds.append(int(i))
        d2 = np.sum((points - points[i]) ** 2, axis=1)
        suppressed |= d2 <= r2
        if len(seeds) >= max(top_n * 4, 8):
            break
    if not seeds:
        seeds = [int(order[0])]
    ca = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in trace], dtype=np.float64) if trace else np.zeros((0, 3))
    pockets: list[dict[str, Any]] = []
    for seed in seeds:
        d2 = np.sum((points - points[seed]) ** 2, axis=1)
        members = (d2 <= r2) & (scores >= min(threshold, float(scores[seed]) * 0.4))
        if not np.any(members):
            members = np.zeros(len(points), dtype=bool)
            members[seed] = True
        xyz = points[members]
        sc = scores[members]
        w = np.maximum(sc, 1e-6)
        c = (xyz * w[:, None]).sum(axis=0) / float(w.sum())
        ranked = np.sort(sc)[::-1]
        pocket_score = float(ranked[: min(topk, ranked.size)].sum())
        residues = []
        if len(ca):
            near = np.sum((ca - c) ** 2, axis=1) <= 36.0
            for atom, keep in zip(trace, near):
                if keep:
                    residues.append({"uniprot_pos": int(atom["pos"]), "comp": atom.get("aa")})
        pockets.append(
            {
                "source": source,
                "id": f"{source}_{len(pockets) + 1}",
                "score": pocket_score,
                "probability": float(scores[seed]),
                "n_residues": len(residues),
                "residues": residues[:80],
                "center": {"x": round(float(c[0]), 3), "y": round(float(c[1]), 3), "z": round(float(c[2]), 3)},
            }
        )
    pockets.sort(key=lambda r: -(r["score"] or 0.0))
    for i, pocket in enumerate(pockets, start=1):
        pocket["id"] = f"{source}_{i}"
    return pockets[:top_n]


def cluster_scored_points(
    points: np.ndarray,
    scores: np.ndarray,
    trace: list[dict[str, Any]],
    *,
    threshold: float,
    cluster_r: float = 6.0,
    top_n: int = 3,
    min_points: int = 6,
    source: str = "surface",
) -> list[dict[str, Any]]:
    if len(points) == 0:
        return []
    mask = scores >= threshold
    if int(mask.sum()) < min_points:
        order_all = np.argsort(-scores)
        mask = np.zeros(len(points), dtype=bool)
        mask[order_all[: min(max(min_points, 1), len(points))]] = True
        mask = mask & (scores >= max(float(scores.max()) * 0.5, threshold * 0.5)) if float(scores.max()) > 0 else mask
    if not np.any(mask):
        return []
    pts = points[mask]
    sc = scores[mask]
    order = np.argsort(-sc)
    used = np.zeros(len(pts), dtype=bool)
    r2 = cluster_r * cluster_r
    ca = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in trace], dtype=np.float64) if trace else np.zeros((0, 3))
    pockets: list[dict[str, Any]] = []
    for i in order:
        if used[i]:
            continue
        d2 = np.sum((pts - pts[i]) ** 2, axis=1)
        members = (d2 <= r2) & (~used)
        used[members] = True
        xyz = pts[members]
        w = np.maximum(sc[members], 1e-6)
        c = (xyz * w[:, None]).sum(axis=0) / float(w.sum())
        residues = []
        if len(ca):
            near = np.sum((ca - c) ** 2, axis=1) <= 36.0
            for atom, keep in zip(trace, near):
                if keep:
                    residues.append({"uniprot_pos": int(atom["pos"]), "comp": atom.get("aa")})
        pockets.append(
            {
                "source": source,
                "id": f"{source}_{len(pockets) + 1}",
                "score": float(sc[i]),
                "probability": float(sc[i]),
                "n_residues": len(residues),
                "residues": residues[:80],
                "center": {"x": round(float(c[0]), 3), "y": round(float(c[1]), 3), "z": round(float(c[2]), 3)},
            }
        )
        if len(pockets) >= top_n:
            break
    return pockets


def _is_hydrogen_atom(atom: Any) -> bool:
    el = (getattr(atom, "element", None) or "").strip().upper()
    if el in {"H", "D", "T"}:
        return True
    name = str(getattr(atom, "atom_id", "") or "").strip().upper()
    return (not el) and bool(name) and name[0] == "H"


def druglike_ligand_heavies(atoms: list[Any]) -> list[dict[str, Any]]:
    from collections import defaultdict

    groups: dict[tuple[str, str], list[Any]] = defaultdict(list)
    for atom in atoms:
        if getattr(atom, "group", None) != "HETATM":
            continue
        groups[(str(atom.comp), str(atom.asym))].append(atom)
    out: list[dict[str, Any]] = []
    for (comp, asym), lig in sorted(groups.items()):
        n_heavy = n_heavy_atoms(lig)
        kind = classify_comp(comp, n_heavy=n_heavy)
        if kind in {"ignore", "sugar", "metal"}:
            continue
        if n_heavy > MAX_DRUGLIKE_HEAVY:
            continue
        xyz = np.asarray([[a.x, a.y, a.z] for a in lig if not _is_hydrogen_atom(a)], dtype=np.float64)
        if len(xyz) == 0:
            continue
        out.append(
            {
                "comp_id": comp,
                "asym_id": asym,
                "kind": "cofactor" if kind == "cofactor" else "ligand",
                "xyz": xyz,
            }
        )
    return out


def map_ligand_heavies_af(atoms: list[Any], accession: str, af_trace: list[dict[str, Any]]) -> dict[str, Any]:
    """Kabsch-map experimental ligand heavies onto the AlphaFold model."""
    p_pts: list[list[float]] = []
    q_pts: list[list[float]] = []
    af_by = {int(t["pos"]): t for t in af_trace}
    for atom in atoms:
        if getattr(atom, "group", None) != "ATOM" or str(getattr(atom, "atom_id", "")).strip() != "CA":
            continue
        if atom.sifts_num is None:
            continue
        if atom.sifts_acc and accession not in str(atom.sifts_acc):
            continue
        af = af_by.get(int(atom.sifts_num))
        if af is None:
            continue
        p_pts.append([atom.x, atom.y, atom.z])
        q_pts.append([af["x"], af["y"], af["z"]])
    rt = kabsch(p_pts, q_pts)
    groups = druglike_ligand_heavies(atoms)
    mapped: list[list[float]] = []
    centers: list[dict[str, Any]] = []
    if rt is None:
        return {"n_ca": len(p_pts), "xyz": np.zeros((0, 3)), "centers": [], "n_ligands": 0}
    rot, trans = rt
    for group in groups:
        pts = []
        for xyz in group["xyz"]:
            rec = apply_rt(xyz, rot, trans)
            pts.append([rec["x"], rec["y"], rec["z"]])
        arr = np.asarray(pts, dtype=np.float64)
        mapped.extend(pts)
        c = arr.mean(axis=0)
        centers.append(
            {
                "x": float(c[0]),
                "y": float(c[1]),
                "z": float(c[2]),
                "kind": group["kind"],
                "comp_id": group["comp_id"],
            }
        )
    xyz = np.asarray(mapped, dtype=np.float64) if mapped else np.zeros((0, 3), dtype=np.float64)
    return {"n_ca": len(p_pts), "xyz": xyz, "centers": centers, "n_ligands": len(groups)}


def loc_summary(
    rows: list[dict[str, Any]],
    *,
    hit_key: str = "center_hit",
    protein_key: str = "protein_hit",
) -> dict[str, Any]:
    n = len(rows)
    n_hit = sum(int(r.get(protein_key) or 0) for r in rows)
    lig = 0
    hits = 0
    heavies = 0
    for r in rows:
        rec = r.get(hit_key) or r.get("center_hit") or r.get("center_hit_4A") or {}
        lig += int(rec.get("n_ligand_centers") or rec.get("n_ligand_sites") or 0)
        hits += int(rec.get("n_hit") or 0)
        heavies += int(rec.get("n_ligand_heavies") or 0)
    recalls = [
        float((r.get("overlap_top3") or {}).get("recall"))
        for r in rows
        if (r.get("overlap_top3") or {}).get("recall") is not None
    ]
    out = {
        "n_proteins": n,
        "n_proteins_with_center_hit": n_hit,
        "center_hit_proteins": None if n == 0 else n_hit / n,
        "n_ligand_centers": lig,
        "n_center_hits": hits,
        "center_hit_rate": None if lig == 0 else hits / lig,
        "median_top3_recall": None if not recalls else float(np.median(recalls)),
    }
    if heavies:
        out["n_ligand_heavies"] = heavies
    return out


def eval_pockets(
    pockets: list[dict[str, Any]],
    positives: set[int],
    centers: list[dict[str, Any]],
    *,
    radius: float = 4.0,
    top_n: int = 3,
    ligand_xyz: np.ndarray | None = None,
) -> dict[str, Any]:
    hit = pocket_center_hit(pockets, centers, radius=radius, top_n=top_n) if centers else {}
    dca = (
        pocket_dca_hit(pockets, ligand_xyz, radius=radius, top_n=top_n)
        if ligand_xyz is not None and len(ligand_xyz)
        else {}
    )
    overlap = residue_overlap(pockets, positives, top_n=top_n) if positives else {}
    rec = {
        "n_pred": len(pockets),
        "center_hit": hit,
        "dca_hit": dca,
        "overlap_top3": overlap,
        "protein_hit": int((hit.get("n_hit") or 0) > 0),
        "protein_hit_dca": int((dca.get("n_hit") or 0) > 0) if dca else 0,
    }
    if radius == 4.0:
        rec["center_hit_4A"] = hit
    return rec
