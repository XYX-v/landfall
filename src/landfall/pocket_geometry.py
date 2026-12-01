"""Ligand-free pocket geometry from heavy atoms: SASA, hemisphere rays, LIGSITE-like grid."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

PROBE = 1.4
VDW = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "SE": 1.90,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
}


def _element_of(atom_id: str, explicit: str | None = None) -> str:
    if explicit:
        el = explicit.strip().upper()
        if el and el != ".":
            return el
    name = (atom_id or "").strip().upper()
    if name.startswith("CL"):
        return "CL"
    if name.startswith("BR"):
        return "BR"
    if name[:1].isalpha():
        return name[:1]
    return "C"


def _sphere_points(n: int = 42) -> np.ndarray:
    pts = np.zeros((n, 3), dtype=np.float64)
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (2.0 * i) / max(n - 1, 1)
        r = math.sqrt(max(0.0, 1.0 - y * y))
        theta = phi * i
        pts[i, 0] = r * math.cos(theta)
        pts[i, 1] = y
        pts[i, 2] = r * math.sin(theta)
    return pts


_SPHERE = _sphere_points(42)


def _heavy_arrays(trace: list[dict[str, Any]]) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    coords: list[list[float]] = []
    radii: list[float] = []
    res_of: list[int] = []
    for atom in trace:
        pos = int(atom["pos"])
        heavy = atom.get("heavy") or []
        if heavy:
            for h in heavy:
                coords.append([float(h["x"]), float(h["y"]), float(h["z"])])
                el = _element_of(str(h.get("atom_id") or ""), h.get("element"))
                radii.append(VDW.get(el, 1.70) + PROBE)
                res_of.append(pos)
            continue
        if "x" not in atom:
            continue
        coords.append([float(atom["x"]), float(atom["y"]), float(atom["z"])])
        radii.append(VDW["C"] + PROBE)
        res_of.append(pos)
    if len(coords) < 8:
        return None
    return np.asarray(coords, dtype=np.float64), np.asarray(radii, dtype=np.float64), np.asarray(res_of, dtype=np.int32)


def residue_sasa(trace: list[dict[str, Any]]) -> dict[int, float]:
    packed = _heavy_arrays(trace)
    out: dict[int, float] = {int(a["pos"]): 0.0 for a in trace}
    if packed is None:
        return out
    coords, radii, res_of = packed
    n = len(coords)
    inv = 1.0 / 4.6
    buckets: dict[tuple[int, int, int], list[int]] = {}
    keys = np.floor(coords * inv).astype(int)
    for i, key in enumerate(keys):
        buckets.setdefault((int(key[0]), int(key[1]), int(key[2])), []).append(i)
    sphere = _SPHERE
    n_pts = len(sphere)
    for i in range(n):
        ix, iy, iz = int(keys[i, 0]), int(keys[i, 1]), int(keys[i, 2])
        neigh: list[int] = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neigh.extend(buckets.get((ix + dx, iy + dy, iz + dz), ()))
        if not neigh:
            continue
        c = coords[i]
        ri = radii[i]
        pts = c + sphere * ri
        buried = np.zeros(n_pts, dtype=bool)
        for j in neigh:
            if j == i:
                continue
            rj2 = radii[j] * radii[j]
            d2 = np.sum((pts - coords[j]) ** 2, axis=1)
            buried |= d2 <= rj2
        frac = float((~buried).sum()) / n_pts
        out[int(res_of[i])] = out.get(int(res_of[i]), 0.0) + 4.0 * math.pi * ri * ri * frac
    return out


def hemisphere_exposure(trace: list[dict[str, Any]], *, n_rays: int = 16, length: float = 8.0) -> dict[int, float]:
    packed = _heavy_arrays(trace)
    out: dict[int, float] = {int(a["pos"]): 0.5 for a in trace}
    if packed is None:
        return out
    coords, radii, _res = packed
    inv = 1.0 / 3.2
    buckets: dict[tuple[int, int, int], list[int]] = {}
    keys = np.floor(coords * inv).astype(int)
    for i, key in enumerate(keys):
        buckets.setdefault((int(key[0]), int(key[1]), int(key[2])), []).append(i)
    steps = np.linspace(1.8, length, 6)
    for atom in trace:
        ca = np.array([atom["x"], atom["y"], atom["z"]], dtype=np.float64)
        u = np.array([float(atom.get("cb_dx") or 0.0), float(atom.get("cb_dy") or 0.0), float(atom.get("cb_dz") or 0.0)])
        nrm = float(np.linalg.norm(u))
        if nrm < 0.2:
            u = np.array([1.0, 0.0, 0.0])
        else:
            u = u / nrm
        # orthonormal frame
        helper = np.array([0.0, 1.0, 0.0]) if abs(u[1]) < 0.9 else np.array([1.0, 0.0, 0.0])
        a = np.cross(u, helper)
        a = a / (np.linalg.norm(a) or 1.0)
        b = np.cross(u, a)
        escaped = 0
        for k in range(n_rays):
            ang = 2.0 * math.pi * k / n_rays
            tilt = 0.55
            d = u * math.cos(tilt) + (a * math.cos(ang) + b * math.sin(ang)) * math.sin(tilt)
            hit = False
            for t in steps:
                p = ca + d * t
                key = tuple(int(x) for x in np.floor(p * inv))
                idxs: list[int] = []
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            idxs.extend(buckets.get((key[0] + dx, key[1] + dy, key[2] + dz), ()))
                if not idxs:
                    continue
                sel = coords[idxs]
                if np.min(np.sum((sel - p) ** 2, axis=1) - (radii[idxs] * 0.55) ** 2) <= 0.0:
                    hit = True
                    break
            if not hit:
                escaped += 1
        out[int(atom["pos"])] = escaped / n_rays
    return out


def _ligsite_points(trace: list[dict[str, Any]], *, spacing: float = 2.0) -> tuple[np.ndarray, np.ndarray] | tuple[None, None]:
    """Solvent-grid burial points. High score = enclosed on several axes."""
    packed = _heavy_arrays(trace)
    if packed is None:
        return None, None
    coords, _radii, _res = packed
    mn = coords.min(axis=0) - 4.0
    mx = coords.max(axis=0) + 4.0
    nx, ny, nz = [max(4, int(math.ceil((mx[i] - mn[i]) / spacing)) + 1) for i in range(3)]
    if nx * ny * nz > 80_000:
        spacing = 2.6
        nx, ny, nz = [max(4, int(math.ceil((mx[i] - mn[i]) / spacing)) + 1) for i in range(3)]
    occ = np.zeros((nx, ny, nz), dtype=np.uint8)
    inv = 1.0 / spacing
    for x, y, z in coords:
        i = int((x - mn[0]) * inv)
        j = int((y - mn[1]) * inv)
        k = int((z - mn[2]) * inv)
        if 0 <= i < nx and 0 <= j < ny and 0 <= k < nz:
            occ[i, j, k] = 1
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    for dk in (-1, 0, 1):
                        ii, jj, kk = i + di, j + dj, k + dk
                        if 0 <= ii < nx and 0 <= jj < ny and 0 <= kk < nz:
                            if abs(di) + abs(dj) + abs(dk) <= 1:
                                occ[ii, jj, kk] = 1
    axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1))
    max_step = max(3, int(round(8.0 / spacing)))
    pocket_pts: list[list[float]] = []
    pocket_sc: list[float] = []
    for i in range(1, nx - 1):
        for j in range(1, ny - 1):
            for k in range(1, nz - 1):
                if occ[i, j, k]:
                    continue
                if not (
                    occ[i - 1, j, k]
                    or occ[i + 1, j, k]
                    or occ[i, j - 1, k]
                    or occ[i, j + 1, k]
                    or occ[i, j, k - 1]
                    or occ[i, j, k + 1]
                ):
                    continue
                score = 0
                for ax, ay, az in axes:
                    hit_pos = hit_neg = False
                    for s in range(1, max_step + 1):
                        ii, jj, kk = i + s * ax, j + s * ay, k + s * az
                        if not (0 <= ii < nx and 0 <= jj < ny and 0 <= kk < nz):
                            break
                        if occ[ii, jj, kk]:
                            hit_pos = True
                            break
                    for s in range(1, max_step + 1):
                        ii, jj, kk = i - s * ax, j - s * ay, k - s * az
                        if not (0 <= ii < nx and 0 <= jj < ny and 0 <= kk < nz):
                            break
                        if occ[ii, jj, kk]:
                            hit_neg = True
                            break
                    if hit_pos and hit_neg:
                        score += 1
                if score >= 2:
                    pocket_pts.append([mn[0] + i * spacing, mn[1] + j * spacing, mn[2] + k * spacing])
                    pocket_sc.append(float(score))
    if not pocket_pts:
        return None, None
    return np.asarray(pocket_pts, dtype=np.float64), np.asarray(pocket_sc, dtype=np.float64)


def ligsite_residue_scores(trace: list[dict[str, Any]], *, spacing: float = 2.0, radius: float = 4.0) -> dict[int, float]:
    """Grid burial (LIGSITE-like). High = solvent probe enclosed by protein on several axes."""
    out: dict[int, float] = {int(a["pos"]): 0.0 for a in trace}
    pts, sc = _ligsite_points(trace, spacing=spacing)
    if pts is None or sc is None:
        return out
    r2 = radius * radius
    for atom in trace:
        p = np.array([atom["x"], atom["y"], atom["z"]], dtype=np.float64)
        d2 = np.sum((pts - p) ** 2, axis=1)
        near = d2 <= r2
        if not np.any(near):
            continue
        out[int(atom["pos"])] = float(sc[near].max())
    return out


def ligsite_grid_pockets(
    trace: list[dict[str, Any]],
    *,
    spacing: float = 2.0,
    cluster_r: float = 6.0,
    min_score: float = 3.0,
    top_n: int = 3,
) -> list[dict[str, Any]]:
    """Pocket centers from clustered LIGSITE grid maxima. Not residue-score clustering."""
    pts, sc = _ligsite_points(trace, spacing=spacing)
    if pts is None or sc is None or len(pts) == 0:
        return []
    keep = sc >= min_score
    if not np.any(keep):
        keep = sc >= 2.0
    pts = pts[keep]
    sc = sc[keep]
    order = np.argsort(-sc)
    used = np.zeros(len(pts), dtype=bool)
    r2 = cluster_r * cluster_r
    res_r2 = 25.0
    ca = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in trace], dtype=np.float64)
    pockets: list[dict[str, Any]] = []
    for i in order:
        if used[i]:
            continue
        d2 = np.sum((pts - pts[i]) ** 2, axis=1)
        members = (d2 <= r2) & (~used)
        used[members] = True
        xyz = pts[members]
        w = sc[members]
        wsum = float(w.sum()) or 1.0
        c = (xyz * w[:, None]).sum(axis=0) / wsum
        residues = []
        if len(ca):
            near = np.min(np.sum((ca[:, None, :] - xyz[None, :, :]) ** 2, axis=2), axis=1) <= res_r2
            for atom, keep in zip(trace, near):
                if keep:
                    residues.append({"uniprot_pos": int(atom["pos"]), "comp": atom.get("aa")})
        pockets.append(
            {
                "source": "ligsite_grid",
                "id": f"ligsite_{len(pockets) + 1}",
                "score": float(sc[i]),
                "probability": float(min(sc[i] / 7.0, 1.0)),
                "n_residues": len(residues),
                "residues": residues[:80],
                "center": {"x": round(float(c[0]), 3), "y": round(float(c[1]), 3), "z": round(float(c[2]), 3)},
            }
        )
        if len(pockets) >= top_n:
            break
    return pockets


def add_neighborhood_features(trace: list[dict[str, Any]], *, radius: float = 8.0) -> list[dict[str, Any]]:
    """3D neighborhood aggregates. Ligand-free. Complements sequence-window features."""
    if len(trace) < 4:
        for atom in trace:
            atom.setdefault("nb8_sasa", atom.get("sasa") or 0.0)
            atom.setdefault("nb8_ligsite_max", atom.get("ligsite") or 0.0)
            atom.setdefault("nb8_hydro", atom.get("hydro") or 0.0)
            atom.setdefault("nb8_arom", 0.0)
            atom.setdefault("nb8_n", 0.0)
        return trace
    xyz = np.asarray([[float(a["x"]), float(a["y"]), float(a["z"])] for a in trace], dtype=np.float64)
    r2 = radius * radius
    aromatic = set("FYWH")
    for i, atom in enumerate(trace):
        d2 = np.sum((xyz - xyz[i]) ** 2, axis=1)
        idxs = np.where((d2 <= r2) & (d2 > 1e-8))[0]
        if idxs.size == 0:
            atom["nb8_sasa"] = float(atom.get("sasa") or 0.0)
            atom["nb8_ligsite_max"] = float(atom.get("ligsite") or 0.0)
            atom["nb8_hydro"] = float(atom.get("hydro") or 0.0)
            atom["nb8_arom"] = 1.0 if (atom.get("aa") or "") in aromatic else 0.0
            atom["nb8_n"] = 0.0
            continue
        sasa = [float(trace[int(j)].get("sasa") or 0.0) for j in idxs]
        lig = [float(trace[int(j)].get("ligsite") or 0.0) for j in idxs]
        hydro = [float(trace[int(j)].get("hydro") or 0.0) for j in idxs]
        aas = [str(trace[int(j)].get("aa") or "X") for j in idxs]
        atom["nb8_sasa"] = float(sum(sasa) / len(sasa))
        atom["nb8_ligsite_max"] = float(max(lig))
        atom["nb8_hydro"] = float(sum(hydro) / len(hydro))
        atom["nb8_arom"] = float(sum(1 for aa in aas if aa in aromatic) / len(aas))
        atom["nb8_n"] = float(len(idxs))
    return trace


def add_pocket_features(trace: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Attach ligand-free pocket features. Safe on CA-only traces (weaker)."""
    from landfall.structure_features import zscore_atoms

    if not trace:
        return trace
    has_heavy = any(a.get("heavy") for a in trace)
    sasa = residue_sasa(trace)
    lig = ligsite_residue_scores(trace)
    hemi = hemisphere_exposure(trace)
    by_pos = {int(a["pos"]): a for a in trace}
    for atom in trace:
        pos = int(atom["pos"])
        atom["sasa"] = float(sasa.get(pos, 0.0))
        atom["ligsite"] = float(lig.get(pos, 0.0))
        atom["hemisphere"] = float(hemi.get(pos, 0.5))
        atom["sasa_missing"] = 0.0 if has_heavy else 1.0
        sasa_n = min(atom["sasa"] / 180.0, 1.5)
        atom["pocketness"] = atom["ligsite"] * (0.25 + 0.75 * math.sqrt(max(sasa_n, 0.0)))
    for atom in trace:
        pos = int(atom["pos"])
        vals = []
        for off in range(-3, 4):
            other = by_pos.get(pos + off)
            if other is not None and other.get("ligsite") is not None:
                vals.append(float(other["ligsite"]))
        atom["win_ligsite"] = (sum(vals) / len(vals)) if vals else atom["ligsite"]
    add_neighborhood_features(trace, radius=8.0)
    zscore_atoms(
        trace,
        ["sasa", "ligsite", "hemisphere", "pocketness", "win_ligsite", "nb8_sasa", "nb8_ligsite_max", "nb8_hydro", "nb8_arom", "nb8_n"],
    )
    return trace
