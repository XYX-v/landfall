"""L2 v4 pocket localization helpers. Ligand labels are for train-fold targets only; never fill missing with 0."""

from __future__ import annotations

import math
from typing import Any, Iterable

import numpy as np

from landfall.pockets import pocket_center_hit

HIT_RADIUS = 4.0
CLUSTER_LINK_R = 6.0
TOP_FRAC = 0.1
CENTER_MODE = "mean"
KDE_BANDWIDTHS = (6.0, 8.0, 10.0)
PROXIMITY_R = 8.0
BOOT_SEED = 20261201
N_BOOT = 200
DELTA_MIN = 0.05

CLUSTER_FEATURE_NAMES = [
    "score_sum",
    "score_mean",
    "score_max",
    "n_residues",
    "rg",
    "max_span",
    "sphericity",
    "sasa_mean",
    "burial_mean",
    "pocketness_mean",
    "score_sum_missing",
    "score_mean_missing",
    "score_max_missing",
    "rg_missing",
    "max_span_missing",
    "sphericity_missing",
    "sasa_mean_missing",
    "burial_mean_missing",
    "pocketness_mean_missing",
]


def _finite(value: Any) -> float | None:
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def _center_xyz(center: dict[str, Any] | None) -> tuple[float, float, float] | None:
    if not center:
        return None
    try:
        return (float(center["x"]), float(center["y"]), float(center["z"]))
    except (TypeError, ValueError, KeyError):
        return None


def dist3(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return float(math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2))


def nearest_ligand_dist(xyz: tuple[float, float, float], centers: Iterable[dict[str, Any]]) -> float | None:
    best = None
    for c in centers:
        other = _center_xyz(c)
        if other is None:
            continue
        d = dist3(xyz, other)
        if best is None or d < best:
            best = d
    return best


def min_pocket_ligand_dist(pockets: list[dict[str, Any]], centers: list[dict[str, Any]], *, top_n: int | None = None) -> float | None:
    used = pockets if top_n is None else pockets[:top_n]
    best = None
    for pocket in used:
        xyz = _center_xyz(pocket.get("center"))
        if xyz is None:
            continue
        d = nearest_ligand_dist(xyz, centers)
        if d is None:
            continue
        if best is None or d < best:
            best = d
    return best


def protein_hit(pockets: list[dict[str, Any]], centers: list[dict[str, Any]], *, top_n: int, radius: float = HIT_RADIUS) -> int:
    if not centers:
        return 0
    rec = pocket_center_hit(pockets, centers, radius=radius, top_n=top_n)
    return int((rec.get("n_hit") or 0) > 0)


def hits_at_k(
    pockets: list[dict[str, Any]],
    centers: list[dict[str, Any]],
    *,
    ks: tuple[int, ...] = (1, 3, 5),
    radius: float = HIT_RADIUS,
) -> dict[int, dict[str, Any]]:
    out: dict[int, dict[str, Any]] = {}
    for k in ks:
        out[int(k)] = pocket_center_hit(pockets, centers, radius=radius, top_n=int(k)) if centers else {}
    if pockets and centers:
        out[-1] = pocket_center_hit(pockets, centers, radius=radius, top_n=len(pockets))
    return out


def paired_hit_delta_ci(
    base_hits: Iterable[Any],
    new_hits: Iterable[Any],
    *,
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
    delta_min: float = DELTA_MIN,
) -> dict[str, Any]:
    """Protein-level paired bootstrap of hit-rate(new) - hit-rate(base)."""
    a = np.asarray(list(base_hits), dtype=float)
    b = np.asarray(list(new_hits), dtype=float)
    if a.size != b.size:
        raise ValueError("base_hits and new_hits must be aligned")
    n = int(a.size)
    delta = None if n == 0 else float(b.mean() - a.mean())
    rng = np.random.default_rng(seed)
    diffs: list[float] = []
    if n >= 8 and delta is not None:
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            diffs.append(float(b[idx].mean() - a[idx].mean()))
    ci = None
    if len(diffs) >= 20:
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        ci = [float(lo), float(hi)]
    passed = bool(delta is not None and delta >= delta_min and ci is not None and ci[0] > 0)
    return {
        "n": n,
        "metric": "protein_center_hit_top3",
        "base": None if n == 0 else float(a.mean()),
        "new": None if n == 0 else float(b.mean()),
        "base_n_hit": int(a.sum()) if n else 0,
        "new_n_hit": int(b.sum()) if n else 0,
        "delta": delta,
        "delta_ci": ci,
        "n_boot": n_boot if diffs else 0,
        "delta_min": delta_min,
        "passed": passed,
    }


def _trace_xyz(trace: list[dict[str, Any]]) -> dict[int, tuple[float, float, float]]:
    out: dict[int, tuple[float, float, float]] = {}
    for atom in trace:
        try:
            pos = int(atom["pos"])
            xyz = (float(atom["x"]), float(atom["y"]), float(atom["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        out[pos] = xyz
    return out


def oracle_pockets_from_positives(
    trace: list[dict[str, Any]],
    positives: Iterable[int],
    *,
    center_mode: str = CENTER_MODE,
) -> list[dict[str, Any]]:
    """Cluster true contact residues with the same 6 Å CA linking as cluster_pockets."""
    from pipeline.train_l2 import cluster_pockets

    pos_set = {int(p) for p in positives}
    by_pos = _trace_xyz(trace)
    scores = {p: 1.0 for p in pos_set if p in by_pos}
    if not scores:
        return []
    pockets = cluster_pockets(trace, scores, threshold=1.0, center_mode=center_mode)
    pockets.sort(key=lambda p: (-int(p.get("n_residues") or 0), p.get("id") or ""))
    return pockets


def single_mean_pocket(trace: list[dict[str, Any]], positives: Iterable[int]) -> list[dict[str, Any]]:
    by_pos = _trace_xyz(trace)
    pts = [by_pos[int(p)] for p in positives if int(p) in by_pos]
    if not pts:
        return []
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    zs = [p[2] for p in pts]
    n = float(len(pts))
    center = {"x": round(sum(xs) / n, 3), "y": round(sum(ys) / n, 3), "z": round(sum(zs) / n, 3)}
    return [
        {
            "source": "oracle_single_mean",
            "id": "oracle_all_pos",
            "score": 1.0,
            "n_residues": len(pts),
            "residues": [{"uniprot_pos": int(p)} for p in positives if int(p) in by_pos][:80],
            "center": center,
        }
    ]


def local_mean_pockets(
    trace: list[dict[str, Any]],
    positives: Iterable[int],
    centers: list[dict[str, Any]],
    *,
    neighbor_r: float,
) -> list[dict[str, Any]]:
    """One pocket per ligand: mean CA of true positives within neighbor_r of that ligand center."""
    by_pos = _trace_xyz(trace)
    pos_xyz = [(int(p), by_pos[int(p)]) for p in positives if int(p) in by_pos]
    out: list[dict[str, Any]] = []
    r = float(neighbor_r)
    for i, lig in enumerate(centers, start=1):
        lig_xyz = _center_xyz(lig)
        if lig_xyz is None:
            continue
        nearby = [(p, xyz) for p, xyz in pos_xyz if dist3(xyz, lig_xyz) <= r]
        if len(nearby) < 3:
            continue
        n = float(len(nearby))
        center = {
            "x": round(sum(xyz[0] for _p, xyz in nearby) / n, 3),
            "y": round(sum(xyz[1] for _p, xyz in nearby) / n, 3),
            "z": round(sum(xyz[2] for _p, xyz in nearby) / n, 3),
        }
        out.append(
            {
                "source": "oracle_local_mean",
                "id": f"oracle_lig_{i}",
                "score": float(len(nearby)),
                "n_residues": len(nearby),
                "residues": [{"uniprot_pos": p} for p, _xyz in nearby][:80],
                "center": center,
            }
        )
    out.sort(key=lambda p: -float(p.get("score") or 0.0))
    return out


def kde_densities(xyz: np.ndarray, weights: np.ndarray, bandwidth: float) -> np.ndarray:
    """Gaussian KDE density at each point. Missing weights are dropped, never filled with 0."""
    pts = np.asarray(xyz, dtype=float)
    w = np.asarray(weights, dtype=float)
    n = len(pts)
    dens = np.full(n, np.nan, dtype=float)
    if n == 0:
        return dens
    ok = np.isfinite(w) & np.all(np.isfinite(pts), axis=1)
    if not np.any(ok):
        return dens
    h = float(bandwidth)
    if h <= 0:
        raise ValueError("bandwidth must be positive")
    inv = -0.5 / (h * h)
    src = pts[ok]
    wt = w[ok]
    d2 = np.sum((pts[:, None, :] - src[None, :, :]) ** 2, axis=2)
    dens = np.exp(d2 * inv) @ wt
    dens[~np.all(np.isfinite(pts), axis=1)] = np.nan
    return dens


def weighted_centroid(xyz: np.ndarray, weights: np.ndarray, idx: int, bandwidth: float) -> dict[str, float] | None:
    h = float(bandwidth)
    center = xyz[idx]
    d2 = np.sum((xyz - center) ** 2, axis=1)
    mask = d2 <= (h * h)
    mask &= np.isfinite(weights) & np.all(np.isfinite(xyz), axis=1)
    if not np.any(mask):
        if not np.all(np.isfinite(center)):
            return None
        return {"x": round(float(center[0]), 3), "y": round(float(center[1]), 3), "z": round(float(center[2]), 3)}
    w = np.clip(weights[mask], 0.0, None)
    wsum = float(w.sum())
    if wsum <= 0:
        picked = xyz[mask]
        mean = picked.mean(axis=0)
        return {"x": round(float(mean[0]), 3), "y": round(float(mean[1]), 3), "z": round(float(mean[2]), 3)}
    mean = (xyz[mask] * w[:, None]).sum(axis=0) / wsum
    return {"x": round(float(mean[0]), 3), "y": round(float(mean[1]), 3), "z": round(float(mean[2]), 3)}


def kde_peak_pockets(
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    bandwidth: float,
    top_n: int = 8,
    nms_r: float | None = None,
) -> list[dict[str, Any]]:
    """Score-weighted 3D KDE peaks. Center = weighted centroid of residues within bandwidth."""
    by_pos = {int(t["pos"]): t for t in trace}
    rows: list[tuple[int, tuple[float, float, float], float]] = []
    for pos, score in scores.items():
        atom = by_pos.get(int(pos))
        s = _finite(score)
        if atom is None or s is None:
            continue
        try:
            xyz = (float(atom["x"]), float(atom["y"]), float(atom["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        rows.append((int(pos), xyz, s))
    if not rows:
        return []
    pos = np.array([r[0] for r in rows], dtype=int)
    xyz = np.array([r[1] for r in rows], dtype=float)
    w = np.array([r[2] for r in rows], dtype=float)
    dens = kde_densities(xyz, w, bandwidth)
    h = float(bandwidth)
    r_nms = float(nms_r) if nms_r is not None else h
    order = np.argsort(-np.where(np.isfinite(dens), dens, -np.inf))
    peaks: list[int] = []
    r2 = r_nms * r_nms
    for i in order:
        if not np.isfinite(dens[i]):
            continue
        if any(float(np.sum((xyz[i] - xyz[j]) ** 2)) <= r2 for j in peaks):
            continue
        local = np.sum((xyz - xyz[i]) ** 2, axis=1) <= (h * h)
        local &= np.isfinite(dens)
        if np.any(dens[local] > dens[i] + 1e-12):
            continue
        peaks.append(int(i))
        if len(peaks) >= int(top_n):
            break
    out: list[dict[str, Any]] = []
    for rank, i in enumerate(peaks, start=1):
        center = weighted_centroid(xyz, w, i, h)
        members = np.where(np.sum((xyz - xyz[i]) ** 2, axis=1) <= (h * h))[0]
        residues = [{"uniprot_pos": int(pos[j]), "comp": by_pos.get(int(pos[j]), {}).get("comp")} for j in members]
        out.append(
            {
                "source": "landfall_kde",
                "id": f"kde_{rank}",
                "score": None if not np.isfinite(dens[i]) else round(float(dens[i]), 6),
                "probability": None if not np.isfinite(dens[i]) else round(float(dens[i]), 6),
                "n_residues": int(len(members)),
                "residues": residues[:80],
                "center": center,
                "bandwidth": h,
            }
        )
    return out


def _mean_finite(values: list[float | None]) -> float | None:
    present = [v for v in values if v is not None]
    if not present:
        return None
    return float(sum(present) / len(present))


def cluster_shape_features(
    pocket: dict[str, Any],
    trace: list[dict[str, Any]],
    scores: dict[int, float],
) -> dict[str, float | None]:
    """Geometry/score descriptors. Missing stays None; missing indicators are 0/1, not imputed values."""
    by_pos = {int(t["pos"]): t for t in trace}
    positions: list[int] = []
    for row in pocket.get("residues") or []:
        pos = row.get("uniprot_pos")
        if pos is None:
            continue
        positions.append(int(pos))
    uniq = sorted(set(positions))
    pts: list[tuple[float, float, float]] = []
    score_vals: list[float | None] = []
    sasa_vals: list[float | None] = []
    burial_vals: list[float | None] = []
    pocketness_vals: list[float | None] = []
    for p in uniq:
        atom = by_pos.get(p)
        score_vals.append(_finite(scores.get(p)))
        if atom is None:
            sasa_vals.append(None)
            burial_vals.append(None)
            pocketness_vals.append(None)
            continue
        try:
            pts.append((float(atom["x"]), float(atom["y"]), float(atom["z"])))
        except (TypeError, ValueError, KeyError):
            pass
        sasa_vals.append(_finite(atom.get("sasa")))
        burial_vals.append(_finite(atom.get("burial")))
        pocketness_vals.append(_finite(atom.get("pocketness")))
    present_scores = [v for v in score_vals if v is not None]
    score_sum = float(sum(present_scores)) if present_scores else None
    score_mean = float(sum(present_scores) / len(present_scores)) if present_scores else None
    score_max = float(max(present_scores)) if present_scores else None
    rg = None
    max_span = None
    sphericity = None
    if len(pts) >= 2:
        arr = np.asarray(pts, dtype=float)
        mean = arr.mean(axis=0)
        rg = float(math.sqrt(np.mean(np.sum((arr - mean) ** 2, axis=1))))
        d2 = np.sum((arr[:, None, :] - arr[None, :, :]) ** 2, axis=2)
        max_span = float(math.sqrt(float(d2.max()))) if d2.size else None
    if len(pts) >= 3:
        arr = np.asarray(pts, dtype=float)
        cov = np.cov(arr, rowvar=False)
        if np.all(np.isfinite(cov)):
            eig = np.linalg.eigvalsh(np.atleast_2d(cov))
            eig = np.clip(eig, 0.0, None)
            total = float(eig.sum())
            if total > 0:
                sphericity = float((3.0 * float(eig.min())) / total) if eig.size >= 1 else None
    sasa_mean = _mean_finite(sasa_vals)
    burial_mean = _mean_finite(burial_vals)
    pocketness_mean = _mean_finite(pocketness_vals)
    rec = {
        "score_sum": score_sum,
        "score_mean": score_mean,
        "score_max": score_max,
        "n_residues": float(len(uniq)),
        "rg": rg,
        "max_span": max_span,
        "sphericity": sphericity,
        "sasa_mean": sasa_mean,
        "burial_mean": burial_mean,
        "pocketness_mean": pocketness_mean,
    }
    rec["score_sum_missing"] = 1.0 if score_sum is None else 0.0
    rec["score_mean_missing"] = 1.0 if score_mean is None else 0.0
    rec["score_max_missing"] = 1.0 if score_max is None else 0.0
    rec["rg_missing"] = 1.0 if rg is None else 0.0
    rec["max_span_missing"] = 1.0 if max_span is None else 0.0
    rec["sphericity_missing"] = 1.0 if sphericity is None else 0.0
    rec["sasa_mean_missing"] = 1.0 if sasa_mean is None else 0.0
    rec["burial_mean_missing"] = 1.0 if burial_mean is None else 0.0
    rec["pocketness_mean_missing"] = 1.0 if pocketness_mean is None else 0.0
    return rec


def cluster_feature_row(feat: dict[str, float | None]) -> np.ndarray:
    row = np.full(len(CLUSTER_FEATURE_NAMES), np.nan, dtype=float)
    for i, name in enumerate(CLUSTER_FEATURE_NAMES):
        val = feat.get(name)
        if name.endswith("_missing"):
            row[i] = 1.0 if val is None else float(val)
            continue
        f = _finite(val)
        if f is not None:
            row[i] = f
    return row


def shape_rank_score(feat: dict[str, float | None]) -> float | None:
    """Composite without imputing missing geometry as 0: skip a missing factor rather than zeroing."""
    base = _finite(feat.get("score_sum"))
    if base is None:
        base = _finite(feat.get("score_mean"))
    if base is None:
        return None
    val = base
    sph = _finite(feat.get("sphericity"))
    if sph is not None:
        val = val * sph
    sasa = _finite(feat.get("sasa_mean"))
    if sasa is not None:
        val = val * (sasa / (sasa + 50.0))
    return float(val)


def rerank_pockets(
    pockets: list[dict[str, Any]],
    keys: list[float | None],
) -> list[dict[str, Any]]:
    """Stable re-sort. Pockets with missing keys stay after scored ones, original order preserved among ties."""
    indexed = list(enumerate(pockets))
    scored = []
    missing = []
    for i, pocket in indexed:
        k = keys[i] if i < len(keys) else None
        f = _finite(k)
        if f is None:
            missing.append((i, pocket))
        else:
            scored.append((f, i, pocket))
    scored.sort(key=lambda t: (-t[0], t[1]))
    return [p for _s, _i, p in scored] + [p for _i, p in missing]


def proximity_label(dist: float | None, radius: float = PROXIMITY_R) -> int | None:
    if dist is None:
        return None
    return 1 if dist <= float(radius) else 0


def score_from_distance(pred_dist: np.ndarray) -> np.ndarray:
    """Higher = closer. Negative/NaN predictions stay NaN (not clipped to a fake 0-distance)."""
    out = np.full(pred_dist.shape, np.nan, dtype=float)
    ok = np.isfinite(pred_dist)
    out[ok] = 1.0 / (1.0 + np.clip(pred_dist[ok], 0.0, None))
    return out
