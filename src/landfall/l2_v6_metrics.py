"""Pre-registered L2 v6 pocket-localization metrics. Train-fold evaluation only.

Old 4 Å centroid center-hit is not loosened. These metrics were locked in
docs/l2-v6-pocket-metric-plan.md before the train-fold numbers were computed.
"""

from __future__ import annotations

import math
from typing import Any, Iterable

import numpy as np

from landfall.l2_v4_pockets import _center_xyz, dist3
from landfall.pockets import pocket_dca_hit

TOP_FRAC = 0.10
MIN_TOP = 12
CLUSTER_TOP_N = 3
CA_RADII = (5.0, 6.0)
DCA_RADIUS = 6.0
DCA_SITE_R = 4.0
ADOPT_ORACLE_FRAC = 0.50
BOOT_SEED = 20261201
N_BOOT = 200
CENTER_MODE = "mean"
CLUSTER_LINK_R2 = 36.0
METRIC_IDS = ("M1", "M2", "M3")
PLAN_PATH = "docs/l2-v6-pocket-metric-plan.md"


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


def pocket_residue_set(pockets: list[dict[str, Any]], *, top_n: int = CLUSTER_TOP_N) -> set[int]:
    out: set[int] = set()
    used = pockets if top_n is None else pockets[: int(top_n)]
    for pocket in used:
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            if pos is None:
                continue
            out.add(int(pos))
    return out


def top_k_positions(scores: dict[int, float], *, top_frac: float = TOP_FRAC, min_top: int = MIN_TOP) -> set[int]:
    finite = [(int(p), float(s)) for p, s in scores.items() if _finite(s) is not None]
    if not finite:
        return set()
    n = max(int(min_top), int(round(len(finite) * float(top_frac))))
    n = min(n, len(finite))
    finite.sort(key=lambda t: -t[1])
    return {p for p, _s in finite[:n]}


def tool_residue_scores(pockets: list[dict[str, Any]]) -> dict[int, float]:
    """Max pocket score among pockets that list the residue. Missing stays absent (not 0)."""
    best: dict[int, float] = {}
    for pocket in pockets:
        score = _finite(pocket.get("score"))
        if score is None:
            score = _finite(pocket.get("probability"))
        if score is None:
            continue
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            if pos is None:
                continue
            key = int(pos)
            prev = best.get(key)
            if prev is None or score > prev:
                best[key] = float(score)
    return best


def ca_xyz_map(trace: list[dict[str, Any]]) -> dict[int, tuple[float, float, float]]:
    out: dict[int, tuple[float, float, float]] = {}
    for atom in trace:
        try:
            pos = int(atom["pos"])
            xyz = (float(atom["x"]), float(atom["y"]), float(atom["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        out[pos] = xyz
    return out


def min_ca_to_ligand_atom(
    xyz: tuple[float, float, float],
    ligand_xyz: np.ndarray | None,
) -> float | None:
    if ligand_xyz is None:
        return None
    arr = np.asarray(ligand_xyz, dtype=float).reshape(-1, 3)
    if arr.size == 0:
        return None
    pt = np.asarray(xyz, dtype=float).reshape(1, 3)
    d2 = np.sum((arr - pt) ** 2, axis=1)
    return float(math.sqrt(float(d2.min())))


def spatial_hit_frac(
    positions: Iterable[int],
    ca_by_pos: dict[int, tuple[float, float, float]],
    ligand_xyz: np.ndarray | None,
    *,
    radius: float,
) -> float | None:
    if ligand_xyz is None or np.asarray(ligand_xyz).size == 0:
        return None
    used = [int(p) for p in positions if int(p) in ca_by_pos]
    if not used:
        return None
    n_hit = 0
    for pos in used:
        d = min_ca_to_ligand_atom(ca_by_pos[pos], ligand_xyz)
        if d is not None and d <= float(radius):
            n_hit += 1
    return n_hit / len(used)


def residue_coverage(
    top: set[int],
    positives: set[int],
    *,
    ca_by_pos: dict[int, tuple[float, float, float]] | None = None,
    ligand_xyz: np.ndarray | None = None,
) -> dict[str, Any]:
    pred = {int(p) for p in top}
    pos = {int(p) for p in positives}
    n_pred = len(pred)
    n_pos = len(pos)
    n_hit = len(pred & pos)
    prec = None if n_pred == 0 else n_hit / n_pred
    rec = None if n_pos == 0 else n_hit / n_pos
    out: dict[str, Any] = {
        "n_top": n_pred,
        "n_positives": n_pos,
        "n_overlap": n_hit,
        "prec_contact": prec,
        "rec_contact": rec,
        "frac_ca5": None,
        "frac_ca6": None,
    }
    if ca_by_pos is not None:
        out["frac_ca5"] = spatial_hit_frac(pred, ca_by_pos, ligand_xyz, radius=CA_RADII[0])
        out["frac_ca6"] = spatial_hit_frac(pred, ca_by_pos, ligand_xyz, radius=CA_RADII[1])
    return out


def cluster_overlap(
    pockets: list[dict[str, Any]],
    positives: set[int],
    *,
    top_n: int = CLUSTER_TOP_N,
) -> dict[str, Any]:
    pred = pocket_residue_set(pockets, top_n=top_n)
    pos = {int(p) for p in positives}
    inter = pred & pos
    union = pred | pos
    prec = None if not pred else len(inter) / len(pred)
    rec = None if not pos else len(inter) / len(pos)
    jaccard = None if not union else len(inter) / len(union)
    return {
        "n_pred": len(pred),
        "n_positives": len(pos),
        "n_overlap": len(inter),
        "precision": prec,
        "recall": rec,
        "jaccard": jaccard,
        "top_n": int(top_n),
    }


def min_center_to_ligand_atom(
    pockets: list[dict[str, Any]],
    ligand_xyz: np.ndarray | None,
    *,
    top_n: int = CLUSTER_TOP_N,
) -> float | None:
    if ligand_xyz is None:
        return None
    arr = np.asarray(ligand_xyz, dtype=float).reshape(-1, 3)
    if arr.size == 0:
        return None
    used = pockets[: int(top_n)]
    best = None
    for pocket in used:
        xyz = _center_xyz(pocket.get("center"))
        if xyz is None:
            continue
        d = min_ca_to_ligand_atom(xyz, arr)
        if d is None:
            continue
        if best is None or d < best:
            best = d
    return best


def dca_protein_hit(
    pockets: list[dict[str, Any]],
    ligand_xyz: np.ndarray | None,
    *,
    radius: float = DCA_RADIUS,
    top_n: int = CLUSTER_TOP_N,
) -> int | None:
    if ligand_xyz is None:
        return None
    arr = np.asarray(ligand_xyz, dtype=float).reshape(-1, 3)
    if arr.size == 0:
        return None
    rec = pocket_dca_hit(pockets, arr, radius=float(radius), top_n=int(top_n), site_r=DCA_SITE_R)
    return int((rec.get("n_hit") or 0) > 0)


def permute_scores(scores: dict[int, float], rng: np.random.Generator) -> dict[int, float]:
    keys = list(scores.keys())
    vals = [scores[k] for k in keys]
    order = rng.permutation(len(vals))
    return {keys[i]: vals[int(order[i])] for i in range(len(keys))}


def oracle_label_scores(positions: Iterable[int], positives: set[int]) -> dict[int, float]:
    pos = {int(p) for p in positives}
    return {int(p): 1.0 if int(p) in pos else 0.0 for p in positions}


def oracle_pockets_full(trace: list[dict[str, Any]], positives: Iterable[int]) -> list[dict[str, Any]]:
    """Cluster true contact residues with the same 6 Å linking, no 80-residue cap."""
    pos_set = {int(p) for p in positives}
    by_pos = ca_xyz_map(trace)
    scores = {p: 1.0 for p in pos_set if p in by_pos}
    if not scores:
        return []
    pockets = cluster_pockets_full(trace, scores, threshold=1.0, center_mode=CENTER_MODE)
    pockets.sort(key=lambda p: (-int(p.get("n_residues") or 0), p.get("id") or ""))
    return pockets


def _pocket_center_full(
    by_pos: dict[int, dict[str, Any]],
    scores: dict[int, float],
    uniq: list[int],
    center_mode: str,
) -> dict[str, float] | None:
    pts = [p for p in uniq if p in by_pos]
    if not pts:
        return None
    if center_mode == "argmax":
        best = max(pts, key=lambda p: scores.get(p, 0.0))
        atom = by_pos[best]
        return {"x": round(float(atom["x"]), 3), "y": round(float(atom["y"]), 3), "z": round(float(atom["z"]), 3)}
    xs, ys, zs, ws = [], [], [], []
    for p in pts:
        atom = by_pos[p]
        w = float(scores.get(p, 0.0)) if center_mode == "weighted" else 1.0
        if center_mode == "weighted":
            w = max(w, 1e-6)
        xs.append(float(atom["x"]) * w)
        ys.append(float(atom["y"]) * w)
        zs.append(float(atom["z"]) * w)
        ws.append(w)
    wsum = sum(ws) or 1.0
    return {"x": round(sum(xs) / wsum, 3), "y": round(sum(ys) / wsum, 3), "z": round(sum(zs) / wsum, 3)}


def cluster_pockets_full(
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    threshold: float,
    center_mode: str = CENTER_MODE,
) -> list[dict[str, Any]]:
    """Same 6 Å CA linking as cluster_pockets, without the 80-residue display cap."""
    by_pos = {int(t["pos"]): t for t in trace}
    seeds = sorted((p for p, s in scores.items() if s >= threshold), key=lambda p: -scores[p])
    groups: list[list[int]] = []
    for pos in seeds:
        atom = by_pos.get(pos)
        if atom is None:
            continue
        placed = False
        for group in groups:
            if any(
                (atom["x"] - by_pos[q]["x"]) ** 2
                + (atom["y"] - by_pos[q]["y"]) ** 2
                + (atom["z"] - by_pos[q]["z"]) ** 2
                <= CLUSTER_LINK_R2
                for q in group
                if q in by_pos
            ):
                group.append(pos)
                placed = True
                break
        if not placed:
            groups.append([pos])
    out = []
    for i, group in enumerate(groups, start=1):
        uniq = sorted(set(group))
        mean = float(np.mean([scores[p] for p in uniq]))
        residues = [{"uniprot_pos": p, "comp": by_pos.get(p, {}).get("comp")} for p in uniq]
        out.append(
            {
                "source": "landfall",
                "id": f"landfall_{i}",
                "score": round(mean, 4),
                "probability": round(mean, 4),
                "n_residues": len(uniq),
                "residues": residues,
                "center": _pocket_center_full(by_pos, scores, uniq, center_mode),
            }
        )
    out.sort(key=lambda r: -(r["score"] or 0))
    return out


def pockets_from_scores_full(
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    top_frac: float = TOP_FRAC,
    min_res: int = MIN_TOP,
    center_mode: str = CENTER_MODE,
) -> list[dict[str, Any]]:
    if not scores:
        return []
    n = max(int(min_res), int(round(len(scores) * float(top_frac))))
    n = min(n, len(scores))
    top = sorted(scores, key=lambda p: -scores[p])[:n]
    thresh = min(scores[p] for p in top)
    return cluster_pockets_full(trace, scores, threshold=thresh, center_mode=center_mode)


def expand_kde_residues(pockets: list[dict[str, Any]], trace: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Replace truncated KDE member lists with all CA within the pocket bandwidth of the center."""
    by_pos = ca_xyz_map(trace)
    out = []
    for pocket in pockets:
        rec = dict(pocket)
        center = _center_xyz(pocket.get("center"))
        h = _finite(pocket.get("bandwidth"))
        if center is None or h is None:
            out.append(rec)
            continue
        r2 = float(h) * float(h)
        residues = []
        for pos, xyz in by_pos.items():
            if dist3(xyz, center) ** 2 <= r2:
                residues.append({"uniprot_pos": int(pos)})
        rec["residues"] = residues
        rec["n_residues"] = len(residues)
        out.append(rec)
    return out


def paired_mean_delta_ci(
    base_vals: Iterable[Any],
    new_vals: Iterable[Any],
    *,
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
) -> dict[str, Any]:
    """Paired bootstrap of mean(new) - mean(base) on aligned finite pairs."""
    a_raw = list(base_vals)
    b_raw = list(new_vals)
    if len(a_raw) != len(b_raw):
        raise ValueError("base_vals and new_vals must be aligned")
    pairs: list[tuple[float, float]] = []
    for x, y in zip(a_raw, b_raw):
        fx, fy = _finite(x), _finite(y)
        if fx is None or fy is None:
            continue
        pairs.append((fx, fy))
    n = len(pairs)
    a = np.asarray([p[0] for p in pairs], dtype=float)
    b = np.asarray([p[1] for p in pairs], dtype=float)
    delta = None if n == 0 else float(b.mean() - a.mean())
    rng = np.random.default_rng(seed)
    diffs: list[float] = []
    if n >= 8 and delta is not None:
        for _ in range(int(n_boot)):
            idx = rng.integers(0, n, size=n)
            diffs.append(float(b[idx].mean() - a[idx].mean()))
    ci = None
    if len(diffs) >= 20:
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        ci = [float(lo), float(hi)]
    return {
        "n": n,
        "base": None if n == 0 else float(a.mean()),
        "new": None if n == 0 else float(b.mean()),
        "delta": delta,
        "delta_ci": ci,
        "n_boot": int(n_boot) if diffs else 0,
        "seed": int(seed),
    }


def adoption_pass(
    model: float | None,
    random: float | None,
    oracle: float | None,
    *,
    delta_ci: list[float] | None,
    oracle_frac: float = ADOPT_ORACLE_FRAC,
) -> dict[str, Any]:
    vs_random = bool(delta_ci is not None and delta_ci[0] > 0)
    vs_oracle = bool(
        model is not None
        and oracle is not None
        and float(oracle) > 0
        and float(model) >= float(oracle_frac) * float(oracle)
    )
    passed = bool(vs_random and vs_oracle)
    return {
        "vs_random_ci_lo_positive": vs_random,
        "vs_oracle_frac": vs_oracle,
        "oracle_frac_required": float(oracle_frac),
        "model": None if model is None else float(model),
        "random": None if random is None else float(random),
        "oracle": None if oracle is None else float(oracle),
        "passed": passed,
    }


def protein_metrics(
    *,
    scores: dict[int, float] | None,
    pockets: list[dict[str, Any]],
    positives: set[int],
    ca_by_pos: dict[int, tuple[float, float, float]],
    ligand_xyz: np.ndarray | None,
    n_res: int,
) -> dict[str, Any]:
    if scores:
        top = top_k_positions(scores)
    else:
        tool = tool_residue_scores(pockets)
        n_take = max(MIN_TOP, int(round(int(n_res) * TOP_FRAC)))
        ranked = sorted(tool, key=lambda p: -tool[p])
        top = set(ranked[: min(n_take, len(ranked))])
    m1 = residue_coverage(top, positives, ca_by_pos=ca_by_pos, ligand_xyz=ligand_xyz)
    m2 = cluster_overlap(pockets, positives, top_n=CLUSTER_TOP_N)
    dca = dca_protein_hit(pockets, ligand_xyz, radius=DCA_RADIUS, top_n=CLUSTER_TOP_N)
    dmin = min_center_to_ligand_atom(pockets, ligand_xyz, top_n=CLUSTER_TOP_N)
    return {
        "M1": m1,
        "M2": m2,
        "M3": {
            "hit": dca,
            "min_dist": dmin,
            "radius_angstrom": DCA_RADIUS,
            "top_n": CLUSTER_TOP_N,
            "n_ligand_heavies": None if ligand_xyz is None else int(np.asarray(ligand_xyz).reshape(-1, 3).shape[0]),
        },
    }
