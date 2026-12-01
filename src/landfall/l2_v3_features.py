"""L2 v3 spatial / rank / PCA / pocket-stage features. Missing stays None; never filled with 0."""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Iterable

import numpy as np
from sklearn.decomposition import PCA

from landfall.evo import AA
from landfall.evo_features_l2 import _finite, _reduce, protein_zscore

SPATIAL_KEYS = ("cons", "esm_llr", "esm_wt_logp", "sasa")
SPATIAL_RADII = (8.0, 10.0)
PCA_SEED = 20261201

SPATIAL_FEATURES = [
    "esm_llr",
    "esm_llr_missing",
    "cons_nb8_missing",
    "esm_wt_logp_nb8_missing",
    "esm_llr_nb8_mean",
    "esm_llr_nb8_max",
    "esm_llr_nb8_missing",
    "sasa_nb8_mean",
    "sasa_nb8_max",
    "sasa_nb8_missing",
    "cons_nb10_mean",
    "cons_nb10_max",
    "cons_nb10_missing",
    "esm_wt_logp_nb10_mean",
    "esm_wt_logp_nb10_max",
    "esm_wt_logp_nb10_missing",
    "esm_llr_nb10_mean",
    "esm_llr_nb10_max",
    "esm_llr_nb10_missing",
    "sasa_nb10_mean",
    "sasa_nb10_max",
    "sasa_nb10_missing",
]

RANKZ_FEATURES = [
    "esm_llr",
    "esm_llr_missing",
    "cons_rank",
    "esm_wt_logp_rank",
    "esm_llr_rank",
    "sasa_rank",
    "cons_nbz8",
    "esm_wt_logp_nbz8",
    "esm_llr_nbz8",
    "sasa_nbz8",
    "cons_nbz8_missing",
    "esm_wt_logp_nbz8_missing",
    "esm_llr_nbz8_missing",
    "sasa_nbz8_missing",
    "cons_nbz10",
    "esm_wt_logp_nbz10",
    "esm_llr_nbz10",
    "sasa_nbz10",
    "cons_nbz10_missing",
    "esm_wt_logp_nbz10_missing",
    "esm_llr_nbz10_missing",
    "sasa_nbz10_missing",
]

POCKET2S_FEATURES = [
    "p2_cluster_score",
    "p2_cluster_score_missing",
    "p2_cluster_rank",
    "p2_cluster_n",
    "p2_in_cluster",
    "p2_dist_center",
    "p2_dist_center_missing",
    "p2_nearest_score",
]


def residue_mean_llr(logp_row: list[float] | None, wt: str, *, aa: str = AA) -> float | None:
    """Mean logp(mut)-logp(wt) over the 19 non-WT amino acids. Missing stays None."""
    if not logp_row or wt not in aa or len(logp_row) < len(aa):
        return None
    i_wt = aa.index(wt)
    try:
        wt_lp = float(logp_row[i_wt])
    except (TypeError, ValueError):
        return None
    if wt_lp != wt_lp:
        return None
    diffs: list[float] = []
    for i, token in enumerate(aa):
        if token == wt:
            continue
        try:
            mut_lp = float(logp_row[i])
        except (TypeError, ValueError):
            continue
        if mut_lp != mut_lp:
            continue
        diffs.append(mut_lp - wt_lp)
    if not diffs:
        return None
    return float(sum(diffs) / len(diffs))


def _groups(rows: list[dict[str, Any]]) -> dict[str, list[int]]:
    by: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by[str(row.get("symbol") or row.get("uniprot") or "")].append(i)
    return by


def _xyz(row: dict[str, Any]) -> tuple[float, float, float] | None:
    x, y, z = row.get("ca_x"), row.get("ca_y"), row.get("ca_z")
    try:
        return (float(x), float(y), float(z))
    except (TypeError, ValueError):
        return None


def attach_residue_esm_llr(rows: list[dict[str, Any]], logp_by_acc: dict[str, list] | None = None) -> list[dict[str, Any]]:
    """Set esm_llr from a per-accession logp table, or keep a precomputed value. Never fill 0."""
    for row in rows:
        if row.get("esm_llr") is not None and "esm_llr_missing" in row:
            continue
        acc = str(row.get("uniprot") or "")
        wt = str(row.get("aa") or "X")
        logp = None
        if logp_by_acc and acc in logp_by_acc:
            table = logp_by_acc[acc] or []
            idx = int(row["protein_pos"]) - 1
            logp = table[idx] if 0 <= idx < len(table) else None
        val = residue_mean_llr(logp, wt)
        row["esm_llr"] = val
        row["esm_llr_missing"] = 1.0 if val is None else 0.0
    return rows


def attach_spatial_neighborhood(
    rows: list[dict[str, Any]],
    *,
    keys: tuple[str, ...] = SPATIAL_KEYS,
    radii: tuple[float, ...] = SPATIAL_RADII,
) -> list[dict[str, Any]]:
    """CA neighbors within radii Å, excluding self. Empty -> None + missing=1, never 0-filled."""
    tags = [int(r) if float(r).is_integer() else r for r in radii]
    for idxs in _groups(rows).values():
        coords = [_xyz(rows[i]) for i in idxs]
        vals = {key: [_finite(rows[i].get(key)) for i in idxs] for key in keys}
        n = len(idxs)
        buckets: dict[tuple[Any, str], list[list[float]]] = {
            (tag, key): [[] for _ in range(n)] for tag in tags for key in keys
        }
        r2s = [(tag, float(r) * float(r)) for tag, r in zip(tags, radii)]
        for a in range(n):
            ca = coords[a]
            if ca is None:
                continue
            for b in range(a + 1, n):
                cb = coords[b]
                if cb is None:
                    continue
                d2 = (ca[0] - cb[0]) ** 2 + (ca[1] - cb[1]) ** 2 + (ca[2] - cb[2]) ** 2
                for tag, r2 in r2s:
                    if d2 > r2:
                        continue
                    for key in keys:
                        if vals[key][b] is not None:
                            buckets[(tag, key)][a].append(vals[key][b])
                        if vals[key][a] is not None:
                            buckets[(tag, key)][b].append(vals[key][a])
        for local, i in enumerate(idxs):
            for tag in tags:
                for key in keys:
                    picked = buckets[(tag, key)][local]
                    mean_v = _reduce(picked, "mean")
                    max_v = _reduce(picked, "max")
                    missing = 1.0 if not picked else 0.0
                    if not (key in ("cons", "esm_wt_logp") and tag == 8):
                        rows[i][f"{key}_nb{tag}_mean"] = mean_v
                        rows[i][f"{key}_nb{tag}_max"] = max_v
                    rows[i][f"{key}_nb{tag}_missing"] = missing
                    if key in ("cons", "esm_wt_logp") and tag == 8:
                        # v2 already wrote mean/max; only add the missing flag here.
                        continue
    return rows


def attach_neighborhood_z(
    rows: list[dict[str, Any]],
    *,
    keys: tuple[str, ...] = SPATIAL_KEYS,
    radii: tuple[float, ...] = SPATIAL_RADII,
) -> list[dict[str, Any]]:
    """Z-score of the residue among CA neighbors + self. <2 finite -> None, missing=1."""
    tags = [int(r) if float(r).is_integer() else r for r in radii]
    for idxs in _groups(rows).values():
        coords = [_xyz(rows[i]) for i in idxs]
        for tag, radius in zip(tags, radii):
            r2 = float(radius) * float(radius)
            for key in keys:
                col = f"{key}_nbz{tag}"
                miss = f"{key}_nbz{tag}_missing"
                for local, i in enumerate(idxs):
                    self_val = _finite(rows[i].get(key))
                    picked: list[float | None] = []
                    if self_val is not None:
                        picked.append(self_val)
                    ca = coords[local]
                    if ca is not None:
                        for other, j in enumerate(idxs):
                            if other == local:
                                continue
                            cb = coords[other]
                            if cb is None:
                                continue
                            d2 = (ca[0] - cb[0]) ** 2 + (ca[1] - cb[1]) ** 2 + (ca[2] - cb[2]) ** 2
                            if d2 > r2:
                                continue
                            picked.append(_finite(rows[j].get(key)))
                    zs = protein_zscore(picked)
                    self_z = zs[0] if self_val is not None and zs else None
                    rows[i][col] = self_z
                    rows[i][miss] = 1.0 if self_z is None else 0.0
    return rows


def attach_protein_ranks(rows: list[dict[str, Any]], keys: tuple[str, ...] = SPATIAL_KEYS) -> list[dict[str, Any]]:
    """Percentile among finite values in the same protein: fraction of finite values <= this. Missing stays None."""
    for idxs in _groups(rows).values():
        for key in keys:
            finite = [_finite(rows[i].get(key)) for i in idxs]
            present = [v for v in finite if v is not None]
            for local, i in enumerate(idxs):
                val = finite[local]
                if val is None or len(present) < 2:
                    rows[i][f"{key}_rank"] = None
                else:
                    rows[i][f"{key}_rank"] = float(sum(1 for v in present if v <= val) / len(present))
    return rows


def attach_l2_v3_row_features(rows: list[dict[str, Any]], logp_by_acc: dict[str, list] | None = None) -> list[dict[str, Any]]:
    attach_residue_esm_llr(rows, logp_by_acc)
    attach_spatial_neighborhood(rows)
    attach_neighborhood_z(rows)
    attach_protein_ranks(rows)
    return rows


def cols_for_v3(*, spatial: bool = False, rankz: bool = False, pocket2s: bool = False) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for name in (SPATIAL_FEATURES if spatial else []) + (RANKZ_FEATURES if rankz else []) + (POCKET2S_FEATURES if pocket2s else []):
        if name not in seen:
            out.append(name)
            seen.add(name)
    return out


def pca_column_names(n: int) -> list[str]:
    return [f"esm_pc_{i:02d}" for i in range(int(n))] + ["esm_emb_missing"]


def fit_fold_pca(x: np.ndarray, n_components: int, *, seed: int = PCA_SEED) -> PCA | None:
    """Fit PCA on finite train-fold rows only. Returns None if too few rows."""
    if x.size == 0:
        return None
    mask = np.all(np.isfinite(x), axis=1)
    n_ok = int(mask.sum())
    n = min(int(n_components), n_ok, int(x.shape[1]))
    if n < 1 or n_ok < 2:
        return None
    pca = PCA(n_components=n, random_state=seed)
    pca.fit(x[mask])
    return pca


def apply_fold_pca(pca: PCA | None, x: np.ndarray, n_components: int) -> np.ndarray:
    """Transform; missing input rows stay NaN. Width is n_components (pad if the fit was smaller)."""
    n = int(n_components)
    out = np.full((len(x), n), np.nan, dtype=float)
    if pca is None or x.size == 0:
        return out
    mask = np.all(np.isfinite(x), axis=1)
    if not mask.any():
        return out
    transformed = pca.transform(x[mask])
    k = min(n, transformed.shape[1])
    out[mask, :k] = transformed[:, :k]
    return out


def embedding_matrix(rows: list[dict[str, Any]], hidden_by_acc: dict[str, np.ndarray]) -> np.ndarray:
    dim = 0
    for arr in hidden_by_acc.values():
        if arr is not None and arr.ndim == 2 and arr.shape[1] > dim:
            dim = int(arr.shape[1])
    if dim == 0:
        dim = 1280
    out = np.full((len(rows), dim), np.nan, dtype=np.float32)
    for i, row in enumerate(rows):
        acc = str(row.get("uniprot") or "")
        arr = hidden_by_acc.get(acc)
        if arr is None:
            continue
        idx = int(row["protein_pos"]) - 1
        if 0 <= idx < len(arr) and arr.shape[1] == dim:
            vec = arr[idx]
            if np.all(np.isfinite(np.asarray(vec, dtype=float))):
                out[i] = np.asarray(vec, dtype=np.float32)
    return out


def pocket_stage_feature_rows(
    rows: list[dict[str, Any]],
    idxs: Iterable[int],
    scores: np.ndarray,
    traces: dict[str, list],
    *,
    top_frac: float = 0.1,
    center_mode: str = "mean",
) -> np.ndarray:
    """Assign cluster features from scores. Does not read labels. Missing stays NaN."""
    from pipeline.train_l2 import pockets_from_scores

    idxs = list(idxs)
    out = np.full((len(idxs), len(POCKET2S_FEATURES)), np.nan, dtype=float)
    by_sym: dict[str, list[int]] = defaultdict(list)
    for local, i in enumerate(idxs):
        by_sym[str(rows[i].get("symbol") or "")].append(local)
    col = {name: k for k, name in enumerate(POCKET2S_FEATURES)}
    for symbol, locals_ in by_sym.items():
        global_idxs = [idxs[k] for k in locals_]
        score_map: dict[int, float] = {}
        for k, i in zip(locals_, global_idxs):
            s = scores[k]
            if np.isfinite(s):
                score_map[int(rows[i]["protein_pos"])] = float(s)
        trace = traces.get(symbol) or []
        pockets = pockets_from_scores(trace, score_map, top_frac=top_frac, center_mode=center_mode) if score_map else []
        membership: dict[int, tuple[int, dict[str, Any]]] = {}
        centers: list[tuple[dict[str, Any], float]] = []
        for rank, pocket in enumerate(pockets, start=1):
            sc = pocket.get("score")
            try:
                sc_f = float(sc)
            except (TypeError, ValueError):
                sc_f = None
            if pocket.get("center") is not None:
                centers.append((pocket, sc_f if sc_f is not None else float("nan")))
            n_res = int(pocket.get("n_residues") or len(pocket.get("residues") or []))
            for res in pocket.get("residues") or []:
                pos = res.get("uniprot_pos")
                if pos is None:
                    continue
                pos = int(pos)
                if pos not in membership:
                    membership[pos] = (rank, pocket, n_res, sc_f)
        for k, i in zip(locals_, global_idxs):
            pos = int(rows[i]["protein_pos"])
            xyz = _xyz(rows[i])
            if pos in membership:
                rank, pocket, n_res, sc_f = membership[pos]
                out[k, col["p2_in_cluster"]] = 1.0
                out[k, col["p2_cluster_rank"]] = float(rank)
                out[k, col["p2_cluster_n"]] = float(n_res)
                if sc_f is not None and sc_f == sc_f:
                    out[k, col["p2_cluster_score"]] = sc_f
                    out[k, col["p2_cluster_score_missing"]] = 0.0
                else:
                    out[k, col["p2_cluster_score_missing"]] = 1.0
            else:
                out[k, col["p2_in_cluster"]] = 0.0 if xyz is not None else np.nan
                out[k, col["p2_cluster_score_missing"]] = 1.0
            if xyz is None or not centers:
                out[k, col["p2_dist_center_missing"]] = 1.0
                continue
            best_d = None
            best_sc = None
            for pocket, sc_f in centers:
                c = pocket.get("center") or {}
                try:
                    d = ((float(c["x"]) - xyz[0]) ** 2 + (float(c["y"]) - xyz[1]) ** 2 + (float(c["z"]) - xyz[2]) ** 2) ** 0.5
                except (TypeError, ValueError, KeyError):
                    continue
                if best_d is None or d < best_d:
                    best_d = d
                    best_sc = sc_f
            if best_d is None:
                out[k, col["p2_dist_center_missing"]] = 1.0
            else:
                out[k, col["p2_dist_center"]] = float(best_d)
                out[k, col["p2_dist_center_missing"]] = 0.0
                if best_sc is not None and best_sc == best_sc:
                    out[k, col["p2_nearest_score"]] = float(best_sc)
    return out
