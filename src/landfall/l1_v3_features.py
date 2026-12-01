"""L1 v3 unlabeled ESM ensemble / masked-marginal / mut-spec / 8Å structure features.

Missing stays None; never filled with 0. AlphaMissense is not a feature.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from landfall.evo import AA, esm_llr
from landfall.l2_v3_features import residue_mean_llr

N_AA = len(AA)
AA_INDEX = {a: i for i, a in enumerate(AA)}
NB_RADIUS = 8.0
PCA_DIM = 16

ENSEMBLE_FEATURES = [
    "esm_llr_150",
    "esm_llr_150_missing",
    "esm_llr_ens_mean",
    "esm_llr_ens_diff",
    "esm_llr_ens_missing",
    "esm_llr_1v",
    "esm_llr_1v_missing",
]

MM_FEATURES = [
    "esm_mm_llr",
    "esm_mm_wt_logp",
    "esm_mm_mut_logp",
    "esm_mm_missing",
]

MUTSPEC_FEATURES = [
    "esm_mut_logp",
    "esm_p_wt",
    "esm_p_mut",
    "esm_aa20_llr",
    "esm_mutspec_missing",
]

STRUCT_FEATURES = [
    "cons_nb8_mean",
    "cons_nb8_max",
    "cons_nb8_missing",
    "esm_llr_nb8_mean",
    "esm_llr_nb8_max",
    "esm_llr_nb8_missing",
]


def _empty_ensemble() -> dict[str, float | None]:
    return {
        "esm_llr_150": None,
        "esm_llr_150_missing": 1.0,
        "esm_llr_ens_mean": None,
        "esm_llr_ens_diff": None,
        "esm_llr_ens_missing": 1.0,
        "esm_llr_1v": None,
        "esm_llr_1v_missing": 1.0,
    }


def _empty_mm() -> dict[str, float | None]:
    return {
        "esm_mm_llr": None,
        "esm_mm_wt_logp": None,
        "esm_mm_mut_logp": None,
        "esm_mm_missing": 1.0,
    }


def _empty_mutspec() -> dict[str, float | None]:
    return {
        "esm_mut_logp": None,
        "esm_p_wt": None,
        "esm_p_mut": None,
        "esm_aa20_llr": None,
        "esm_mutspec_missing": 1.0,
    }


def _empty_struct() -> dict[str, float | None]:
    return {
        "cons_nb8_mean": None,
        "cons_nb8_max": None,
        "cons_nb8_missing": 1.0,
        "esm_llr_nb8_mean": None,
        "esm_llr_nb8_max": None,
        "esm_llr_nb8_missing": 1.0,
    }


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


def _logp_row(cache: dict[str, Any] | None, pos: int) -> list[float] | None:
    if not cache:
        return None
    idx = int(pos) - 1
    rows = cache.get("logp") or []
    if 0 <= idx < len(rows):
        row = rows[idx]
        if row and len(row) >= N_AA:
            return row
    positions = cache.get("positions") or {}
    row = positions.get(str(int(pos))) or positions.get(int(pos))
    if row and len(row) >= N_AA:
        return row
    return None


def site_model_llr(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> float | None:
    rec = esm_llr(_logp_row(cache, pos), wt, mut)
    val = rec.get("esm_llr")
    return None if val is None else float(val)


def ensemble_features(
    llr_650: float | None,
    llr_150: float | None,
    llr_1v: float | None,
) -> dict[str, float | None]:
    """Mean/diff of available model llrs. Missing stays None; missing flags are 0/1."""
    out = _empty_ensemble()
    if llr_150 is not None:
        out["esm_llr_150"] = float(llr_150)
        out["esm_llr_150_missing"] = 0.0
    if llr_1v is not None:
        out["esm_llr_1v"] = float(llr_1v)
        out["esm_llr_1v_missing"] = 0.0
    present = [v for v in (llr_650, llr_150, llr_1v) if v is not None]
    if present:
        out["esm_llr_ens_mean"] = float(sum(present) / len(present))
        out["esm_llr_ens_missing"] = 0.0
    if llr_650 is not None and llr_150 is not None:
        out["esm_llr_ens_diff"] = float(llr_650) - float(llr_150)
    return out


def site_ensemble(
    cache_650: dict[str, Any] | None,
    cache_150: dict[str, Any] | None,
    cache_1v: dict[str, Any] | None,
    pos: int,
    wt: str,
    mut: str,
) -> dict[str, float | None]:
    return ensemble_features(
        site_model_llr(cache_650, pos, wt, mut),
        site_model_llr(cache_150, pos, wt, mut),
        site_model_llr(cache_1v, pos, wt, mut),
    )


def site_masked_marginal(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    rec = esm_llr(_logp_row(cache, pos), wt, mut)
    if rec.get("esm_missing") == 1.0 or rec.get("esm_llr") is None:
        return _empty_mm()
    return {
        "esm_mm_llr": rec.get("esm_llr"),
        "esm_mm_wt_logp": rec.get("esm_wt_logp"),
        "esm_mm_mut_logp": rec.get("esm_mut_logp"),
        "esm_mm_missing": 0.0,
    }


def mutspec_from_logp(logp_row: list[float] | None, wt: str, mut: str) -> dict[str, float | None]:
    """Mutation-specific scores from one unmasked (or masked) 20-AA logp row."""
    empty = _empty_mutspec()
    if not logp_row or wt not in AA_INDEX or mut not in AA_INDEX or len(logp_row) < N_AA:
        return empty
    i_wt = AA_INDEX[wt]
    i_mut = AA_INDEX[mut]
    try:
        vals = [float(logp_row[i]) for i in range(N_AA)]
    except (TypeError, ValueError):
        return empty
    if any(v != v for v in vals):
        return empty
    wt_lp = vals[i_wt]
    mut_lp = vals[i_mut]
    peak = max(vals)
    expv = [math.exp(v - peak) for v in vals]
    z = float(sum(expv))
    if z <= 0:
        return empty
    p_wt = expv[i_wt] / z
    p_mut = expv[i_mut] / z
    if p_wt <= 0 or p_mut <= 0:
        return empty
    return {
        "esm_mut_logp": mut_lp,
        "esm_p_wt": p_wt,
        "esm_p_mut": p_mut,
        "esm_aa20_llr": math.log(p_mut) - math.log(p_wt),
        "esm_mutspec_missing": 0.0,
    }


def site_mutspec(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    return mutspec_from_logp(_logp_row(cache, pos), wt, mut)


def _nb8_stats(picked: list[float]) -> tuple[float | None, float | None, float]:
    if not picked:
        return None, None, 1.0
    return float(sum(picked) / len(picked)), float(max(picked)), 0.0


def neighborhood_8a(
    coords: np.ndarray,
    cons: np.ndarray,
    esm_llr_vals: np.ndarray,
) -> list[dict[str, float | None]]:
    """CA neighbors within 8Å, excluding self. Empty neighborhood -> None + missing=1."""
    n = coords.shape[0]
    out = [_empty_struct() for _ in range(n)]
    if n == 0:
        return out
    r2 = NB_RADIUS * NB_RADIUS
    finite_c = np.isfinite(coords).all(axis=1)
    for i in range(n):
        if not finite_c[i]:
            continue
        cons_nb: list[float] = []
        llr_nb: list[float] = []
        dxyz = coords - coords[i]
        dist2 = np.einsum("ij,ij->i", dxyz, dxyz)
        for j in range(n):
            if i == j or not finite_c[j] or dist2[j] > r2:
                continue
            if np.isfinite(cons[j]):
                cons_nb.append(float(cons[j]))
            if np.isfinite(esm_llr_vals[j]):
                llr_nb.append(float(esm_llr_vals[j]))
        rec = out[i]
        rec["cons_nb8_mean"], rec["cons_nb8_max"], rec["cons_nb8_missing"] = _nb8_stats(cons_nb)
        rec["esm_llr_nb8_mean"], rec["esm_llr_nb8_max"], rec["esm_llr_nb8_missing"] = _nb8_stats(llr_nb)
    return out


def protein_nb8_index(
    trace: list[dict[str, Any]] | None,
    cons_by_pos: dict[int, float | None],
    logp: list[list[float]] | None,
) -> dict[int, dict[str, float | None]]:
    """Per-residue 8Å aggregates keyed by 1-indexed UniProt position."""
    if not trace:
        return {}
    coords = []
    cons = []
    llrs = []
    positions: list[int] = []
    for atom in trace:
        try:
            pos = int(atom["pos"])
            xyz = (float(atom["x"]), float(atom["y"]), float(atom["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        positions.append(pos)
        coords.append(xyz)
        c = _finite(cons_by_pos.get(pos))
        cons.append(np.nan if c is None else c)
        wt = str(atom.get("aa") or "")
        row = None
        if logp and 0 <= pos - 1 < len(logp):
            row = logp[pos - 1]
        llr = residue_mean_llr(row, wt)
        llrs.append(np.nan if llr is None else float(llr))
    if not positions:
        return {}
    recs = neighborhood_8a(
        np.asarray(coords, dtype=np.float64),
        np.asarray(cons, dtype=np.float64),
        np.asarray(llrs, dtype=np.float64),
    )
    return {pos: rec for pos, rec in zip(positions, recs)}


def site_struct(index: dict[int, dict[str, float | None]] | None, pos: int) -> dict[str, float | None]:
    if not index:
        return _empty_struct()
    rec = index.get(int(pos))
    return dict(rec) if rec else _empty_struct()


class ProteinV3Index:
    """Per-protein L1 v3 caches so MSA/ESM/structure tables are built once."""

    def __init__(
        self,
        *,
        esm_650: dict[str, Any] | None = None,
        esm_150: dict[str, Any] | None = None,
        esm_1v: dict[str, Any] | None = None,
        esm_mm: dict[str, Any] | None = None,
        msa: dict[str, Any] | None = None,
        trace: list[dict[str, Any]] | None = None,
    ):
        self.esm_650 = esm_650
        self.esm_150 = esm_150
        self.esm_1v = esm_1v
        self.esm_mm = esm_mm
        cons_by_pos: dict[int, float | None] = {}
        if msa:
            cons = msa.get("cons") or []
            for i, val in enumerate(cons):
                cons_by_pos[i + 1] = _finite(val)
        logp = (esm_650 or {}).get("logp") if esm_650 else None
        self._nb8 = protein_nb8_index(trace, cons_by_pos, logp)

    def ensemble(self, pos: int, wt: str, mut: str) -> dict[str, float | None]:
        return site_ensemble(self.esm_650, self.esm_150, self.esm_1v, pos, wt, mut)

    def masked_marginal(self, pos: int, wt: str, mut: str) -> dict[str, float | None]:
        return site_masked_marginal(self.esm_mm, pos, wt, mut)

    def mutspec(self, pos: int, wt: str, mut: str) -> dict[str, float | None]:
        return site_mutspec(self.esm_650, pos, wt, mut)

    def struct(self, pos: int) -> dict[str, float | None]:
        return site_struct(self._nb8, pos)
