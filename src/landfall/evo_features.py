"""L1 v2 MSA profile and extra ESM features. Missing stays None; never filled with 0."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from landfall.evo import AA

GAP_CODES = set("-X*.")
N_AA = len(AA)
AA_INDEX = {a: i for i, a in enumerate(AA)}
PSEUDO_ALPHA = 5.0
BG = 1.0 / N_AA
LOG_BG = math.log(BG)

PROFILE_FEATURES = [
    "msa_lo_wt",
    "msa_lo_mut",
    "msa_lo_diff",
    "msa_profile_entropy",
    "msa_neff",
    "msa_profile_missing",
]

ESM_EXTRA_FEATURES = [
    "esm_entropy",
    "esm_llr_win3_mean",
    "esm_llr_win3_min",
    "esm_llr_win7_mean",
    "esm_llr_win7_min",
    "esm_llr_z_protein",
    "esm_mut_rank",
    "esm_extra_missing",
]


def _empty_profile() -> dict[str, float | None]:
    return {
        "msa_lo_wt": None,
        "msa_lo_mut": None,
        "msa_lo_diff": None,
        "msa_profile_entropy": None,
        "msa_neff": None,
        "msa_profile_missing": 1.0,
    }


def _empty_esm_extra() -> dict[str, float | None]:
    return {
        "esm_entropy": None,
        "esm_llr_win3_mean": None,
        "esm_llr_win3_min": None,
        "esm_llr_win7_mean": None,
        "esm_llr_win7_min": None,
        "esm_llr_z_protein": None,
        "esm_mut_rank": None,
        "esm_extra_missing": 1.0,
    }


def rectangular_msa(columns: list[str] | None, n_homologs: int | None = None) -> np.ndarray:
    """Query-centric pileup as (n_seq, L) codes 0..19; 255 = gap. Hits ordered; missing coverage padded right."""
    if not columns:
        return np.zeros((0, 0), dtype=np.uint8)
    max_len = max(len(col) for col in columns)
    n_seq = max(max_len, 1 + max(0, int(n_homologs or 0)))
    length = len(columns)
    msa = np.full((n_seq, length), 255, dtype=np.uint8)
    for i, col in enumerate(columns):
        for j, ch in enumerate(col):
            if j >= n_seq:
                break
            idx = AA_INDEX.get(ch)
            if idx is not None:
                msa[j, i] = idx
    return msa


def henikoff_weights(msa: np.ndarray) -> np.ndarray:
    """Henikoff 1994 position-based weights; rows sum to 1. Gaps ignored. Empty MSA -> empty array."""
    if msa.size == 0:
        return np.zeros(0, dtype=np.float64)
    n_seq, length = msa.shape
    weights = np.zeros(n_seq, dtype=np.float64)
    for i in range(length):
        col = msa[:, i]
        valid = col < N_AA
        if not np.any(valid):
            continue
        aa = col[valid]
        uniques, counts = np.unique(aa, return_counts=True)
        n_types = int(uniques.size)
        count_of = np.zeros(N_AA, dtype=np.int32)
        count_of[uniques] = counts
        weights[valid] += 1.0 / (n_types * count_of[aa].astype(np.float64))
    total = float(weights.sum())
    if total <= 0:
        has_res = (msa < N_AA).any(axis=1)
        weights = has_res.astype(np.float64)
        total = float(weights.sum())
    if total > 0:
        weights = weights / total
    return weights


def column_profile(msa_col: np.ndarray, weights: np.ndarray, *, alpha: float = PSEUDO_ALPHA) -> tuple[np.ndarray, float, float] | None:
    """Weighted frequencies + Dirichlet pseudocounts. Returns (log-odds[20], entropy, n_eff) or None."""
    if msa_col.size == 0 or weights.size != msa_col.size:
        return None
    valid = msa_col < N_AA
    if int(valid.sum()) < 2:
        return None
    observed = weights[valid]
    aa = msa_col[valid]
    w_sum = float(observed.sum())
    if w_sum <= 0:
        return None
    w_aa = np.zeros(N_AA, dtype=np.float64)
    np.add.at(w_aa, aa, observed)
    freq = w_aa / w_sum
    w2 = float(np.square(observed).sum())
    n_eff = (w_sum * w_sum) / w2 if w2 > 0 else 1.0
    probs = (n_eff * freq + alpha * BG) / (n_eff + alpha)
    probs = np.clip(probs, 1e-12, 1.0)
    probs = probs / probs.sum()
    log_odds = np.log(probs) - LOG_BG
    entropy = float(-np.sum(probs * np.log(probs)))
    return log_odds, entropy, float(n_eff)


def site_msa_profile(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    """log-odds(wt/mut), difference, entropy, n_eff from a Swiss-Prot column pileup."""
    empty = _empty_profile()
    if not cache or wt not in AA_INDEX or mut not in AA_INDEX:
        return empty
    columns = cache.get("columns")
    if not columns:
        return empty
    idx = int(pos) - 1
    if idx < 0 or idx >= len(columns):
        return empty
    msa = rectangular_msa(columns, cache.get("n_homologs"))
    if msa.size == 0 or idx >= msa.shape[1]:
        return empty
    weights = henikoff_weights(msa)
    rec = column_profile(msa[:, idx], weights)
    if rec is None:
        return empty
    log_odds, entropy, n_eff = rec
    lo_wt = float(log_odds[AA_INDEX[wt]])
    lo_mut = float(log_odds[AA_INDEX[mut]])
    return {
        "msa_lo_wt": lo_wt,
        "msa_lo_mut": lo_mut,
        "msa_lo_diff": lo_wt - lo_mut,
        "msa_profile_entropy": entropy,
        "msa_neff": n_eff,
        "msa_profile_missing": 0.0,
    }


def _logp_array(cache: dict[str, Any] | None) -> np.ndarray | None:
    if not cache:
        return None
    rows = cache.get("logp") or []
    if not rows:
        return None
    out = np.full((len(rows), N_AA), np.nan, dtype=np.float64)
    for i, row in enumerate(rows):
        if not row or len(row) < N_AA:
            continue
        out[i, :] = np.asarray(row[:N_AA], dtype=np.float64)
    return out


def _entropy_row(logp_row: np.ndarray) -> float | None:
    if logp_row.shape[0] < N_AA or np.any(~np.isfinite(logp_row[:N_AA])):
        return None
    probs = np.exp(logp_row[:N_AA] - np.max(logp_row[:N_AA]))
    z = float(probs.sum())
    if z <= 0:
        return None
    probs = probs / z
    probs = np.clip(probs, 1e-12, 1.0)
    return float(-np.sum(probs * np.log(probs)))


def _llr_row(logp_row: np.ndarray, i_wt: int, i_mut: int) -> float | None:
    if logp_row.shape[0] < N_AA:
        return None
    wt_lp = float(logp_row[i_wt])
    mut_lp = float(logp_row[i_mut])
    if not math.isfinite(wt_lp) or not math.isfinite(mut_lp):
        return None
    return mut_lp - wt_lp


def _window_llr(logp: np.ndarray, pos0: int, i_wt: int, i_mut: int, radius: int) -> tuple[float | None, float | None]:
    vals: list[float] = []
    n = logp.shape[0]
    for j in range(pos0 - radius, pos0 + radius + 1):
        if j < 0 or j >= n:
            continue
        val = _llr_row(logp[j], i_wt, i_mut)
        if val is not None:
            vals.append(val)
    if not vals:
        return None, None
    return float(sum(vals) / len(vals)), float(min(vals))


def _protein_z(logp: np.ndarray, pos0: int, i_wt: int, i_mut: int) -> float | None:
    vals: list[float] = []
    for j in range(logp.shape[0]):
        val = _llr_row(logp[j], i_wt, i_mut)
        if val is not None:
            vals.append(val)
    if len(vals) < 2:
        return None
    arr = np.asarray(vals, dtype=np.float64)
    sd = float(arr.std(ddof=1))
    this = _llr_row(logp[pos0], i_wt, i_mut)
    if this is None:
        return None
    if sd == 0.0:
        return 0.0
    return float((this - float(arr.mean())) / sd)


def _mut_rank(logp_row: np.ndarray, i_mut: int) -> float | None:
    if logp_row.shape[0] < N_AA or not math.isfinite(float(logp_row[i_mut])):
        return None
    if np.any(~np.isfinite(logp_row[:N_AA])):
        return None
    mut_lp = float(logp_row[i_mut])
    return float(1 + int(np.sum(logp_row[:N_AA] > mut_lp)))


def _esm_extra_from_array(logp: np.ndarray | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    empty = _empty_esm_extra()
    if logp is None or wt not in AA_INDEX or mut not in AA_INDEX:
        return empty
    idx = int(pos) - 1
    if idx < 0 or idx >= logp.shape[0]:
        return empty
    i_wt = AA_INDEX[wt]
    i_mut = AA_INDEX[mut]
    ent = _entropy_row(logp[idx])
    rank = _mut_rank(logp[idx], i_mut)
    if ent is None or rank is None or _llr_row(logp[idx], i_wt, i_mut) is None:
        return empty
    win3_mean, win3_min = _window_llr(logp, idx, i_wt, i_mut, 3)
    win7_mean, win7_min = _window_llr(logp, idx, i_wt, i_mut, 7)
    z_prot = _protein_z(logp, idx, i_wt, i_mut)
    return {
        "esm_entropy": ent,
        "esm_llr_win3_mean": win3_mean,
        "esm_llr_win3_min": win3_min,
        "esm_llr_win7_mean": win7_mean,
        "esm_llr_win7_min": win7_min,
        "esm_llr_z_protein": z_prot,
        "esm_mut_rank": rank,
        "esm_extra_missing": 0.0,
    }


def site_esm_extra(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    """ESM entropy, windowed llr, protein z-score of llr, and mut rank. Uses this protein only."""
    if not cache:
        return _empty_esm_extra()
    return _esm_extra_from_array(_logp_array(cache), pos, wt, mut)


class ProteinEvoIndex:
    """Per-protein cache so Henikoff weights and ESM logp are built once."""

    def __init__(self, msa_cache: dict[str, Any] | None, esm_cache: dict[str, Any] | None):
        self.msa_cache = msa_cache
        self.esm_cache = esm_cache
        self._msa = None
        self._weights = None
        self._profiles: list[tuple[np.ndarray, float, float] | None] | None = None
        self._logp = None
        if msa_cache and msa_cache.get("columns"):
            self._msa = rectangular_msa(msa_cache.get("columns"), msa_cache.get("n_homologs"))
            if self._msa.size:
                self._weights = henikoff_weights(self._msa)
                self._profiles = [column_profile(self._msa[:, i], self._weights) for i in range(self._msa.shape[1])]
        if esm_cache:
            self._logp = _logp_array(esm_cache)

    def msa_profile(self, pos: int, wt: str, mut: str) -> dict[str, float | None]:
        empty = _empty_profile()
        if self._profiles is None or wt not in AA_INDEX or mut not in AA_INDEX:
            return empty
        idx = int(pos) - 1
        if idx < 0 or idx >= len(self._profiles):
            return empty
        rec = self._profiles[idx]
        if rec is None:
            return empty
        log_odds, entropy, n_eff = rec
        lo_wt = float(log_odds[AA_INDEX[wt]])
        lo_mut = float(log_odds[AA_INDEX[mut]])
        return {
            "msa_lo_wt": lo_wt,
            "msa_lo_mut": lo_mut,
            "msa_lo_diff": lo_wt - lo_mut,
            "msa_profile_entropy": entropy,
            "msa_neff": n_eff,
            "msa_profile_missing": 0.0,
        }

    def esm_extra(self, pos: int, wt: str, mut: str) -> dict[str, float | None]:
        return _esm_extra_from_array(self._logp, pos, wt, mut)
