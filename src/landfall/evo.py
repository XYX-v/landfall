"""ESM wild-type marginal scores. One unmasked forward pass; no per-site masking."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

AA = "ACDEFGHIKLMNPQRSTVWY"
MAX_AA = 1022
WINDOW_STEP = 512


def windows(length: int, *, max_aa: int = MAX_AA, step: int = WINDOW_STEP) -> list[tuple[int, int]]:
    """Inclusive-exclusive [start, end) windows covering 0..length."""
    if length <= 0:
        return []
    if length <= max_aa:
        return [(0, length)]
    starts = list(range(0, length - max_aa + 1, step))
    last = length - max_aa
    if starts[-1] != last:
        starts.append(last)
    return [(s, s + max_aa) for s in starts]


def window_for_position(pos0: int, spans: list[tuple[int, int]]) -> int:
    """Index of the window whose center is closest to pos0."""
    best_i = 0
    best_d = None
    for i, (a, b) in enumerate(spans):
        if pos0 < a or pos0 >= b:
            continue
        center = (a + b - 1) / 2.0
        d = abs(pos0 - center)
        if best_d is None or d < best_d:
            best_d = d
            best_i = i
    return best_i


def esm_llr(logp_row: list[float] | None, wt: str, mut: str, *, aa: str = AA) -> dict[str, float | None]:
    """logp(mut) - logp(wt). Missing if the row or residue is not among the 20 amino acids."""
    empty = {"esm_llr": None, "esm_wt_logp": None, "esm_mut_logp": None, "esm_missing": 1.0}
    if not logp_row or wt not in aa or mut not in aa:
        return empty
    if len(logp_row) < len(aa):
        return empty
    i_wt = aa.index(wt)
    i_mut = aa.index(mut)
    wt_lp = logp_row[i_wt]
    mut_lp = logp_row[i_mut]
    if wt_lp is None or mut_lp is None:
        return empty
    return {
        "esm_llr": float(mut_lp) - float(wt_lp),
        "esm_wt_logp": float(wt_lp),
        "esm_mut_logp": float(mut_lp),
        "esm_missing": 0.0,
    }


def residue_wt_logp(logp_row: list[float] | None, wt: str, *, aa: str = AA) -> float | None:
    if not logp_row or wt not in aa or len(logp_row) < len(aa):
        return None
    return float(logp_row[aa.index(wt)])


def load_esm_cache(path: Path) -> dict[str, Any] | None:
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def site_esm(cache: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    if not cache:
        return esm_llr(None, wt, mut)
    rows = cache.get("logp") or []
    idx = pos - 1
    row = rows[idx] if 0 <= idx < len(rows) else None
    return esm_llr(row, wt, mut)
