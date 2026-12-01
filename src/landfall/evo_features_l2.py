"""L2 v2 neighborhood / z-score features. Missing stays None; never filled with 0."""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Iterable

SEQ_WINDOW_FEATURES = [
    "esm_wt_logp_win3_mean",
    "esm_wt_logp_win3_min",
    "cons_win3_mean",
    "cons_win3_max",
    "esm_wt_logp_win7_mean",
    "esm_wt_logp_win7_min",
    "cons_win7_mean",
    "cons_win7_max",
]

STRUCT_NB_FEATURES = [
    "esm_wt_logp_nb8_mean",
    "esm_wt_logp_nb8_max",
    "cons_nb8_mean",
    "cons_nb8_max",
]

ZSCORE_FEATURES = [
    "esm_wt_logp_z",
    "cons_z",
]


def _finite(value: Any) -> float | None:
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:  # NaN
        return None
    return number


def _reduce(values: list[float], how: str) -> float | None:
    if not values:
        return None
    if how == "mean":
        return float(sum(values) / len(values))
    if how == "min":
        return float(min(values))
    if how == "max":
        return float(max(values))
    raise ValueError(f"unknown reduction {how}")


def window_aggregate(by_pos: dict[int, float | None], pos: int, radius: int, how: str) -> float | None:
    """Inclusive sequence window [pos-radius, pos+radius]. Skip missing; empty -> None."""
    picked: list[float] = []
    for other in range(pos - radius, pos + radius + 1):
        val = _finite(by_pos.get(other))
        if val is not None:
            picked.append(val)
    return _reduce(picked, how)


def structure_aggregate(
    rows: list[dict[str, Any]],
    index: int,
    key: str,
    *,
    radius: float = 8.0,
    how: str,
) -> float | None:
    """CA neighbors within radius Å, excluding self. Skip missing; empty -> None."""
    center = rows[index]
    cx, cy, cz = center.get("ca_x"), center.get("ca_y"), center.get("ca_z")
    if cx is None or cy is None or cz is None:
        return None
    try:
        cx, cy, cz = float(cx), float(cy), float(cz)
    except (TypeError, ValueError):
        return None
    r2 = float(radius) * float(radius)
    picked: list[float] = []
    for j, other in enumerate(rows):
        if j == index:
            continue
        ox, oy, oz = other.get("ca_x"), other.get("ca_y"), other.get("ca_z")
        if ox is None or oy is None or oz is None:
            continue
        try:
            dx = float(ox) - cx
            dy = float(oy) - cy
            dz = float(oz) - cz
        except (TypeError, ValueError):
            continue
        if dx * dx + dy * dy + dz * dz > r2:
            continue
        val = _finite(other.get(key))
        if val is not None:
            picked.append(val)
    return _reduce(picked, how)


def protein_zscore(values: Iterable[Any]) -> list[float | None]:
    """Per-protein z-score. Missing input or <2 finite values -> None, never 0."""
    raw = list(values)
    finite: list[float] = []
    for value in raw:
        number = _finite(value)
        if number is not None:
            finite.append(number)
    if len(finite) < 2:
        return [None] * len(raw)
    mu = sum(finite) / len(finite)
    var = sum((v - mu) ** 2 for v in finite) / len(finite)
    sd = var ** 0.5
    if sd == 0.0:
        return [None if _finite(v) is None else 0.0 for v in raw]
    out: list[float | None] = []
    for value in raw:
        number = _finite(value)
        out.append(None if number is None else (number - mu) / sd)
    return out


def _groups(rows: list[dict[str, Any]]) -> dict[str, list[int]]:
    by: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by[str(row.get("symbol") or row.get("uniprot") or "")].append(i)
    return by


def attach_sequence_neighborhood(rows: list[dict[str, Any]], *, windows: tuple[int, ...] = (3, 7)) -> list[dict[str, Any]]:
    for idxs in _groups(rows).values():
        esm: dict[int, float | None] = {}
        cons: dict[int, float | None] = {}
        for i in idxs:
            pos = int(rows[i]["protein_pos"])
            esm[pos] = _finite(rows[i].get("esm_wt_logp"))
            cons[pos] = _finite(rows[i].get("cons"))
        for i in idxs:
            pos = int(rows[i]["protein_pos"])
            for radius in windows:
                rows[i][f"esm_wt_logp_win{radius}_mean"] = window_aggregate(esm, pos, radius, "mean")
                rows[i][f"esm_wt_logp_win{radius}_min"] = window_aggregate(esm, pos, radius, "min")
                rows[i][f"cons_win{radius}_mean"] = window_aggregate(cons, pos, radius, "mean")
                rows[i][f"cons_win{radius}_max"] = window_aggregate(cons, pos, radius, "max")
    return rows


def attach_structure_neighborhood(rows: list[dict[str, Any]], *, radius: float = 8.0) -> list[dict[str, Any]]:
    r2 = float(radius) * float(radius)
    for idxs in _groups(rows).values():
        coords: list[tuple[float, float, float] | None] = []
        esm_vals: list[float | None] = []
        cons_vals: list[float | None] = []
        for i in idxs:
            x, y, z = rows[i].get("ca_x"), rows[i].get("ca_y"), rows[i].get("ca_z")
            try:
                coords.append((float(x), float(y), float(z)))
            except (TypeError, ValueError):
                coords.append(None)
            esm_vals.append(_finite(rows[i].get("esm_wt_logp")))
            cons_vals.append(_finite(rows[i].get("cons")))
        n = len(idxs)
        esm_lists: list[list[float]] = [[] for _ in range(n)]
        cons_lists: list[list[float]] = [[] for _ in range(n)]
        for a in range(n):
            ca = coords[a]
            if ca is None:
                continue
            for b in range(a + 1, n):
                cb = coords[b]
                if cb is None:
                    continue
                dx, dy, dz = ca[0] - cb[0], ca[1] - cb[1], ca[2] - cb[2]
                if dx * dx + dy * dy + dz * dz > r2:
                    continue
                if esm_vals[b] is not None:
                    esm_lists[a].append(esm_vals[b])
                if esm_vals[a] is not None:
                    esm_lists[b].append(esm_vals[a])
                if cons_vals[b] is not None:
                    cons_lists[a].append(cons_vals[b])
                if cons_vals[a] is not None:
                    cons_lists[b].append(cons_vals[a])
        for local, i in enumerate(idxs):
            rows[i]["esm_wt_logp_nb8_mean"] = _reduce(esm_lists[local], "mean")
            rows[i]["esm_wt_logp_nb8_max"] = _reduce(esm_lists[local], "max")
            rows[i]["cons_nb8_mean"] = _reduce(cons_lists[local], "mean")
            rows[i]["cons_nb8_max"] = _reduce(cons_lists[local], "max")
    return rows


def attach_protein_zscores(rows: list[dict[str, Any]], keys: tuple[str, ...] = ("esm_wt_logp", "cons")) -> list[dict[str, Any]]:
    for idxs in _groups(rows).values():
        for key in keys:
            zs = protein_zscore(rows[i].get(key) for i in idxs)
            for i, z in zip(idxs, zs):
                rows[i][f"{key}_z"] = z
    return rows


def attach_l2_v2_features(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    attach_sequence_neighborhood(rows)
    attach_structure_neighborhood(rows)
    attach_protein_zscores(rows)
    return rows


def cols_for(*, seq: bool = False, struct: bool = False, zscore: bool = False) -> list[str]:
    out: list[str] = []
    if seq:
        out.extend(SEQ_WINDOW_FEATURES)
    if struct:
        out.extend(STRUCT_NB_FEATURES)
    if zscore:
        out.extend(ZSCORE_FEATURES)
    return out
