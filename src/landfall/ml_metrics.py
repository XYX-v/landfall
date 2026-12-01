"""Classification metrics. Values are computed from arrays; never hard-coded."""

from __future__ import annotations

from typing import Any, Iterable

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score


def _clean(y: Iterable[Any], p: Iterable[Any]) -> tuple[np.ndarray, np.ndarray]:
    yt = []
    pr = []
    for a, b in zip(y, p):
        if a is None or b is None:
            continue
        try:
            yt.append(int(a))
            pr.append(float(b))
        except (TypeError, ValueError):
            continue
    return np.asarray(yt), np.asarray(pr, dtype=float)


def auroc_auprc(y: Iterable[Any], p: Iterable[Any]) -> dict[str, float | None | int]:
    yt, pr = _clean(y, p)
    n = int(yt.size)
    n_pos = int(yt.sum()) if n else 0
    n_neg = n - n_pos
    if n < 2 or n_pos == 0 or n_neg == 0:
        return {"n": n, "n_pos": n_pos, "n_neg": n_neg, "auroc": None, "auprc": None}
    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "auroc": float(roc_auc_score(yt, pr)),
        "auprc": float(average_precision_score(yt, pr)),
    }


def paired_delta_ci(
    y: Iterable[Any],
    p_base: Iterable[Any],
    p_new: Iterable[Any],
    *,
    n_boot: int = 200,
    seed: int = 20261201,
    metric: str = "auroc",
) -> dict[str, Any]:
    """Bootstrap CI for metric(new) - metric(base) on the same rows. Rows with any missing score are dropped."""
    yt: list[int] = []
    a: list[float] = []
    b: list[float] = []
    for label, base, new in zip(y, p_base, p_new):
        if label is None or base is None or new is None:
            continue
        try:
            yt.append(int(label))
            a.append(float(base))
            b.append(float(new))
        except (TypeError, ValueError):
            continue
    y_arr = np.asarray(yt)
    a_arr = np.asarray(a, dtype=float)
    b_arr = np.asarray(b, dtype=float)
    base_m = auroc_auprc(y_arr, a_arr)
    new_m = auroc_auprc(y_arr, b_arr)
    key = "auroc" if metric == "auroc" else "auprc"
    delta = None if base_m[key] is None or new_m[key] is None else float(new_m[key]) - float(base_m[key])
    n = y_arr.size
    rng = np.random.default_rng(seed)
    diffs: list[float] = []
    if n >= 8 and delta is not None:
        for _ in range(n_boot):
            idx = rng.integers(0, n, size=n)
            rec_a = auroc_auprc(y_arr[idx], a_arr[idx])
            rec_b = auroc_auprc(y_arr[idx], b_arr[idx])
            if rec_a[key] is None or rec_b[key] is None:
                continue
            diffs.append(float(rec_b[key]) - float(rec_a[key]))
    ci = None
    if len(diffs) >= 20:
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        ci = [float(lo), float(hi)]
    return {
        "n": n,
        "metric": key,
        "base": base_m,
        "new": new_m,
        "delta": delta,
        "delta_ci": ci,
        "n_boot": n_boot if diffs else 0,
        "passed": bool(delta is not None and delta >= 0.01 and ci is not None and ci[0] > 0),
    }


def bootstrap_ci(
    y: Iterable[Any],
    p: Iterable[Any],
    *,
    n_boot: int = 200,
    seed: int = 0,
) -> dict[str, Any]:
    yt, pr = _clean(y, p)
    point = auroc_auprc(yt, pr)
    rng = np.random.default_rng(seed)
    aurocs: list[float] = []
    auprcs: list[float] = []
    n = yt.size
    if n < 8 or point["auroc"] is None:
        return {**point, "auroc_ci": None, "auprc_ci": None, "n_boot": 0}
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        rec = auroc_auprc(yt[idx], pr[idx])
        if rec["auroc"] is not None:
            aurocs.append(float(rec["auroc"]))
        if rec["auprc"] is not None:
            auprcs.append(float(rec["auprc"]))
    def _ci(vals: list[float]) -> list[float] | None:
        if len(vals) < 20:
            return None
        lo, hi = np.percentile(vals, [2.5, 97.5])
        return [float(lo), float(hi)]
    return {**point, "auroc_ci": _ci(aurocs), "auprc_ci": _ci(auprcs), "n_boot": n_boot}


def calibration_points(y: Iterable[Any], p: Iterable[Any], n_bins: int = 8) -> list[dict[str, float]]:
    yt, pr = _clean(y, p)
    if yt.size < n_bins:
        return []
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    out = []
    for i in range(n_bins):
        mask = (pr >= bins[i]) & (pr < bins[i + 1] if i < n_bins - 1 else pr <= bins[i + 1])
        if not np.any(mask):
            continue
        out.append(
            {
                "bin_left": float(bins[i]),
                "bin_right": float(bins[i + 1]),
                "mean_pred": float(pr[mask].mean()),
                "frac_pos": float(yt[mask].mean()),
                "n": int(mask.sum()),
            }
        )
    return out


def brier_score(y: Iterable[Any], p: Iterable[Any]) -> float | None:
    yt, pr = _clean(y, p)
    if yt.size < 2:
        return None
    return float(np.mean((pr - yt) ** 2))


def per_group_metrics(rows: list[dict[str, Any]], *, score_key: str, group_key: str = "symbol") -> list[dict[str, Any]]:
    groups = sorted({str(r.get(group_key)) for r in rows if r.get(group_key) is not None})
    out: list[dict[str, Any]] = []
    for group in groups:
        subset = [r for r in rows if str(r.get(group_key)) == group]
        rec = auroc_auprc([r.get("y") for r in subset], [r.get(score_key) for r in subset])
        rec["group"] = group
        rec["n_labelled"] = len(subset)
        out.append(rec)
    return out


def summarize_repeats(recs: list[dict[str, Any]]) -> dict[str, Any]:
    aurocs = [float(r["auroc"]) for r in recs if r.get("auroc") is not None]
    auprcs = [float(r["auprc"]) for r in recs if r.get("auprc") is not None]
    def _stats(vals: list[float]) -> dict[str, float | None]:
        if not vals:
            return {"mean": None, "std": None, "n": 0}
        arr = np.asarray(vals, dtype=float)
        return {"mean": float(arr.mean()), "std": float(arr.std(ddof=1)) if arr.size > 1 else 0.0, "n": int(arr.size)}
    return {"auroc": _stats(aurocs), "auprc": _stats(auprcs), "repeats": recs}


def fail_cases(rows: list[dict[str, Any]], *, score_key: str, n: int = 20) -> list[dict[str, Any]]:
    scored = []
    for row in rows:
        y = row.get("y")
        p = row.get(score_key)
        if y is None or p is None:
            continue
        err = abs(float(y) - float(p))
        kind = "fp" if int(y) == 0 and float(p) >= 0.5 else "fn" if int(y) == 1 and float(p) < 0.5 else "ok"
        if kind == "ok":
            continue
        scored.append({**{k: row.get(k) for k in ("symbol", "uniprot", "protein_pos", "aa_ref", "aa_alt", "clinvar_id", "y")}, "p": float(p), "error": err, "kind": kind})
    scored.sort(key=lambda r: -r["error"])
    return scored[:n]
