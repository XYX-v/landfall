"""L3 v3 label cleaning, weights, and conflict diagnostics. Missing stays None."""

from __future__ import annotations

import math
from collections import defaultdict
from typing import Any, Iterable

LOG10_5 = math.log10(5.0)
LOG10_10 = 1.0
LOG10_20 = math.log10(20.0)
SEED = 20261201
N_BOOT = 200


def delta_pchembl(row: dict[str, Any]) -> float | None:
    wt = row.get("wt_pchembl")
    mut = row.get("mutant_pchembl")
    if wt is None or mut is None:
        return None
    try:
        return float(wt) - float(mut)
    except (TypeError, ValueError):
        return None


def is_threshold_edge(delta: float | None, *, lo: float = LOG10_5, hi: float = LOG10_20) -> bool:
    if delta is None:
        return False
    return float(lo) <= float(delta) <= float(hi)


def y_from_delta(delta: float | None, *, thresh: float = LOG10_10) -> int | None:
    if delta is None:
        return None
    return 1 if float(delta) >= float(thresh) else 0


def mut_key(row: dict[str, Any]) -> tuple[str, str]:
    return (str(row.get("accession") or ""), str(row.get("mutation") or ""))


def mut_mol_key(row: dict[str, Any]) -> tuple[str, str, Any]:
    return (str(row.get("accession") or ""), str(row.get("mutation") or ""), row.get("molregno"))


def assay_key(row: dict[str, Any]) -> tuple[str, str, Any, str]:
    return (
        str(row.get("accession") or ""),
        str(row.get("mutation") or ""),
        row.get("molregno"),
        str(row.get("standard_type") or ""),
    )


def scaffold_mol_key(row: dict[str, Any]) -> tuple[str, str, str]:
    return (str(row.get("accession") or ""), str(row.get("mutation") or ""), str(row.get("scaffold") or ""))


def _median(vals: list[float]) -> float:
    xs = sorted(vals)
    n = len(xs)
    mid = n // 2
    if n % 2:
        return float(xs[mid])
    return 0.5 * (xs[mid - 1] + xs[mid])


def group_deltas(rows: Iterable[dict[str, Any]], key_fn) -> dict[Any, list[tuple[int, float]]]:
    out: dict[Any, list[tuple[int, float]]] = defaultdict(list)
    for i, row in enumerate(rows):
        d = delta_pchembl(row)
        if d is None:
            continue
        out[key_fn(row)].append((i, d))
    return dict(out)


def straddling(deltas: list[float], *, thresh: float = LOG10_10) -> bool:
    if len(deltas) < 2:
        return False
    return min(deltas) < thresh <= max(deltas)


def summarize_pair_conflicts(rows: list[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    deltas = [delta_pchembl(r) for r in rows]
    n_edge = sum(1 for d in deltas if is_threshold_edge(d))
    n_clear_pos = sum(1 for d in deltas if d is not None and d >= LOG10_20)
    n_clear_neg = sum(1 for d in deltas if d is not None and d < LOG10_5)
    n_below = sum(1 for d in deltas if d is not None and d < LOG10_10)
    n_pos = sum(int(r.get("y") or 0) for r in rows)

    by_mut = group_deltas(rows, mut_key)
    by_mut_mol = group_deltas(rows, mut_mol_key)
    by_assay = group_deltas(rows, assay_key)
    by_scaf = group_deltas(rows, scaffold_mol_key)

    mut_multi = {k: v for k, v in by_mut.items() if len(v) >= 2}
    mut_mixed = {k: v for k, v in mut_multi.items() if straddling([d for _, d in v])}
    mol_multi = {k: v for k, v in by_mut_mol.items() if len(v) >= 2}
    mol_mixed = {k: v for k, v in mol_multi.items() if straddling([d for _, d in v])}
    assay_multi = {k: v for k, v in by_assay.items() if len(v) >= 2}
    assay_mixed = {k: v for k, v in assay_multi.items() if straddling([d for _, d in v])}

    types_by_mol: dict[Any, set[str]] = defaultdict(set)
    y_by_mol_type: dict[Any, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    docs_by_mol: dict[Any, set[Any]] = defaultdict(set)
    target_types = defaultdict(int)
    for row in rows:
        k = mut_mol_key(row)
        t = str(row.get("standard_type") or "")
        types_by_mol[k].add(t)
        docs_by_mol[k].add(row.get("doc_id"))
        y_by_mol_type[k][t].add(int(row.get("y") or 0))
        target_types[str(row.get("target_type") or "")] += 1

    n_mol_multi_type = sum(1 for ts in types_by_mol.values() if len(ts) >= 2)
    n_ki_ic50 = 0
    n_ki_ic50_disagree = 0
    for k, ts in types_by_mol.items():
        if "Ki" in ts and "IC50" in ts:
            n_ki_ic50 += 1
            ys_ki = y_by_mol_type[k].get("Ki") or set()
            ys_ic = y_by_mol_type[k].get("IC50") or set()
            if ys_ki and ys_ic and (min(ys_ki | ys_ic) != max(ys_ki | ys_ic)):
                n_ki_ic50_disagree += 1

    n_mol_multi_doc = sum(1 for ds in docs_by_mol.values() if len({d for d in ds if d is not None}) >= 2)

    scaf_multi_mol: dict[tuple[str, str, str], set[Any]] = defaultdict(set)
    for row in rows:
        scaf_multi_mol[scaffold_mol_key(row)].add(row.get("molregno"))
    n_scaf_multi = sum(1 for mols in scaf_multi_mol.values() if len(mols) >= 2)
    n_scaf_mixed = 0
    for k, items in by_scaf.items():
        mols = scaf_multi_mol.get(k) or set()
        if len(mols) >= 2 and straddling([d for _, d in items]):
            n_scaf_mixed += 1

    edge_in_mixed_mol = 0
    mixed_mol_edge_only = 0
    for items in mol_mixed.values():
        ds = [d for _, d in items]
        n_e = sum(1 for d in ds if is_threshold_edge(d))
        if n_e:
            edge_in_mixed_mol += 1
        if all(is_threshold_edge(d) for d in ds):
            mixed_mol_edge_only += 1

    # mutation mixed-y is mostly compound SAR if each (mut,mol) is internally consistent
    n_mut_mixed_but_mol_consistent = 0
    for k, items in mut_mixed.items():
        mols = {mut_mol_key(rows[i]) for i, _ in items}
        if len(mols) < 2:
            continue
        consistent = True
        for mk in mols:
            ds = [d for _, d in (by_mut_mol.get(mk) or [])]
            if straddling(ds):
                consistent = False
                break
        if consistent:
            n_mut_mixed_but_mol_consistent += 1

    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n - n_pos,
        "n_edge_5_to_20x": n_edge,
        "frac_edge_5_to_20x": None if n == 0 else n_edge / n,
        "n_clear_pos_ge20x": n_clear_pos,
        "n_clear_neg_lt5x": n_clear_neg,
        "n_below_10x": n_below,
        "n_mutation_groups": len(by_mut),
        "n_mutation_ge2": len(mut_multi),
        "n_mutation_y_mixed": len(mut_mixed),
        "frac_mutation_mixed_of_ge2": None if not mut_multi else len(mut_mixed) / len(mut_multi),
        "n_mutation_mixed_mol_internally_consistent": n_mut_mixed_but_mol_consistent,
        "n_mut_mol_groups": len(by_mut_mol),
        "n_mut_mol_ge2_rows": len(mol_multi),
        "n_mut_mol_y_mixed": len(mol_mixed),
        "n_mut_mol_mixed_with_any_edge": edge_in_mixed_mol,
        "n_mut_mol_mixed_all_edge": mixed_mol_edge_only,
        "n_assay_groups": len(by_assay),
        "n_assay_ge2_rows": len(assay_multi),
        "n_assay_y_mixed": len(assay_mixed),
        "n_mut_mol_multi_standard_type": n_mol_multi_type,
        "n_mut_mol_ki_and_ic50": n_ki_ic50,
        "n_mut_mol_ki_ic50_disagree": n_ki_ic50_disagree,
        "n_mut_mol_multi_doc": n_mol_multi_doc,
        "n_scaffold_multi_molregno": n_scaf_multi,
        "n_scaffold_multi_mol_y_mixed": n_scaf_mixed,
        "target_types": dict(target_types),
        "note": (
            "v2 40.7% is mixed y on the same accession+mutation across compounds. "
            "That is compound-specific SAR unless the same mut+mol also disagrees. "
            "Edge = log10 fold-change in [log10(5), log10(20)] i.e. 5–20× around the 10× cut."
        ),
    }


def median_logfc_by_assay(rows: list[dict[str, Any]]) -> dict[Any, dict[str, Any]]:
    by_assay = group_deltas(rows, assay_key)
    out: dict[Any, dict[str, Any]] = {}
    for key, items in by_assay.items():
        ds = [d for _, d in items]
        med = _median(ds)
        out[key] = {
            "n": len(ds),
            "median_delta": med,
            "min_delta": min(ds),
            "max_delta": max(ds),
            "y_median": y_from_delta(med),
            "straddle": straddling(ds),
            "idxs": [i for i, _ in items],
        }
    return out


def training_keep_A(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Drop cross-threshold conflicts for training; median logFC within assay type."""
    assay = median_logfc_by_assay(rows)
    mol_ys: dict[Any, set[int]] = defaultdict(set)
    mol_straddle = set()
    for key, rec in assay.items():
        mk = (key[0], key[1], key[2])
        if rec["straddle"]:
            mol_straddle.add(mk)
        if rec["y_median"] is not None:
            mol_ys[mk].add(int(rec["y_median"]))
    cross_type = {mk for mk, ys in mol_ys.items() if len(ys) >= 2}
    y_train: list[int | None] = [None] * len(rows)
    keep = [False] * len(rows)
    dropped_straddle = 0
    dropped_cross_type = 0
    n_relabel = 0
    for key, rec in assay.items():
        mk = (key[0], key[1], key[2])
        drop = rec["straddle"] or mk in cross_type
        if rec["straddle"]:
            dropped_straddle += rec["n"]
        elif mk in cross_type:
            dropped_cross_type += rec["n"]
        if drop:
            continue
        y_med = rec["y_median"]
        for i in rec["idxs"]:
            keep[i] = True
            y_train[i] = y_med
            if int(rows[i].get("y") or 0) != int(y_med):
                n_relabel += 1
    return {
        "keep": keep,
        "y_train": y_train,
        "n_keep": int(sum(keep)),
        "n_drop": int(len(rows) - sum(keep)),
        "n_drop_assay_straddle": dropped_straddle,
        "n_drop_cross_type": dropped_cross_type,
        "n_relabel_vs_original": n_relabel,
        "n_assay_straddle_groups": int(sum(1 for r in assay.values() if r["straddle"])),
        "n_mut_mol_cross_type": len(cross_type),
    }


def sample_weights_C(
    rows: list[dict[str, Any]],
    *,
    floor: float = 0.15,
    extra_spread: list[float] | None = None,
) -> list[float]:
    """Edge records (near 10×) get low weight. Far from the cut → 1. Missing delta → floor."""
    weights: list[float] = []
    for i, row in enumerate(rows):
        d = delta_pchembl(row)
        if d is None:
            w = float(floor)
        else:
            dist = abs(float(d) - LOG10_10)
            # |Δp−1|≥0.3 ↔ outside 5–20× → full weight
            w = float(floor) + (1.0 - float(floor)) * min(1.0, dist / (LOG10_10 - LOG10_5))
        if extra_spread is not None and i < len(extra_spread) and extra_spread[i] is not None:
            sp = float(extra_spread[i])
            if sp >= 1.0:
                w *= 0.35
            elif sp >= 0.3:
                w *= 0.7
        weights.append(max(0.05, min(1.0, w)))
    return weights


def mutation_aggregate_target(rows: list[dict[str, Any]]) -> list[float]:
    """Mean original y per accession+mutation, broadcast to compounds."""
    by_mut: dict[tuple[str, str], list[int]] = defaultdict(list)
    keys = [mut_key(r) for r in rows]
    for key, row in zip(keys, rows):
        by_mut[key].append(int(row.get("y") or 0))
    mean_y = {k: (sum(v) / len(v) if v else 0.0) for k, v in by_mut.items()}
    return [float(mean_y[k]) for k in keys]


def clean_subset_mask(
    rows: list[dict[str, Any]],
    *,
    per_doc_straddle: list[bool] | None = None,
    high_spread: list[bool] | None = None,
) -> dict[str, Any]:
    """Drop edge, mut-mol conflicts, non-SINGLE PROTEIN, optional per-doc/spread flags."""
    assay = median_logfc_by_assay(rows)
    straddle_idx = set()
    for rec in assay.values():
        if rec["straddle"]:
            straddle_idx.update(rec["idxs"])
    mol_mixed_idx = set()
    by_mol = group_deltas(rows, mut_mol_key)
    for items in by_mol.values():
        if straddling([d for _, d in items]):
            mol_mixed_idx.update(i for i, _ in items)

    keep = []
    reasons = {
        "edge_5_20x": 0,
        "mut_mol_conflict": 0,
        "assay_straddle": 0,
        "not_single_protein": 0,
        "per_doc_straddle": 0,
        "high_replicate_spread": 0,
    }
    for i, row in enumerate(rows):
        flags = []
        d = delta_pchembl(row)
        if is_threshold_edge(d):
            flags.append("edge_5_20x")
        if i in mol_mixed_idx:
            flags.append("mut_mol_conflict")
        if i in straddle_idx:
            flags.append("assay_straddle")
        if str(row.get("target_type") or "") != "SINGLE PROTEIN":
            flags.append("not_single_protein")
        if per_doc_straddle is not None and i < len(per_doc_straddle) and per_doc_straddle[i]:
            flags.append("per_doc_straddle")
        if high_spread is not None and i < len(high_spread) and high_spread[i]:
            flags.append("high_replicate_spread")
        for f in flags:
            reasons[f] += 1
        keep.append(not flags)
    n_keep = int(sum(keep))
    n_pos = int(sum(int(rows[i]["y"]) for i in range(len(rows)) if keep[i]))
    return {
        "keep": keep,
        "n_keep": n_keep,
        "n_drop": len(rows) - n_keep,
        "n_pos_keep": n_pos,
        "n_neg_keep": n_keep - n_pos,
        "frac_keep": None if not rows else n_keep / len(rows),
        "drop_reasons": reasons,
        "definition": (
            "keep if not (5–20× edge) and not same-mut-mol y-conflict and "
            "not assay-type straddle and target_type=SINGLE PROTEIN"
            + (" and not per-doc straddle" if per_doc_straddle is not None else "")
            + (" and not mutant replicate spread>=1" if high_spread is not None else "")
        ),
    }


def volume_scores(rows: list[dict[str, Any]]) -> list[float]:
    from landfall.l3_chembl import rule_score

    out: list[float] = []
    for row in rows:
        v = row.get("delta_volume")
        if v is not None:
            try:
                out.append(abs(float(v)))
                continue
            except (TypeError, ValueError):
                pass
        out.append(float(rule_score(row, kind="volume") or 0.0))
    return out
