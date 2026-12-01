"""Train-fold OOF error diagnosis for L2 v2 best. Frozen 32 not scored."""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import cols_for  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO  # noqa: E402
from pipeline.l2_v2_gate import (  # noqa: E402
    _frozen_gbdt_params,
    _oof,
    build_train,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import matrix  # noqa: E402

TOP_FRAC = 0.1
BURIED_SASA_Z = 0.0
FAR_A = 8.0
FAR_B = 12.0
FAR_C = 20.0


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


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    arr = np.asarray(values, dtype=float)
    return float(np.median(arr))


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.mean(np.asarray(values, dtype=float)))


def _corr(a: list[float], b: list[float]) -> float | None:
    if len(a) < 3 or len(a) != len(b):
        return None
    x = np.asarray(a, dtype=float)
    y = np.asarray(b, dtype=float)
    if np.std(x) == 0.0 or np.std(y) == 0.0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def _dist(ax: float, ay: float, az: float, bx: float, by: float, bz: float) -> float:
    dx, dy, dz = ax - bx, ay - by, az - bz
    return float((dx * dx + dy * dy + dz * dz) ** 0.5)


def _nearest_center(x: float, y: float, z: float, centers: list[dict[str, Any]]) -> float | None:
    best = None
    for c in centers:
        try:
            d = _dist(x, y, z, float(c["x"]), float(c["y"]), float(c["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        if best is None or d < best:
            best = d
    return best


def _nearest_pos(x: float, y: float, z: float, pts: list[tuple[float, float, float]]) -> float | None:
    best = None
    for px, py, pz in pts:
        d = _dist(x, y, z, px, py, pz)
        if best is None or d < best:
            best = d
    return best


def _frac(n: int, d: int) -> float | None:
    if d == 0:
        return None
    return n / d


def _bin3(values: np.ndarray) -> np.ndarray:
    out = np.full(len(values), -1, dtype=int)
    finite = values[np.isfinite(values)]
    if finite.size < 12:
        return out
    q1, q2 = np.quantile(finite, [1.0 / 3.0, 2.0 / 3.0])
    for i, v in enumerate(values):
        if not np.isfinite(v):
            continue
        if v <= q1:
            out[i] = 0
        elif v <= q2:
            out[i] = 1
        else:
            out[i] = 2
    return out


def _fmt(v: Any, digits: int = 4) -> str:
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    try:
        return f"{float(v):.{digits}f}"
    except (TypeError, ValueError):
        return str(v)


def diagnose(pack: dict[str, Any], pred: np.ndarray) -> dict[str, Any]:
    rows: list[dict[str, Any]] = pack["rows"]
    genes: dict[str, dict[str, Any]] = pack["genes"]
    y = np.array([int(r["y"]) for r in rows], dtype=np.int32)
    n = len(rows)
    n_pos = int(y.sum())
    overall = auroc_auprc(y.tolist(), [None if not np.isfinite(p) else float(p) for p in pred])
    by_sym: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_sym[str(row["symbol"])].append(i)

    sasa = np.array([_finite(r.get("sasa")) if _finite(r.get("sasa")) is not None else np.nan for r in rows], dtype=float)
    sasa_z = np.array([_finite(r.get("sasa_z")) if _finite(r.get("sasa_z")) is not None else np.nan for r in rows], dtype=float)
    burial_z = np.array([_finite(r.get("burial_z")) if _finite(r.get("burial_z")) is not None else np.nan for r in rows], dtype=float)

    dist_lig = np.full(n, np.nan)
    dist_pos = np.full(n, np.nan)
    n_with_centers = 0
    n_centers = 0
    for symbol, idxs in by_sym.items():
        gene = genes.get(symbol) or {}
        centers = gene.get("ligand_centers_af") or []
        pts_pos: list[tuple[float, float, float]] = []
        coords: list[tuple[float, float, float] | None] = []
        for i in idxs:
            x, yv, z = rows[i].get("ca_x"), rows[i].get("ca_y"), rows[i].get("ca_z")
            try:
                xyz = (float(x), float(yv), float(z))
            except (TypeError, ValueError):
                xyz = None
            coords.append(xyz)
            if xyz is not None and int(rows[i]["y"]) == 1:
                pts_pos.append(xyz)
        if centers:
            n_with_centers += 1
            n_centers += len(centers)
        for local, i in enumerate(idxs):
            xyz = coords[local]
            if xyz is None:
                continue
            if centers:
                d = _nearest_center(xyz[0], xyz[1], xyz[2], centers)
                if d is not None:
                    dist_lig[i] = d
            others = [p for p in pts_pos if p != xyz] if int(rows[i]["y"]) == 1 else pts_pos
            d2 = _nearest_pos(xyz[0], xyz[1], xyz[2], others)
            if d2 is not None:
                dist_pos[i] = d2

    top_mask = np.zeros(n, dtype=bool)
    protein_rows: list[dict[str, Any]] = []
    fp_idx: list[int] = []
    tp_idx: list[int] = []
    fn_idx: list[int] = []
    tn_top_idx: list[int] = []
    for symbol, idxs in sorted(by_sym.items()):
        k = max(1, int(round(len(idxs) * TOP_FRAC)))
        k = min(k, len(idxs))
        order = sorted(idxs, key=lambda i: (-pred[i] if np.isfinite(pred[i]) else 1.0))
        top = set(order[:k])
        yy = np.array([int(rows[i]["y"]) for i in idxs], dtype=int)
        pp = np.array([pred[i] for i in idxs], dtype=float)
        rec = auroc_auprc(yy.tolist(), [None if not np.isfinite(p) else float(p) for p in pp])
        n_p = int(yy.sum())
        pos_frac = n_p / len(idxs) if idxs else None
        mean_all = _mean([float(pred[i]) for i in idxs if np.isfinite(pred[i])])
        mean_pos = _mean([float(pred[i]) for i in idxs if int(rows[i]["y"]) == 1 and np.isfinite(pred[i])])
        mean_neg = _mean([float(pred[i]) for i in idxs if int(rows[i]["y"]) == 0 and np.isfinite(pred[i])])
        n_fp = n_tp = n_fn = 0
        for i in idxs:
            if i in top:
                top_mask[i] = True
                if int(rows[i]["y"]) == 1:
                    tp_idx.append(i)
                    n_tp += 1
                else:
                    fp_idx.append(i)
                    n_fp += 1
            else:
                if int(rows[i]["y"]) == 1:
                    fn_idx.append(i)
                    n_fn += 1
                else:
                    tn_top_idx.append(i)
        protein_rows.append(
            {
                "symbol": symbol,
                "n": len(idxs),
                "n_pos": n_p,
                "pos_frac": pos_frac,
                "auprc": rec.get("auprc"),
                "auroc": rec.get("auroc"),
                "mean_p": mean_all,
                "mean_p_pos": mean_pos,
                "mean_p_neg": mean_neg,
                "n_top": k,
                "n_fp_top": n_fp,
                "n_tp_top": n_tp,
                "n_fn": n_fn,
                "top_precision": None if k == 0 else n_tp / k,
            }
        )

    def _slice_stats(idxs: list[int]) -> dict[str, Any]:
        if not idxs:
            return {"n": 0}
        sasa_v = [float(sasa[i]) for i in idxs if np.isfinite(sasa[i])]
        sasa_z_v = [float(sasa_z[i]) for i in idxs if np.isfinite(sasa_z[i])]
        burial_v = [float(burial_z[i]) for i in idxs if np.isfinite(burial_z[i])]
        lig_v = [float(dist_lig[i]) for i in idxs if np.isfinite(dist_lig[i])]
        pos_v = [float(dist_pos[i]) for i in idxs if np.isfinite(dist_pos[i])]
        n_buried = sum(1 for i in idxs if np.isfinite(sasa_z[i]) and sasa_z[i] <= BURIED_SASA_Z)
        n_sasa_z = sum(1 for i in idxs if np.isfinite(sasa_z[i]))
        n_far = {a: sum(1 for v in lig_v if v > a) for a in (FAR_A, FAR_B, FAR_C)}
        return {
            "n": len(idxs),
            "n_sasa": len(sasa_v),
            "median_sasa": _median(sasa_v),
            "median_sasa_z": _median(sasa_z_v),
            "median_burial_z": _median(burial_v),
            "frac_buried_sasa_z_le0": _frac(n_buried, n_sasa_z),
            "n_dist_lig": len(lig_v),
            "median_dist_lig": _median(lig_v),
            "mean_dist_lig": _mean(lig_v),
            "frac_dist_lig_gt8": _frac(n_far[FAR_A], len(lig_v)),
            "frac_dist_lig_gt12": _frac(n_far[FAR_B], len(lig_v)),
            "frac_dist_lig_gt20": _frac(n_far[FAR_C], len(lig_v)),
            "n_dist_pos": len(pos_v),
            "median_dist_pos": _median(pos_v),
        }

    neg_idx = [i for i in range(n) if int(rows[i]["y"]) == 0]
    pos_idx = [i for i in range(n) if int(rows[i]["y"]) == 1]
    stats = {
        "positives": _slice_stats(pos_idx),
        "negatives": _slice_stats(neg_idx),
        "top_fp": _slice_stats(fp_idx),
        "top_tp": _slice_stats(tp_idx),
        "fn": _slice_stats(fn_idx),
        "top_all": _slice_stats([i for i in range(n) if top_mask[i]]),
    }

    sasa_bins = _bin3(sasa_z)
    bin_rows = []
    for b, name in enumerate(("low_sasa_z_buried", "mid_sasa_z", "high_sasa_z_exposed")):
        mask = sasa_bins == b
        n_b = int(mask.sum())
        n_pos_b = int(y[mask].sum()) if n_b else 0
        n_fp_b = sum(1 for i in fp_idx if sasa_bins[i] == b)
        n_fn_b = sum(1 for i in fn_idx if sasa_bins[i] == b)
        rec = auroc_auprc(y[mask].tolist(), [None if not np.isfinite(p) else float(p) for p in pred[mask]]) if n_b else {}
        bin_rows.append(
            {
                "bin": name,
                "n": n_b,
                "n_pos": n_pos_b,
                "pos_rate": None if n_b == 0 else n_pos_b / n_b,
                "n_top_fp": n_fp_b,
                "n_fn": n_fn_b,
                "auprc": rec.get("auprc"),
                "auroc": rec.get("auroc"),
            }
        )

    pos_fracs = [r["pos_frac"] for r in protein_rows if r.get("pos_frac") is not None]
    auprcs = [r["auprc"] for r in protein_rows if r.get("auprc") is not None]
    mean_ps = [r["mean_p"] for r in protein_rows if r.get("mean_p") is not None]
    mean_negs = [r["mean_p_neg"] for r in protein_rows if r.get("mean_p_neg") is not None]
    pf_arr = np.array([float(r["pos_frac"]) for r in protein_rows if r.get("pos_frac") is not None], dtype=float)
    tert = np.quantile(pf_arr, [1.0 / 3.0, 2.0 / 3.0]) if pf_arr.size else [0.0, 0.0]
    strata = []
    for i, name in enumerate(("low_pos_frac", "mid_pos_frac", "high_pos_frac")):
        chosen = []
        for r in protein_rows:
            pf = r.get("pos_frac")
            if pf is None:
                continue
            if i == 0 and pf <= tert[0]:
                chosen.append(r)
            elif i == 1 and tert[0] < pf <= tert[1]:
                chosen.append(r)
            elif i == 2 and pf > tert[1]:
                chosen.append(r)
        ap = [float(r["auprc"]) for r in chosen if r.get("auprc") is not None]
        strata.append(
            {
                "bin": name,
                "n_proteins": len(chosen),
                "pos_frac_lo": None if not chosen else min(float(r["pos_frac"]) for r in chosen),
                "pos_frac_hi": None if not chosen else max(float(r["pos_frac"]) for r in chosen),
                "median_auprc": _median(ap),
                "mean_auprc": _mean(ap),
                "median_pos_frac": _median([float(r["pos_frac"]) for r in chosen]),
                "mean_top_precision": _mean([float(r["top_precision"]) for r in chosen if r.get("top_precision") is not None]),
            }
        )

    n_prot_auprc = [r for r in protein_rows if r.get("auprc") is not None]
    worst = sorted(n_prot_auprc, key=lambda r: float(r["auprc"]))[:8]
    best = sorted(n_prot_auprc, key=lambda r: -float(r["auprc"]))[:5]

    fp_buried = stats["top_fp"].get("frac_buried_sasa_z_le0")
    neg_buried = stats["negatives"].get("frac_buried_sasa_z_le0")
    fp_far8 = stats["top_fp"].get("frac_dist_lig_gt8")
    neg_far8 = stats["negatives"].get("frac_dist_lig_gt8")
    buried_enr = None if fp_buried is None or neg_buried in (None, 0) else fp_buried / neg_buried
    far_enr = None if fp_far8 is None or neg_far8 in (None, 0) else fp_far8 / neg_far8
    low_ap = strata[0].get("median_auprc")
    high_ap = strata[2].get("median_auprc")
    posfrac_gap = None if low_ap is None or high_ap is None else float(high_ap) - float(low_ap)
    corr_mean_posfrac = _corr(
        [float(r["mean_p"]) for r in protein_rows if r.get("mean_p") is not None and r.get("pos_frac") is not None],
        [float(r["pos_frac"]) for r in protein_rows if r.get("mean_p") is not None and r.get("pos_frac") is not None],
    )
    corr_auprc_posfrac = _corr(
        [float(r["auprc"]) for r in protein_rows if r.get("auprc") is not None and r.get("pos_frac") is not None],
        [float(r["pos_frac"]) for r in protein_rows if r.get("auprc") is not None and r.get("pos_frac") is not None],
    )
    cv_mean_neg = None
    if mean_negs and _mean(mean_negs) not in (None, 0):
        cv_mean_neg = float(np.std(mean_negs) / abs(float(_mean(mean_negs))))

    scores = {
        "far_fp": far_enr if far_enr is not None else 0.0,
        "buried_fp": buried_enr if buried_enr is not None else 0.0,
        "pos_frac_auprc": abs(posfrac_gap) if posfrac_gap is not None else 0.0,
        "scale_cv": cv_mean_neg or 0.0,
    }
    # Dominant class: compare far-FP share vs buried-FP share vs prevalence/scale.
    # Use absolute FP composition, not only enrichment vs negatives.
    fp_far_share = stats["top_fp"].get("frac_dist_lig_gt8")
    fp_buried_share = stats["top_fp"].get("frac_buried_sasa_z_le0")
    dominant = "undetermined"
    reasons = []
    if fp_far_share is not None and fp_far_share >= 0.5:
        dominant = "false_positives_far_from_known_pockets"
        reasons.append(f"top10% FP median dist to ligand center {_fmt(stats['top_fp'].get('median_dist_lig'))} A; frac>8A={_fmt(fp_far_share)}")
    if fp_buried_share is not None and fp_buried_share >= 0.5 and (fp_far_share is None or fp_buried_share > fp_far_share):
        dominant = "false_positives_on_buried_internal_residues"
        reasons.append(f"top10% FP frac sasa_z<=0 = {_fmt(fp_buried_share)} vs negatives {_fmt(neg_buried)}")
    if posfrac_gap is not None and abs(posfrac_gap) >= 0.05 and (fp_far_share is None or fp_far_share < 0.5) and (fp_buried_share is None or fp_buried_share < 0.5):
        dominant = "proteins_with_high_or_low_positive_rate"
        reasons.append(f"median AUPRC high-pos-frac minus low-pos-frac = {_fmt(posfrac_gap)}")
    if dominant == "undetermined":
        if fp_far_share is not None and (fp_buried_share is None or fp_far_share >= fp_buried_share):
            dominant = "false_positives_far_from_known_pockets"
            reasons.append(f"largest FP share is far-from-pocket ({_fmt(fp_far_share)}) vs buried ({_fmt(fp_buried_share)})")
        elif fp_buried_share is not None:
            dominant = "false_positives_on_buried_internal_residues"
            reasons.append(f"largest FP share is buried ({_fmt(fp_buried_share)})")
    if corr_mean_posfrac is not None and abs(corr_mean_posfrac) < 0.15 and cv_mean_neg is not None and cv_mean_neg > 0.25:
        reasons.append(f"protein-mean OOF on negatives CV={_fmt(cv_mean_neg)}; corr(mean_p, pos_frac)={_fmt(corr_mean_posfrac)} (scale mismatch present but not the main FP mass)")

    n_top = len(fp_idx) + len(tp_idx)
    return {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "official_test_used": False,
        "baseline_id": "seq+struct+zscore+search",
        "n": n,
        "n_proteins": len(by_sym),
        "n_pos": n_pos,
        "pos_rate": n_pos / n if n else None,
        "oof_metrics": overall,
        "n_proteins_with_ligand_centers": n_with_centers,
        "n_ligand_centers": n_centers,
        "top_frac": TOP_FRAC,
        "n_top": n_top,
        "n_top_fp": len(fp_idx),
        "n_top_tp": len(tp_idx),
        "n_fn": len(fn_idx),
        "top_precision": None if n_top == 0 else len(tp_idx) / n_top,
        "top_recall": None if n_pos == 0 else len(tp_idx) / n_pos,
        "slices": stats,
        "sasa_z_tertiles": bin_rows,
        "protein_pos_frac_tertiles": strata,
        "corr_protein_mean_p_vs_pos_frac": corr_mean_posfrac,
        "corr_protein_auprc_vs_pos_frac": corr_auprc_posfrac,
        "cv_protein_mean_p_neg": cv_mean_neg,
        "median_protein_auprc": _median(auprcs),
        "mean_protein_auprc": _mean(auprcs),
        "enrichment_fp_buried_vs_neg": buried_enr,
        "enrichment_fp_far8_vs_neg": far_enr,
        "auprc_gap_high_minus_low_pos_frac": posfrac_gap,
        "dominant_error": dominant,
        "dominant_reasons": reasons,
        "scores_for_dominance": scores,
        "worst_proteins_by_auprc": worst,
        "best_proteins_by_auprc": best,
        "n_proteins_auprc_defined": len(n_prot_auprc),
        "note": "Train proteins only. Frozen 32 not scored. fpocket/P2Rank not used. Numbers from this OOF plus results/l2_v2_*.json counts.",
    }


def _write_txt(doc: dict[str, Any], v2_gate: dict[str, Any], v2_pocket: dict[str, Any]) -> str:
    base = ((v2_gate.get("candidates") or [{}])[-1] if v2_gate.get("best_id") is None else next((c for c in v2_gate.get("candidates") or [] if c.get("id") == v2_gate.get("best_id")), {}))
    stored_auprc = ((base.get("metrics") or {}).get("auprc"))
    pocket_best = (v2_pocket.get("landfall_best") or {})
    pocket_evo = (v2_pocket.get("landfall_l2_evo_0_1") or {})
    s = doc["slices"]
    lines = [
        "L2 v3 diagnosis of current OOF errors",
        "Train proteins only. Frozen 32 not scored. Research/teaching only.",
        "",
        "Sources",
        f"- results/l2_v2_gate.json best_id={v2_gate.get('best_id')} stored AUPRC={_fmt(stored_auprc, 6)} n={v2_gate.get('n')} n_proteins={v2_gate.get('n_proteins')} n_pos={v2_gate.get('n_pos')}",
        f"- results/l2_v2_pocket_train.json center hits evo {pocket_evo.get('n_proteins_with_center_hit')}/{pocket_evo.get('n_proteins')} best {pocket_best.get('n_proteins_with_center_hit')}/{pocket_best.get('n_proteins')}",
        f"- this run OOF of seq+struct+zscore+search: AUROC={_fmt(doc['oof_metrics'].get('auroc'), 6)} AUPRC={_fmt(doc['oof_metrics'].get('auprc'), 6)} n={doc['n']} n_pos={doc['n_pos']}",
        "",
        "Dominant error class",
        f"- {doc['dominant_error']}",
    ]
    for r in doc.get("dominant_reasons") or []:
        lines.append(f"- {r}")
    lines += [
        "",
        "Operating point = per-protein top 10% OOF (same top_frac as pocket clustering)",
        f"- n_top={doc['n_top']} FP={doc['n_top_fp']} TP={doc['n_top_tp']} FN={doc['n_fn']} precision={_fmt(doc['top_precision'])} recall={_fmt(doc['top_recall'])}",
        f"- proteins with ligand_centers_af: {doc['n_proteins_with_ligand_centers']}/{doc['n_proteins']} n_centers={doc['n_ligand_centers']}",
        "",
        "Low accessibility / internal residues (sasa_z <= 0 = buried relative to the protein)",
        f"- positives  n={s['positives']['n']} median_sasa={_fmt(s['positives'].get('median_sasa'))} median_sasa_z={_fmt(s['positives'].get('median_sasa_z'))} frac_buried={_fmt(s['positives'].get('frac_buried_sasa_z_le0'))}",
        f"- negatives  n={s['negatives']['n']} median_sasa={_fmt(s['negatives'].get('median_sasa'))} median_sasa_z={_fmt(s['negatives'].get('median_sasa_z'))} frac_buried={_fmt(s['negatives'].get('frac_buried_sasa_z_le0'))}",
        f"- top10% FP  n={s['top_fp']['n']} median_sasa={_fmt(s['top_fp'].get('median_sasa'))} median_sasa_z={_fmt(s['top_fp'].get('median_sasa_z'))} frac_buried={_fmt(s['top_fp'].get('frac_buried_sasa_z_le0'))} enrichment_vs_neg={_fmt(doc.get('enrichment_fp_buried_vs_neg'))}",
        f"- top10% TP  n={s['top_tp']['n']} median_sasa={_fmt(s['top_tp'].get('median_sasa'))} median_sasa_z={_fmt(s['top_tp'].get('median_sasa_z'))} frac_buried={_fmt(s['top_tp'].get('frac_buried_sasa_z_le0'))}",
        f"- FN         n={s['fn']['n']} median_sasa={_fmt(s['fn'].get('median_sasa'))} median_sasa_z={_fmt(s['fn'].get('median_sasa_z'))} frac_buried={_fmt(s['fn'].get('frac_buried_sasa_z_le0'))}",
        "",
        "Distance to known ligand centers (AlphaFold-mapped ligand_centers_af)",
        f"- positives  median_dist={_fmt(s['positives'].get('median_dist_lig'))} mean={_fmt(s['positives'].get('mean_dist_lig'))} frac>8A={_fmt(s['positives'].get('frac_dist_lig_gt8'))} >12A={_fmt(s['positives'].get('frac_dist_lig_gt12'))} >20A={_fmt(s['positives'].get('frac_dist_lig_gt20'))} n={s['positives'].get('n_dist_lig')}",
        f"- negatives  median_dist={_fmt(s['negatives'].get('median_dist_lig'))} mean={_fmt(s['negatives'].get('mean_dist_lig'))} frac>8A={_fmt(s['negatives'].get('frac_dist_lig_gt8'))} >12A={_fmt(s['negatives'].get('frac_dist_lig_gt12'))} >20A={_fmt(s['negatives'].get('frac_dist_lig_gt20'))} n={s['negatives'].get('n_dist_lig')}",
        f"- top10% FP  median_dist={_fmt(s['top_fp'].get('median_dist_lig'))} mean={_fmt(s['top_fp'].get('mean_dist_lig'))} frac>8A={_fmt(s['top_fp'].get('frac_dist_lig_gt8'))} >12A={_fmt(s['top_fp'].get('frac_dist_lig_gt12'))} >20A={_fmt(s['top_fp'].get('frac_dist_lig_gt20'))} n={s['top_fp'].get('n_dist_lig')} enrichment>8A_vs_neg={_fmt(doc.get('enrichment_fp_far8_vs_neg'))}",
        f"- top10% TP  median_dist={_fmt(s['top_tp'].get('median_dist_lig'))} frac>8A={_fmt(s['top_tp'].get('frac_dist_lig_gt8'))}",
        f"- FN         median_dist={_fmt(s['fn'].get('median_dist_lig'))} frac>8A={_fmt(s['fn'].get('frac_dist_lig_gt8'))}",
        f"- top10% FP median dist to nearest positive residue={_fmt(s['top_fp'].get('median_dist_pos'))} A (n={s['top_fp'].get('n_dist_pos')})",
        "",
        "sasa_z tertiles (this OOF)",
    ]
    for b in doc["sasa_z_tertiles"]:
        lines.append(
            f"- {b['bin']} n={b['n']} n_pos={b['n_pos']} pos_rate={_fmt(b.get('pos_rate'))} AUPRC={_fmt(b.get('auprc'))} top10%_FP={b['n_top_fp']} FN={b['n_fn']}"
        )
    lines += [
        "",
        "Between-protein scale and prevalence",
        f"- n proteins with AUPRC={doc['n_proteins_auprc_defined']} median per-protein AUPRC={_fmt(doc.get('median_protein_auprc'))} mean={_fmt(doc.get('mean_protein_auprc'))} pooled AUPRC={_fmt(doc['oof_metrics'].get('auprc'))}",
        f"- corr(protein mean OOF, pos_frac)={_fmt(doc.get('corr_protein_mean_p_vs_pos_frac'))}",
        f"- corr(protein AUPRC, pos_frac)={_fmt(doc.get('corr_protein_auprc_vs_pos_frac'))}",
        f"- CV of protein-mean OOF on negatives={_fmt(doc.get('cv_protein_mean_p_neg'))}",
        f"- AUPRC gap high-pos-frac tertile minus low={_fmt(doc.get('auprc_gap_high_minus_low_pos_frac'))}",
    ]
    for b in doc["protein_pos_frac_tertiles"]:
        lines.append(
            f"- {b['bin']} n_prot={b['n_proteins']} pos_frac={_fmt(b.get('pos_frac_lo'))}..{_fmt(b.get('pos_frac_hi'))} median_AUPRC={_fmt(b.get('median_auprc'))} mean_AUPRC={_fmt(b.get('mean_auprc'))} mean_top_precision={_fmt(b.get('mean_top_precision'))}"
        )
    lines += ["", "Lowest per-protein AUPRC (up to 8)"]
    for r in doc["worst_proteins_by_auprc"]:
        lines.append(
            f"- {r['symbol']} n={r['n']} n_pos={r['n_pos']} pos_frac={_fmt(r.get('pos_frac'))} AUPRC={_fmt(r.get('auprc'))} AUROC={_fmt(r.get('auroc'))} mean_p={_fmt(r.get('mean_p'))}"
        )
    lines += [
        "",
        "Limits",
        "- OOF was recomputed; stored v2 AUPRC is listed for comparison, not copied as this-run OOF.",
        "- Missing features were left as NaN. fpocket/P2Rank are not features.",
        "- Research/teaching only. Not a clinical conclusion.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    ensure_dirs()
    params = _frozen_gbdt_params()
    print({"stage": "build", "params": params}, flush=True)
    pack = build_train()
    rows = pack["rows"]
    y = np.array([int(r["y"]) for r in rows], dtype=np.int32)
    groups = np.array([r["symbol"] for r in rows])
    extra = cols_for(seq=True, struct=True, zscore=True)
    cols = list(L2_EVO) + extra
    leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    x = matrix(rows, cols)
    print({"stage": "oof", "n": len(rows), "n_proteins": len(pack["train_symbols"]), "n_features": len(cols)}, flush=True)
    pred, fold_params = _oof(x, y, groups, params=params, search=True)
    print({"stage": "diagnose", "fold_params": fold_params}, flush=True)
    doc = diagnose(pack, pred)
    v2_gate = json.loads((RESULTS / "l2_v2_gate.json").read_text(encoding="utf-8"))
    v2_pocket = json.loads((RESULTS / "l2_v2_pocket_train.json").read_text(encoding="utf-8"))
    text = _write_txt(doc, v2_gate, v2_pocket)
    (RESULTS / "l2_v3_diagnosis.txt").write_text(text, encoding="utf-8")
    slim = {k: doc[k] for k in doc if k not in {"worst_proteins_by_auprc", "best_proteins_by_auprc"}}
    slim["worst_proteins_by_auprc"] = doc["worst_proteins_by_auprc"]
    slim["best_proteins_by_auprc"] = doc["best_proteins_by_auprc"]
    slim["fold_params"] = fold_params
    (RESULTS / "l2_v3_diagnosis.json").write_text(json.dumps(slim, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(text, flush=True)
    print({"dominant": doc["dominant_error"], "auprc": doc["oof_metrics"].get("auprc")}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
