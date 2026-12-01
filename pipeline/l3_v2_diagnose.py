"""L3 v2 train-fold diagnosis. Frozen 55 test proteins are not scored."""

from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import MUT_FEATURES, rule_score  # noqa: E402
from landfall.l3_v2_features import SMALL_MUT, attach_protein_ranks  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from pipeline.l3_v2_data import (  # noqa: E402
    SEED,
    build_ligand_index,
    chembl_replicate_noise,
    frozen_test_accessions,
    load_train_rows,
    matrix,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402

GBDT = {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120, "min_samples_leaf": 8}


def _volume(rows: list[dict[str, Any]]) -> np.ndarray:
    return np.array([float(rule_score(r, kind="volume") or 0.0) for r in rows], dtype=float)


def _oof_gbdt(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> np.ndarray:
    oof = np.full(len(y), np.nan)
    clf_kw = dict(
        random_state=SEED,
        max_depth=GBDT["max_depth"],
        learning_rate=GBDT["learning_rate"],
        max_iter=GBDT["max_iter"],
        min_samples_leaf=GBDT["min_samples_leaf"],
    )
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups):
        if len(set(y[tr].tolist())) < 2:
            continue
        clf = HistGradientBoostingClassifier(**clf_kw)
        clf.fit(x[tr], y[tr])
        oof[te] = clf.predict_proba(x[te])[:, 1]
    return oof


def _logreg_oof(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> np.ndarray:
    oof = np.full(len(y), np.nan)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups):
        if len(set(y[tr].tolist())) < 2:
            continue
        miss_tr = np.isnan(x[tr]).astype(float)
        miss_te = np.isnan(x[te]).astype(float)
        med = np.nanmedian(x[tr], axis=0)
        med = np.where(np.isnan(med), np.nan, med)
        use = np.isfinite(med)
        if not np.any(use):
            continue
        filled_tr = np.where(np.isnan(x[tr][:, use]), med[use], x[tr][:, use])
        filled_te = np.where(np.isnan(x[te][:, use]), med[use], x[te][:, use])
        stacked_tr = np.hstack([filled_tr, miss_tr[:, use]])
        stacked_te = np.hstack([filled_te, miss_te[:, use]])
        scaler = StandardScaler()
        tr_s = scaler.fit_transform(stacked_tr)
        te_s = scaler.transform(stacked_te)
        clf = LogisticRegression(penalty="l2", C=0.5, class_weight="balanced", max_iter=800, random_state=SEED)
        clf.fit(tr_s, y[tr])
        oof[te] = clf.predict_proba(te_s)[:, 1]
    return oof


def _counts(rows: list[dict[str, Any]]) -> dict[str, Any]:
    y = [int(r["y"]) for r in rows]
    acc = [str(r.get("accession") or "") for r in rows]
    mols = [r.get("molregno") for r in rows]
    scaf = [str(r.get("scaffold") or "") for r in rows]
    muts = [str(r.get("mutation") or "") for r in rows]
    docs = [r.get("doc_id") for r in rows]
    types = Counter(str(r.get("standard_type") or "") for r in rows)
    per_acc = Counter(acc)
    top_acc = per_acc.most_common(8)
    n_pos_by_acc = Counter(a for a, r in zip(acc, rows) if int(r["y"]) == 1)
    n = len(rows)
    n_pos = int(sum(y))
    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n - n_pos,
        "prevalence": None if n == 0 else n_pos / n,
        "n_proteins": len(set(acc)),
        "n_molregno": len({m for m in mols if m is not None}),
        "n_scaffolds": len({s for s in scaf if s and s != "NA"}),
        "n_mutations": len(set(zip(acc, muts))),
        "n_docs": len({d for d in docs if d is not None}),
        "n_standard_types": dict(types),
        "grouping": "official product = UniProt accession hold-out; scaffold = InChIKey-14",
        "top_proteins": [{"accession": a, "n": c, "n_pos": int(n_pos_by_acc.get(a, 0)), "frac": c / n} for a, c in top_acc],
        "frac_rows_top3_proteins": sum(c for _, c in top_acc[:3]) / max(n, 1),
    }


def _label_noise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_mut: dict[tuple[str, str], list[int]] = defaultdict(list)
    by_mut_mol: dict[tuple[str, str, Any], list[int]] = defaultdict(list)
    by_mut_type: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in rows:
        key = (str(row.get("accession") or ""), str(row.get("mutation") or ""))
        y = int(row["y"])
        by_mut[key].append(y)
        by_mut_mol[(key[0], key[1], row.get("molregno"))].append(y)
        by_mut_type[key].add(str(row.get("standard_type") or ""))
    mixed = [ys for ys in by_mut.values() if len(ys) >= 2 and min(ys) != max(ys)]
    mixed_mol = [ys for ys in by_mut_mol.values() if len(ys) >= 2 and min(ys) != max(ys)]
    n_mut_multi_mol = sum(1 for ys in by_mut.values() if len(ys) >= 2)
    rates = [sum(ys) / len(ys) for ys in by_mut.values() if len(ys) >= 4]
    n_mid = sum(1 for r in rates if 0.2 <= r <= 0.8)
    return {
        "n_mutation_groups": len(by_mut),
        "n_mutation_with_ge2_pairs": n_mut_multi_mol,
        "n_mutation_y_mixed_across_compounds": len(mixed),
        "frac_multi_compound_mutations_mixed": None if n_mut_multi_mol == 0 else len(mixed) / n_mut_multi_mol,
        "n_same_mut_mol_y_mixed": len(mixed_mol),
        "n_mutation_ge4_pairs": len(rates),
        "n_mutation_ge4_with_mid_rate": n_mid,
        "note": "Mixed y on the same accession+mutation across compounds is compound-specific signal and also a ceiling for mutation-only models.",
    }


def _stratify(rows: list[dict[str, Any]], y: np.ndarray, volume: np.ndarray, gbdt: np.ndarray) -> dict[str, Any]:
    def pack(mask: np.ndarray, name: str) -> dict[str, Any]:
        rec_v = auroc_auprc(y[mask], volume[mask])
        rec_g = auroc_auprc(y[mask], gbdt[mask])
        dv = rec_v.get("auprc")
        dg = rec_g.get("auprc")
        delta = None if dv is None or dg is None else float(dg) - float(dv)
        return {"stratum": name, "volume": rec_v, "gbdt": rec_g, "delta_auprc_gbdt_minus_volume": delta}

    accs = np.array([str(r.get("accession") or "") for r in rows])
    mols = np.array([str(r.get("molregno") or "") for r in rows])
    pos = np.array([r.get("first_pos") if r.get("first_pos") is not None else -1 for r in rows])
    types = np.array([str(r.get("standard_type") or "") for r in rows])
    out: dict[str, Any] = {"overall": pack(np.ones(len(rows), dtype=bool), "overall")}
    per_prot = []
    n_vol_win = n_gbdt_win = n_tie = 0
    for acc in sorted(set(accs.tolist())):
        mask = accs == acc
        rec = pack(mask, acc)
        rec["n"] = int(mask.sum())
        rec["n_pos"] = int(y[mask].sum())
        if rec["n"] >= 20 and rec["n_pos"] >= 3 and rec["n"] - rec["n_pos"] >= 3:
            per_prot.append(rec)
            d = rec["delta_auprc_gbdt_minus_volume"]
            if d is None:
                continue
            if d > 0.01:
                n_gbdt_win += 1
            elif d < -0.01:
                n_vol_win += 1
            else:
                n_tie += 1
    per_prot.sort(key=lambda r: -(r["n"]))
    out["proteins_n_ge20"] = {
        "n_proteins_scored": len(per_prot),
        "n_volume_wins": n_vol_win,
        "n_gbdt_wins": n_gbdt_win,
        "n_tie": n_tie,
        "head": per_prot[:12],
    }
    type_rows = []
    for t in sorted(set(types.tolist())):
        mask = types == t
        if int(mask.sum()) < 30:
            continue
        type_rows.append(pack(mask, t))
    out["by_standard_type"] = type_rows
    mol_counts = Counter(mols.tolist())
    big_mols = [m for m, c in mol_counts.items() if c >= 15]
    mol_rows = []
    n_vol_m = n_gbdt_m = 0
    for m in big_mols:
        rec = pack(mols == m, m)
        if rec["volume"].get("auprc") is None:
            continue
        mol_rows.append(rec)
        d = rec["delta_auprc_gbdt_minus_volume"]
        if d is None:
            continue
        if d > 0.01:
            n_gbdt_m += 1
        elif d < -0.01:
            n_vol_m += 1
    out["drugs_n_ge15"] = {"n": len(mol_rows), "n_volume_wins": n_vol_m, "n_gbdt_wins": n_gbdt_m}
    bins = [0, 200, 400, 600, 900, 10_000]
    pos_rows = []
    for i in range(len(bins) - 1):
        mask = (pos >= bins[i]) & (pos < bins[i + 1])
        if int(mask.sum()) < 40:
            continue
        pos_rows.append(pack(mask, f"pos_{bins[i]}_{bins[i+1]}"))
    out["by_mutation_pos_bin"] = pos_rows
    return out


def _learning_curve(rows: list[dict[str, Any]], y: np.ndarray, groups: np.ndarray, volume: np.ndarray) -> dict[str, Any]:
    rng = np.random.default_rng(SEED)
    uniq = np.array(sorted(set(groups.tolist())))
    rng.shuffle(uniq)
    x_mut = matrix(rows, SMALL_MUT)
    fracs = [0.2, 0.4, 0.6, 0.8, 1.0]
    curve = []
    for frac in fracs:
        k = max(8, int(round(len(uniq) * frac)))
        keep = set(uniq[:k].tolist())
        mask = np.array([g in keep for g in groups.tolist()])
        if int(y[mask].sum()) < 8 or int((1 - y[mask]).sum()) < 8:
            continue
        sub_y = y[mask]
        sub_g = groups[mask]
        sub_v = volume[mask]
        sub_x = x_mut[mask]
        oof = _oof_gbdt(sub_x, sub_y, sub_g)
        rec_v = auroc_auprc(sub_y, sub_v)
        rec_g = auroc_auprc(sub_y, oof)
        curve.append(
            {
                "frac_proteins": frac,
                "n_proteins": int(len(keep)),
                "n_rows": int(mask.sum()),
                "n_pos": int(sub_y.sum()),
                "volume_auprc": rec_v.get("auprc"),
                "gbdt_mut_oof_auprc": rec_g.get("auprc"),
                "delta": None if rec_v.get("auprc") is None or rec_g.get("auprc") is None else rec_g["auprc"] - rec_v["auprc"],
            }
        )
    estimate = _extrapolate(curve)
    return {"seed": SEED, "points": curve, "sample_size_estimate": estimate}


def _extrapolate(curve: list[dict[str, Any]]) -> dict[str, Any]:
    pts = [p for p in curve if p.get("delta") is not None]
    if len(pts) < 3:
        return {"status": "too_few_points", "note": "estimate"}
    xs = np.array([p["n_proteins"] for p in pts], dtype=float)
    ys = np.array([p["delta"] for p in pts], dtype=float)
    A = np.vstack([xs, np.ones(len(xs))]).T
    slope, intercept = np.linalg.lstsq(A, ys, rcond=None)[0]
    last_n = float(pts[-1]["n_proteins"])
    last_delta = float(pts[-1]["delta"])
    peak_delta = float(np.max(ys))
    n_need = None
    if slope > 1e-6 and last_delta < 0.01:
        n_need = (0.01 - intercept) / slope
        if n_need <= last_n:
            n_need = last_n + (0.01 - last_delta) / slope
        if n_need <= last_n:
            n_need = None
    last_two_slope = None
    if len(pts) >= 2:
        dn = float(pts[-1]["n_proteins"] - pts[-2]["n_proteins"])
        if dn != 0:
            last_two_slope = float(pts[-1]["delta"] - pts[-2]["delta"]) / dn
    unstable = peak_delta - last_delta > 0.005
    ceiling = last_delta < 0.01 and (slope <= 1e-6 or last_two_slope is None or last_two_slope <= 0)
    if last_two_slope is not None and last_two_slope <= 0:
        n_need = None
    return {
        "status": "estimate",
        "linear_slope_delta_per_protein": float(slope),
        "intercept": float(intercept),
        "last_delta_gbdt_minus_volume": last_delta,
        "peak_delta": peak_delta,
        "last_two_point_slope": last_two_slope,
        "unstable_nonmonotonic": unstable,
        "sample_or_noise_ceiling": ceiling,
        "n_proteins_for_plus_0.01_over_volume": None if n_need is None else float(n_need),
        "note": "Estimate only: linear fit of (mutation-only GBDT OOF AUPRC − volume AUPRC) vs n_proteins. Last-two-point slope ≤0 means no finite n of this sampling regime is projected to pass Δ≥0.01.",
    }


def _fmt(doc: dict[str, Any]) -> str:
    c = doc["counts"]
    noise = doc["label_noise"]
    strat = doc["stratified"]
    lc = doc["learning_curve"]
    lig = doc["ligand_distance"]
    lines = [
        "L3 v2 diagnosis (train proteins only; frozen 55 not scored)",
        f"retrieved_at: {doc['retrieved_at']}",
        "Numbers from results/ plus this script. Research/teaching use only.",
        "",
        "== 1. sample ==",
        f"n={c['n']} n_pos={c['n_pos']} n_neg={c['n_neg']} prevalence={c['prevalence']}",
        f"n_proteins={c['n_proteins']} n_molregno={c['n_molregno']} n_scaffolds={c['n_scaffolds']} n_mutation_groups={c['n_mutations']} n_docs={c['n_docs']}",
        f"grouping: {c['grouping']}",
        f"frac_rows_top3_proteins={c['frac_rows_top3_proteins']}",
        f"top_proteins={json.dumps(c['top_proteins'], ensure_ascii=False)}",
        f"standard_types={json.dumps(c['n_standard_types'], ensure_ascii=False)}",
        "",
        "== 2. label noise ==",
        f"mutation_groups={noise['n_mutation_groups']} with_ge2_pairs={noise['n_mutation_with_ge2_pairs']} y_mixed_across_compounds={noise['n_mutation_y_mixed_across_compounds']} frac_mixed={noise['frac_multi_compound_mutations_mixed']}",
        f"same_mut_mol_y_mixed={noise['n_same_mut_mol_y_mixed']}",
        f"mutation_ge4={noise['n_mutation_ge4_pairs']} of_which_mid_positive_rate={noise['n_mutation_ge4_with_mid_rate']}",
        f"chembl_replicates={json.dumps(doc.get('chembl_replicates') or {}, ensure_ascii=False)}",
        f"note: {noise['note']}",
        "",
        "== 3. volume vs GBDT (protein GroupKFold OOF) ==",
        f"overall={json.dumps(strat['overall'], ensure_ascii=False, default=str)}",
        f"proteins_n_ge20={json.dumps(strat['proteins_n_ge20'], ensure_ascii=False, default=str)}",
        f"drugs_n_ge15={json.dumps(strat['drugs_n_ge15'], ensure_ascii=False, default=str)}",
        f"by_standard_type={json.dumps(strat['by_standard_type'], ensure_ascii=False, default=str)}",
        f"by_mutation_pos_bin={json.dumps(strat['by_mutation_pos_bin'], ensure_ascii=False, default=str)}",
        "",
        "== 4. learning curve ==",
        f"{json.dumps(lc, ensure_ascii=False, default=str)}",
        "",
        "== 5. ligand distance availability ==",
        f"{json.dumps(lig, ensure_ascii=False, default=str)}",
        "",
        "== 6. why weak (from these numbers) ==",
        "Target-holdout product is the volume rule because learned models do not transfer to new proteins.",
        "If the same mutation is positive for some compounds and negative for others, mutation-only and evo features cannot separate those rows.",
        "If GBDT OOF stays at or below the volume rule as n_proteins grows, that is a sample-size/noise ceiling rather than GBDT capacity.",
        "Ligand-atom distance is used only when a local co-crystal or an existing AF-mapped ligand center exists; missing is never 0.",
        "",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    ensure_dirs()
    test = frozen_test_accessions()
    rows = load_train_rows()
    y = np.array([int(r["y"]) for r in rows], dtype=int)
    groups = np.array([str(r["accession"]) for r in rows])
    volume = _volume(rows)
    attach_protein_ranks(rows)
    x_mut = matrix(rows, SMALL_MUT)
    x_full = matrix(rows, MUT_FEATURES)
    print(json.dumps({"stage": "oof", "n": len(rows), "n_proteins": len(set(groups.tolist()))}, ensure_ascii=False), flush=True)
    oof_gbdt = _oof_gbdt(x_full, y, groups)
    oof_mut = _oof_gbdt(x_mut, y, groups)
    print(json.dumps({"stage": "ligand_index"}, ensure_ascii=False), flush=True)
    lig_path = RESULTS / "l3_v2_ligand_by_pos.json"
    if lig_path.exists():
        raw = json.loads(lig_path.read_text(encoding="utf-8"))
        cov_path = RESULTS / "l3_v2_ligand_index.json"
        coverage = json.loads(cov_path.read_text(encoding="utf-8")).get("coverage") if cov_path.exists() else {}
        lig = {
            "by_acc_pos": {acc: {int(p): rec for p, rec in posmap.items()} for acc, posmap in raw.items()},
            "coverage": coverage,
        }
    else:
        lig = build_ligand_index(rows)
    extract = json.loads((RESULTS / "l3_extract.json").read_text(encoding="utf-8"))
    print(json.dumps({"stage": "chembl_replicates"}, ensure_ascii=False), flush=True)
    repl = chembl_replicate_noise(str(extract.get("sqlite_path") or ""), set(groups.tolist()))
    print(json.dumps({"stage": "learning_curve"}, ensure_ascii=False), flush=True)
    curve = _learning_curve(rows, y, groups, volume)
    payload = {
        "retrieved_at": utc_now(),
        "official_test_used": False,
        "n_frozen_test_held_out": len(test),
        "counts": _counts(rows),
        "label_noise": _label_noise(rows),
        "chembl_replicates": repl,
        "stratified": _stratify(rows, y, volume, oof_gbdt),
        "mutation_only_gbdt_oof": auroc_auprc(y, oof_mut),
        "volume_rule": auroc_auprc(y, volume),
        "learning_curve": curve,
        "ligand_distance": lig["coverage"],
        "note": "Train accessions only. Product remains the volume rule unless the v2 gate passes. Frozen L3 test not scored.",
    }
    (RESULTS / "l3_v2_diagnosis.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    (RESULTS / "l3_v2_diagnosis.txt").write_text(_fmt(payload), encoding="utf-8")
    (RESULTS / "l3_v2_ligand_index.json").write_text(
        json.dumps({"coverage": lig["coverage"], "n_acc": len(lig["by_acc_pos"])}, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    # keep the per-position map for the gate without dumping huge CIF metadata
    slim = {acc: {str(pos): rec for pos, rec in posmap.items()} for acc, posmap in lig["by_acc_pos"].items()}
    (RESULTS / "l3_v2_ligand_by_pos.json").write_text(json.dumps(slim, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": "ok", "n": len(rows), "ligand": lig["coverage"]}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
