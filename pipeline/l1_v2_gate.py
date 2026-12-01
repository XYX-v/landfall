"""Train-fold gate for L1 v2 unlabeled extras and model variants. Does not score the frozen L1 test."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.evo_features import (  # noqa: E402
    ESM_EXTRA_FEATURES,
    PROFILE_FEATURES,
    ProteinEvoIndex,
)
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l1_conformal import PARAMS, _features_for, _load  # noqa: E402
from pipeline.l1_evo_gate import FEATURE_BOTH  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

from sklearn.ensemble import HistGradientBoostingClassifier  # noqa: E402

SEED = int(PARAMS["seed"])
BOOT_SEED = 20261201
N_BOOT = 200
COLS_EVO = FEATURE_BOTH
COLS_PROFILE = FEATURE_BOTH + PROFILE_FEATURES
COLS_ESM_EXTRA = FEATURE_BOTH + ESM_EXTRA_FEATURES
COLS_BOTH_EXTRA = FEATURE_BOTH + PROFILE_FEATURES + ESM_EXTRA_FEATURES
FEATURE_SETS = {
    "evo": COLS_EVO,
    "profile": COLS_PROFILE,
    "esm_extra": COLS_ESM_EXTRA,
    "both_extra": COLS_BOTH_EXTRA,
}
GBDT_GRID_V2 = [
    {
        "max_depth": depth,
        "learning_rate": lr,
        "max_iter": n_iter,
        "min_samples_leaf": leaf,
        "l2_regularization": l2,
    }
    for depth in (2, 3, 4)
    for lr in (0.05, 0.08)
    for n_iter in (120, 160)
    for leaf in (8, 20)
    for l2 in (0.0, 1.0)
]
DEFAULT_V2 = {
    "max_depth": 3,
    "learning_rate": 0.08,
    "max_iter": 120,
    "min_samples_leaf": 8,
    "l2_regularization": 0.0,
}
CANDIDATES = [
    {"id": "msa_profile", "features": "profile", "model": "gbdt_fixed"},
    {"id": "esm_extra", "features": "esm_extra", "model": "gbdt_fixed"},
    {"id": "profile+esm", "features": "both_extra", "model": "gbdt_fixed"},
    {"id": "gbdt_search", "features": "evo", "model": "gbdt_search"},
    {"id": "logreg", "features": "evo", "model": "logreg"},
    {"id": "blend", "features": "evo", "model": "blend_fixed"},
    {"id": "msa_profile+logreg", "features": "profile", "model": "logreg"},
    {"id": "msa_profile+blend", "features": "profile", "model": "blend_fixed"},
    {"id": "esm_extra+logreg", "features": "esm_extra", "model": "logreg"},
    {"id": "esm_extra+blend", "features": "esm_extra", "model": "blend_fixed"},
    {"id": "profile+esm+search", "features": "both_extra", "model": "gbdt_search"},
    {"id": "profile+esm+logreg", "features": "both_extra", "model": "logreg"},
    {"id": "profile+esm+blend", "features": "both_extra", "model": "blend_fixed"},
    {"id": "profile+esm+search_blend", "features": "both_extra", "model": "blend_search"},
]


def _cache_json(folder: Path, acc: str, store: dict) -> dict | None:
    key = (str(folder), acc)
    if key not in store:
        path = folder / f"{acc}.json"
        store[key] = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
    return store[key]


def _indexes(accs: list[str]) -> dict[str, ProteinEvoIndex]:
    store: dict = {}
    out: dict[str, ProteinEvoIndex] = {}
    for acc in accs:
        if not acc or acc in out:
            continue
        out[acc] = ProteinEvoIndex(
            _cache_json(CACHE / "swiss_msa", acc, store),
            _cache_json(CACHE / "esm", acc, store),
        )
    return out


def _attach_v2(rows: list[dict], uniprot_of: dict[str, str], indexes: dict[str, ProteinEvoIndex]) -> list[dict]:
    store: dict = {}
    out = []
    for row in rows:
        copy = dict(row)
        acc = copy.get("uniprot") or uniprot_of.get(copy["symbol"], "")
        copy["uniprot"] = acc
        copy.update(site_scores(_cache_json(CACHE / "swiss_msa", acc, store), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        copy.update(site_esm(_cache_json(CACHE / "esm", acc, store), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        idx = indexes.get(acc)
        if idx is None:
            idx = ProteinEvoIndex(None, None)
        copy.update(idx.msa_profile(int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        copy.update(idx.esm_extra(int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        out.append(copy)
    return out


def _cov(rows: list[dict], missing_key: str) -> dict:
    n = len(rows)
    k = sum(1 for r in rows if r.get(missing_key) == 0.0)
    return {"n": n, "n_present": k, "frac": None if n == 0 else k / n}


def _gbdt_v2(**params) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        random_state=params.get("seed", SEED),
        max_depth=params["max_depth"],
        learning_rate=params["learning_rate"],
        max_iter=params["max_iter"],
        min_samples_leaf=params.get("min_samples_leaf", 8),
        l2_regularization=params.get("l2_regularization", 0.0),
    )


def _oof_gbdt(rows: list[dict], groups: np.ndarray, cols: list[str], params: dict | None = None) -> np.ndarray:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    x = matrix(rows, cols)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        if params is None:
            model = _gbdt(**PARAMS)
        else:
            model = _gbdt_v2(**params, seed=SEED)
        model.fit(x[tr], y[tr])
        oof[te] = model.predict_proba(x[te])[:, 1]
    return oof


def _search_params(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict:
    uniq = np.unique(groups)
    n_splits = min(3, len(uniq))
    if n_splits < 2:
        return dict(DEFAULT_V2)
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    best_score = -1.0
    for params in GBDT_GRID_V2:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            model = _gbdt_v2(**params, seed=SEED)
            model.fit(x[tr], y[tr])
            pred = model.predict_proba(x[va])[:, 1]
            rec = auroc_auprc(y[va], pred)
            if rec["auroc"] is not None:
                scores.append(float(rec["auroc"]))
        if not scores:
            continue
        mean_s = float(np.mean(scores))
        if mean_s > best_score:
            best_score = mean_s
            best = dict(params)
    return best or dict(DEFAULT_V2)


def _oof_nested(rows: list[dict], groups: np.ndarray, cols: list[str]) -> tuple[np.ndarray, list[dict]]:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    x = matrix(rows, cols)
    chosen: list[dict] = []
    fold = 0
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        fold += 1
        print(json.dumps({"nested_fold": fold, "n_tr": int(len(tr)), "n_te": int(len(te)), "n_grid": len(GBDT_GRID_V2)}, ensure_ascii=False), flush=True)
        params = _search_params(x[tr], y[tr], groups[tr])
        chosen.append(params)
        model = _gbdt_v2(**params, seed=SEED)
        model.fit(x[tr], y[tr])
        oof[te] = model.predict_proba(x[te])[:, 1]
    return oof, chosen


def _logreg_prep(x_train: np.ndarray) -> tuple[np.ndarray, np.ndarray, StandardScaler]:
    miss = np.isnan(x_train).astype(np.float64)
    med = np.nanmedian(x_train, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    filled = np.where(np.isnan(x_train), med, x_train)
    stacked = np.hstack([filled, miss])
    scaler = StandardScaler()
    scaled = scaler.fit_transform(stacked)
    return med, scaler, scaled


def _logreg_apply(x: np.ndarray, med: np.ndarray, scaler: StandardScaler) -> np.ndarray:
    miss = np.isnan(x).astype(np.float64)
    filled = np.where(np.isnan(x), med, x)
    return scaler.transform(np.hstack([filled, miss]))


def _fit_logreg(x_train: np.ndarray, y_train: np.ndarray) -> LogisticRegression:
    return LogisticRegression(
        penalty="l2",
        C=1.0,
        solver="lbfgs",
        max_iter=1000,
        class_weight="balanced",
        random_state=SEED,
    ).fit(x_train, y_train)


def _oof_logreg(rows: list[dict], groups: np.ndarray, cols: list[str]) -> np.ndarray:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    x = matrix(rows, cols)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(rows)), y, groups):
        med, scaler, x_tr = _logreg_prep(x[tr])
        model = _fit_logreg(x_tr, y[tr])
        oof[te] = model.predict_proba(_logreg_apply(x[te], med, scaler))[:, 1]
    return oof


def _mean_oof(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return 0.5 * (a + b)


def _gate_row(y: list[int], base_oof: np.ndarray, cand_oof: np.ndarray, cols: list[str], train_rows: list[dict], test_rows: list[dict]) -> dict:
    metrics = auroc_auprc(y, cand_oof.tolist())
    paired = paired_delta_ci(y, base_oof.tolist(), cand_oof.tolist(), metric="auroc", n_boot=N_BOOT, seed=BOOT_SEED)
    return {
        "metrics": metrics,
        "delta": paired.get("delta"),
        "delta_ci": paired.get("delta_ci"),
        "passed": bool(paired.get("passed")),
        "paired_delta": paired,
        "n_features": len(cols),
        "coverage_train": {
            "msa_profile": _cov(train_rows, "msa_profile_missing"),
            "esm_extra": _cov(train_rows, "esm_extra_missing"),
        },
        "coverage_test": {
            "msa_profile": _cov(test_rows, "msa_profile_missing"),
            "esm_extra": _cov(test_rows, "esm_extra_missing"),
        },
    }


def _pick(rows: list[dict]) -> dict:
    passed = [r for r in rows if r.get("passed")]
    if not passed:
        return {"candidate": None, "reason": "无候选通过"}
    best = max(passed, key=lambda r: (r.get("delta") is not None, r.get("delta") or -1.0))
    return {"candidate": best["id"], "delta": best.get("delta"), "reason": "largest train-fold delta among those that passed"}


def _predict_model(train_rows: list[dict], pred_rows: list[dict], cols: list[str], groups: np.ndarray, kind: str) -> np.ndarray:
    y = np.array([int(r["y"]) for r in train_rows])
    x_tr = matrix(train_rows, cols)
    x_te = matrix(pred_rows, cols)
    if kind in {"gbdt_fixed", "blend_fixed"}:
        gbdt = _gbdt(**PARAMS)
        gbdt.fit(x_tr, y)
        p_g = gbdt.predict_proba(x_te)[:, 1]
        if kind == "gbdt_fixed":
            return p_g
    if kind in {"gbdt_search", "blend_search"}:
        params = _search_params(x_tr, y, groups)
        gbdt = _gbdt_v2(**params, seed=SEED)
        gbdt.fit(x_tr, y)
        p_g = gbdt.predict_proba(x_te)[:, 1]
        if kind == "gbdt_search":
            return p_g
    if kind in {"logreg", "blend_fixed", "blend_search"}:
        med, scaler, x_fit = _logreg_prep(x_tr)
        logreg = _fit_logreg(x_fit, y)
        p_l = logreg.predict_proba(_logreg_apply(x_te, med, scaler))[:, 1]
        if kind == "logreg":
            return p_l
        return 0.5 * (p_g + p_l)
    raise ValueError(kind)


def _star1_rows(uniprot_of_all: dict[str, str], indexes: dict[str, ProteinEvoIndex]) -> tuple[list[dict], dict]:
    from landfall.clinvar_l1 import iter_panel_clinvar, map_rows
    from landfall.conservation import per_site_conservation
    from landfall.gtf_transcripts import build_transcripts
    from landfall.structure_features import add_geometry, read_ca_trace, sequence_from_trace
    from pipeline.close_spec_reports import _af_path
    from pipeline.extract_af_panel import panel_config
    from pipeline.train_l1 import attach_features, join_am, load_constraint, load_pockets_by_uniprot

    panel = panel_config()
    metrics = _load(RESULTS / "models" / "l1" / "metrics.json")
    test_symbols = list((metrics.get("split") or {}).get("test_symbols") or [])
    rows_all = _load(RESULTS / "models" / "l1" / "rows.json")
    seen = {str(r.get("clinvar_id")) for r in rows_all}
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"] if g["symbol"] in set(test_symbols)}
    transcripts = build_transcripts(
        Path(panel["gencode_gtf"]) if Path(panel["gencode_gtf"]).is_absolute() else ROOT / panel["gencode_gtf"],
        Path(panel["cds_fasta"]) if Path(panel["cds_fasta"]).is_absolute() else ROOT / panel["cds_fasta"],
        test_symbols,
    )
    traces = {}
    seqs = {}
    cluster_of = {}
    for symbol, acc in uniprot_of.items():
        path = _af_path(acc)
        if path is None:
            continue
        tr = add_geometry(read_ca_trace(path))
        traces[symbol] = tr
        seqs[symbol] = sequence_from_trace(tr)
        cluster_of[symbol] = next((str(r.get("cluster")) for r in rows_all if r.get("symbol") == symbol), symbol)
    cons = per_site_conservation(seqs, cluster_of, max_homologs=8)
    vcf = Path(panel["clinvar_vcf"]) if Path(panel["clinvar_vcf"]).is_absolute() else ROOT / panel["clinvar_vcf"]
    raw = iter_panel_clinvar(vcf, test_symbols, min_stars=1)
    star1 = [r for r in raw if int(r.get("stars") or 0) == 1 and str(r.get("clinvar_id")) not in seen]
    mapped, stats = map_rows(star1, transcripts, seqs)
    constraint = load_constraint(
        ROOT / panel["constraint_tsv"] if not Path(panel["constraint_tsv"]).is_absolute() else Path(panel["constraint_tsv"]),
        test_symbols,
    )
    n_am = join_am(ROOT / panel["am_hg38"] if not Path(panel["am_hg38"]).is_absolute() else Path(panel["am_hg38"]), mapped)
    pockets = load_pockets_by_uniprot()
    feats = attach_features(mapped, traces, constraint, pockets, uniprot_of, cons)
    extra_idx = dict(indexes)
    for acc in uniprot_of.values():
        if acc not in extra_idx:
            extra_idx[acc] = ProteinEvoIndex(
                json.loads((CACHE / "swiss_msa" / f"{acc}.json").read_text(encoding="utf-8")) if (CACHE / "swiss_msa" / f"{acc}.json").exists() else None,
                json.loads((CACHE / "esm" / f"{acc}.json").read_text(encoding="utf-8")) if (CACHE / "esm" / f"{acc}.json").exists() else None,
            )
    feats = _attach_v2(feats, uniprot_of, extra_idx)
    meta = {
        "n_test_symbols": len(test_symbols),
        "n_raw_star1": len(star1),
        "mapping": stats,
        "n_scored": len(feats),
        "n_am_joined": n_am,
        "label_note": "ClinVar 1-star missense on frozen test-cluster genes. Noisier than the ≥2-star official test. Confirmation only; not used for selection.",
    }
    return feats, meta


def _star1_check(choice: dict, train_rows: list[dict], groups: np.ndarray, cand_rows: list[dict], uniprot_of: dict[str, str], indexes: dict[str, ProteinEvoIndex]) -> dict:
    evo_star1 = _load(RESULTS / "l1_evo_star1_external.json") if (RESULTS / "l1_evo_star1_external.json").exists() else {}
    if not choice.get("candidate"):
        return {
            "retrieved_at": utc_now(),
            "git_commit": git_commit(ROOT),
            "preregistered_in": "docs/l1-v2-plan.md",
            "status": "no_candidate_passed",
            "message": "无候选通过",
            "official_test_used": False,
            "star1_l1_evo_0_1": evo_star1.get("gbdt"),
            "note": "No candidate passed the train-fold gate. Threshold was not relaxed. Frozen test not scored. 1-star not used for selection.",
        }
    winner = next(r for r in cand_rows if r["id"] == choice["candidate"])
    cols = FEATURE_SETS[winner["features"]]
    kind = winner["model"]
    print(json.dumps({"star1": "load", "candidate": winner["id"]}, ensure_ascii=False), flush=True)
    feats, meta = _star1_rows(uniprot_of, indexes)
    pred = _predict_model(train_rows, feats, cols, groups, kind) if feats else np.zeros(0)
    y = [int(r["y"]) for r in feats]
    v2_m = auroc_auprc(y, [float(p) for p in pred])
    return {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/l1-v2-plan.md",
        "status": "ok",
        "official_test_used": False,
        "candidate": winner["id"],
        "features": winner["features"],
        "model": kind,
        "feature_cols": cols,
        "train_delta": winner.get("delta"),
        "train_delta_ci": winner.get("delta_ci"),
        **meta,
        "star1_v2": v2_m,
        "star1_l1_evo_0_1": evo_star1.get("gbdt"),
        "note": "1-star is confirmation only, not used for selection. Labels noisier than ≥2-star. Frozen test not scored. AlphaMissense is not a feature. ESM pretraining may include homologs of test proteins.",
    }


def main() -> int:
    ensure_dirs()
    print(json.dumps({"step": "features_for"}, ensure_ascii=False), flush=True)
    saved = [r for r in _load(RESULTS / "models" / "l1" / "rows.json")]
    panel = _load(CONFIG / "train_panel.json")
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    all_rows = _features_for(saved)
    train = [r for r in all_rows if r.get("split") == "train"]
    test = [r for r in all_rows if r.get("split") == "test"]
    groups = np.array([str(r.get("cluster") or r["symbol"]) for r in train])
    y = [int(r["y"]) for r in train]
    accs = sorted({r.get("uniprot") or uniprot_of.get(r["symbol"], "") for r in train + test})
    print(json.dumps({"step": "attach_v2", "n_train": len(train), "n_test_coverage_only": len(test), "n_acc": len(accs)}, ensure_ascii=False), flush=True)
    indexes = _indexes(accs)
    train_v2 = _attach_v2(train, uniprot_of, indexes)
    test_v2 = _attach_v2(test, uniprot_of, indexes)
    print(json.dumps({"step": "oof_base"}, ensure_ascii=False), flush=True)
    base_oof = _oof_gbdt(train_v2, groups, COLS_EVO)
    oof_fixed = {"evo": base_oof}
    oof_logreg: dict[str, np.ndarray] = {}
    oof_search: dict[str, np.ndarray] = {}
    search_chosen: dict[str, list] = {}
    for name, cols in FEATURE_SETS.items():
        if name != "evo":
            print(json.dumps({"step": "oof_fixed", "features": name}, ensure_ascii=False), flush=True)
            oof_fixed[name] = _oof_gbdt(train_v2, groups, cols)
        print(json.dumps({"step": "oof_logreg", "features": name}, ensure_ascii=False), flush=True)
        oof_logreg[name] = _oof_logreg(train_v2, groups, cols)
    for name in ("evo", "both_extra"):
        print(json.dumps({"step": "oof_nested", "features": name}, ensure_ascii=False), flush=True)
        oof, chosen = _oof_nested(train_v2, groups, FEATURE_SETS[name])
        oof_search[name] = oof
        search_chosen[name] = chosen
    model_oof = {
        "gbdt_fixed": oof_fixed,
        "logreg": oof_logreg,
        "gbdt_search": oof_search,
        "blend_fixed": {k: _mean_oof(oof_fixed[k], oof_logreg[k]) for k in FEATURE_SETS},
        "blend_search": {"both_extra": _mean_oof(oof_search["both_extra"], oof_logreg["both_extra"])},
    }
    cand_rows = []
    for spec in CANDIDATES:
        cols = FEATURE_SETS[spec["features"]]
        pred = model_oof[spec["model"]][spec["features"]]
        rec = _gate_row(y, base_oof, pred, cols, train_v2, test_v2)
        rec.update(spec)
        cand_rows.append(rec)
        print(json.dumps({"candidate": spec["id"], "auroc": rec["metrics"].get("auroc"), "delta": rec.get("delta"), "passed": rec.get("passed")}, ensure_ascii=False, default=str), flush=True)
    choice = _pick(cand_rows)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/l1-v2-plan.md",
        "status": "ok" if choice["candidate"] else "gate_fail",
        "official_test_used": False,
        "frozen_test_use_count_if_scored": 4,
        "n_train": len(train),
        "n_test_rows_coverage_only": len(test),
        "baseline": "l1-evo-0.1",
        "without_new": auroc_auprc(y, base_oof.tolist()),
        "gbdt_grid": GBDT_GRID_V2,
        "search_params_oof": search_chosen,
        "coverage": {
            "msa_profile_train": _cov(train_v2, "msa_profile_missing"),
            "msa_profile_test": _cov(test_v2, "msa_profile_missing"),
            "esm_extra_train": _cov(train_v2, "esm_extra_missing"),
            "esm_extra_test": _cov(test_v2, "esm_extra_missing"),
            "msa_train": _cov(train_v2, "cons_missing"),
            "esm_train": _cov(train_v2, "esm_missing"),
            "msa_test": _cov(test_v2, "cons_missing"),
            "esm_test": _cov(test_v2, "esm_missing"),
        },
        "choice": choice,
        "candidates": cand_rows,
        "note": "Train OOF only. Test labels unused. Test rows used only for feature coverage. AlphaMissense is not a feature. Within-protein rank-normalize of variant scores was not used. ESM pretraining may include homologs of test proteins.",
    }
    dest = RESULTS / "l1_v2_gate.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "choice": choice}, ensure_ascii=False, default=str), flush=True)
    star1 = _star1_check(choice, train_v2, groups, cand_rows, uniprot_of, indexes)
    (RESULTS / "l1_v2_star1_check.json").write_text(json.dumps(star1, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: star1.get(k) for k in ("status", "message", "candidate", "star1_v2", "star1_l1_evo_0_1")}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
