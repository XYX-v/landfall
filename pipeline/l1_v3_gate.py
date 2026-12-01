"""Train-fold gate for L1 v3 new information sources. Does not score frozen L1 test or 1-star."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.l1_v3_features import (  # noqa: E402
    ENSEMBLE_FEATURES,
    MM_FEATURES,
    MUTSPEC_FEATURES,
    PCA_DIM,
    STRUCT_FEATURES,
    ProteinV3Index,
)
from landfall.l2_v3_features import apply_fold_pca, embedding_matrix, fit_fold_pca  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l1_conformal import PARAMS, _features_for, _load  # noqa: E402
from pipeline.l1_evo_gate import FEATURE_BOTH  # noqa: E402
from pipeline.l2_v3_embed import load_hidden  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, matrix  # noqa: E402

SEED = int(PARAMS["seed"])
BOOT_SEED = 20261201
N_BOOT = 200
COLS_A = FEATURE_BOTH + ENSEMBLE_FEATURES
COLS_B = FEATURE_BOTH + MM_FEATURES
COLS_C = FEATURE_BOTH + MUTSPEC_FEATURES
COLS_D = FEATURE_BOTH + STRUCT_FEATURES
COLS_E_BASE = FEATURE_BOTH + ENSEMBLE_FEATURES + MM_FEATURES + MUTSPEC_FEATURES + STRUCT_FEATURES
GBDT_GRID_V3 = [
    {"max_depth": 2, "learning_rate": 0.08, "max_iter": 80},
    {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120},
    {"max_depth": 3, "learning_rate": 0.05, "max_iter": 160},
    {"max_depth": 4, "learning_rate": 0.08, "max_iter": 160},
]
DEFAULT_V3 = {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120}


def _cache_json(folder: Path, acc: str, store: dict) -> dict | None:
    key = (str(folder), acc)
    if key not in store:
        path = folder / f"{acc}.json"
        store[key] = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
    return store[key]


def _trace(acc: str, store: dict) -> list[dict] | None:
    if acc not in store:
        path = _af_path(acc)
        if path is None:
            store[acc] = None
        else:
            store[acc] = add_geometry(read_ca_trace(path))
    return store[acc]


def _indexes(accs: list[str]) -> dict[str, ProteinV3Index]:
    json_store: dict = {}
    trace_store: dict = {}
    out: dict[str, ProteinV3Index] = {}
    for acc in accs:
        if not acc or acc in out:
            continue
        out[acc] = ProteinV3Index(
            esm_650=_cache_json(CACHE / "esm", acc, json_store),
            esm_150=_cache_json(CACHE / "esm_150m", acc, json_store),
            esm_1v=_cache_json(CACHE / "esm_1v", acc, json_store),
            esm_mm=_cache_json(CACHE / "esm_mm", acc, json_store),
            msa=_cache_json(CACHE / "swiss_msa", acc, json_store),
            trace=_trace(acc, trace_store),
        )
    return out


def _attach_v3(rows: list[dict], uniprot_of: dict[str, str], indexes: dict[str, ProteinV3Index]) -> list[dict]:
    store: dict = {}
    out = []
    for row in rows:
        copy = dict(row)
        acc = copy.get("uniprot") or uniprot_of.get(copy["symbol"], "")
        copy["uniprot"] = acc
        pos = int(copy["protein_pos"])
        wt, mut = copy["aa_ref"], copy["aa_alt"]
        copy.update(site_scores(_cache_json(CACHE / "swiss_msa", acc, store), pos, wt, mut))
        copy.update(site_esm(_cache_json(CACHE / "esm", acc, store), pos, wt, mut))
        idx = indexes.get(acc) or ProteinV3Index()
        copy.update(idx.ensemble(pos, wt, mut))
        copy.update(idx.masked_marginal(pos, wt, mut))
        copy.update(idx.mutspec(pos, wt, mut))
        copy.update(idx.struct(pos))
        out.append(copy)
    return out


def _cov(rows: list[dict], missing_key: str) -> dict:
    n = len(rows)
    k = sum(1 for r in rows if r.get(missing_key) == 0.0)
    return {"n": n, "n_present": k, "frac": None if n == 0 else k / n}


def _gbdt_v3(**params) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        random_state=params.get("seed", SEED),
        max_depth=params["max_depth"],
        learning_rate=params["learning_rate"],
        max_iter=params["max_iter"],
        min_samples_leaf=8,
    )


def _oof_gbdt(x: np.ndarray, y: np.ndarray, groups: np.ndarray, params: dict | None = None) -> np.ndarray:
    oof = np.full(len(y), np.nan)
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups):
        if params is None:
            model = _gbdt(**PARAMS)
        else:
            model = _gbdt_v3(**params, seed=SEED)
        model.fit(x[tr], y[tr])
        oof[te] = model.predict_proba(x[te])[:, 1]
    return oof


def _search_params(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict:
    uniq = np.unique(groups)
    n_splits = min(3, len(uniq))
    if n_splits < 2:
        return dict(DEFAULT_V3)
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    best_score = -1.0
    for params in GBDT_GRID_V3:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            model = _gbdt_v3(**params, seed=SEED)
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
    return best or dict(DEFAULT_V3)


def _stack_pca(x: np.ndarray, embed: np.ndarray, tr: np.ndarray, n_pca: int) -> np.ndarray:
    pca = fit_fold_pca(embed[tr], n_pca)
    pcs = apply_fold_pca(pca, embed, n_pca)
    miss = np.where(np.all(np.isfinite(embed), axis=1), 0.0, 1.0).reshape(-1, 1)
    return np.hstack([x, pcs, miss])


def _oof_combo(
    x: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    embed: np.ndarray | None,
    *,
    n_pca: int,
    search: bool,
) -> tuple[np.ndarray, list[dict]]:
    oof = np.full(len(y), np.nan)
    chosen: list[dict] = []
    fold = 0
    for tr, te in GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups):
        fold += 1
        x_fold = _stack_pca(x, embed, tr, n_pca) if embed is not None and n_pca else x
        if search:
            params = _search_params(x_fold[tr], y[tr], groups[tr])
        else:
            params = dict(DEFAULT_V3)
        chosen.append(params)
        print(json.dumps({"combo_fold": fold, "n_tr": int(len(tr)), "n_te": int(len(te)), "params": params}, ensure_ascii=False), flush=True)
        model = _gbdt_v3(**params, seed=SEED)
        model.fit(x_fold[tr], y[tr])
        oof[te] = model.predict_proba(x_fold[te])[:, 1]
    return oof, chosen


def _hidden_by_acc(accs: list[str]) -> dict[str, np.ndarray]:
    out: dict[str, np.ndarray] = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            out[acc] = arr
    return out


def _gate_row(y: list[int], base_oof: np.ndarray, cand_oof: np.ndarray, cols: list[str]) -> dict:
    metrics = auroc_auprc(y, cand_oof.tolist())
    paired = paired_delta_ci(y, base_oof.tolist(), cand_oof.tolist(), metric="auroc", n_boot=N_BOOT, seed=BOOT_SEED)
    return {
        "metrics": metrics,
        "delta": paired.get("delta"),
        "delta_ci": paired.get("delta_ci"),
        "passed": bool(paired.get("passed")),
        "paired_delta": paired,
        "n_features": len(cols),
    }


def _pick(rows: list[dict]) -> dict:
    passed = [r for r in rows if r.get("passed")]
    if not passed:
        return {"candidate": None, "reason": "无候选通过"}
    best = max(passed, key=lambda r: (r.get("delta") is not None, r.get("delta") or -1.0))
    return {"candidate": best["id"], "delta": best.get("delta"), "reason": "largest train-fold delta among those that passed"}


def _coverage_block(rows: list[dict]) -> dict:
    return {
        "esm_150": _cov(rows, "esm_llr_150_missing"),
        "esm_ens": _cov(rows, "esm_llr_ens_missing"),
        "esm_1v": _cov(rows, "esm_llr_1v_missing"),
        "esm_mm": _cov(rows, "esm_mm_missing"),
        "esm_mutspec": _cov(rows, "esm_mutspec_missing"),
        "cons_nb8": _cov(rows, "cons_nb8_missing"),
        "esm_llr_nb8": _cov(rows, "esm_llr_nb8_missing"),
        "esm": _cov(rows, "esm_missing"),
        "msa": _cov(rows, "cons_missing"),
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
    y = np.array([int(r["y"]) for r in train])
    y_list = [int(v) for v in y]
    accs = sorted({r.get("uniprot") or uniprot_of.get(r["symbol"], "") for r in train + test})
    print(json.dumps({"step": "attach_v3", "n_train": len(train), "n_test_coverage_only": len(test), "n_acc": len(accs)}, ensure_ascii=False), flush=True)
    indexes = _indexes(accs)
    train_v3 = _attach_v3(train, uniprot_of, indexes)
    test_v3 = _attach_v3(test, uniprot_of, indexes)
    print(json.dumps({"step": "oof_base"}, ensure_ascii=False), flush=True)
    x_base = matrix(train_v3, FEATURE_BOTH)
    base_oof = _oof_gbdt(x_base, y, groups)
    cand_rows = []
    for cid, cols in (
        ("A_ensemble", COLS_A),
        ("B_masked_marginal", COLS_B),
        ("C_mutspec", COLS_C),
        ("D_struct", COLS_D),
    ):
        print(json.dumps({"step": "oof_fixed", "id": cid}, ensure_ascii=False), flush=True)
        pred = _oof_gbdt(matrix(train_v3, cols), y, groups)
        rec = _gate_row(y_list, base_oof, pred, cols)
        rec.update({"id": cid, "features": cid, "model": "gbdt_fixed", "pca": 0})
        cand_rows.append(rec)
        print(json.dumps({"candidate": cid, "auroc": rec["metrics"].get("auroc"), "delta": rec.get("delta"), "passed": rec.get("passed")}, ensure_ascii=False, default=str), flush=True)
    print(json.dumps({"step": "oof_combo"}, ensure_ascii=False), flush=True)
    hidden = _hidden_by_acc(accs)
    embed = embedding_matrix(train_v3, hidden)
    n_embed_ok = int(np.all(np.isfinite(embed), axis=1).sum()) if embed.size else 0
    x_e = matrix(train_v3, COLS_E_BASE)
    combo_oof, chosen = _oof_combo(x_e, y, groups, embed, n_pca=PCA_DIM, search=True)
    rec_e = _gate_row(y_list, base_oof, combo_oof, COLS_E_BASE + [f"esm_pc_{i:02d}" for i in range(PCA_DIM)] + ["esm_emb_missing"])
    rec_e.update({"id": "E_combo", "features": "combo+pca16", "model": "gbdt_search", "pca": PCA_DIM, "search_params_oof": chosen})
    cand_rows.append(rec_e)
    print(json.dumps({"candidate": "E_combo", "auroc": rec_e["metrics"].get("auroc"), "delta": rec_e.get("delta"), "passed": rec_e.get("passed")}, ensure_ascii=False, default=str), flush=True)
    choice = _pick(cand_rows)
    esm_meta = {}
    esm_meta_path = RESULTS / "l1_v3_esm.json"
    if esm_meta_path.exists():
        esm_meta = _load(esm_meta_path)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/l1-v3-plan.md",
        "status": "ok" if choice["candidate"] else "gate_fail",
        "official_test_used": False,
        "star1_used": False,
        "frozen_test_use_count_if_scored": 4,
        "n_train": len(train),
        "n_test_rows_coverage_only": len(test),
        "baseline": "l1-evo-0.1",
        "without_new": auroc_auprc(y_list, base_oof.tolist()),
        "gbdt_grid": GBDT_GRID_V3,
        "n_embed_ok_train": n_embed_ok,
        "coverage_train": _coverage_block(train_v3),
        "coverage_test": _coverage_block(test_v3),
        "esm_cache": {
            "esm_150": (esm_meta.get("esm_150") or {}).get("status"),
            "esm_1v": (esm_meta.get("esm_1v") or {}).get("status"),
            "esm_1v_reason": (esm_meta.get("esm_1v") or {}).get("reason"),
            "esm_mm": (esm_meta.get("esm_mm") or {}).get("status"),
            "esm_mm_reason": (esm_meta.get("esm_mm") or {}).get("reason"),
            "esm_hidden": (esm_meta.get("esm_hidden") or {}).get("status"),
        },
        "choice": choice,
        "candidates": cand_rows,
        "note": "Train OOF only. Test labels unused. Test rows used only for feature coverage. 1-star not scored. AlphaMissense is not a feature. PCA fitted on train fold only. ESM pretraining may include homologs of test proteins. Threshold was not relaxed.",
    }
    dest = RESULTS / "l1_v3_gate.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "choice": choice, "wrote": str(dest)}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
