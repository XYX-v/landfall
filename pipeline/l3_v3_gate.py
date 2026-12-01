"""L3 v3 train-fold gate: repair labels, not add features. Frozen 55 not scored."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_v2_features import BANNED_SUBSTRINGS  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l3_v3_data import pack_train_bundle  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402

SEED = 20261201
N_BOOT = 200
LOGREG_GRID = [{"C": 0.2}, {"C": 1.0}]
REG = {
    "max_depth": 2,
    "learning_rate": 0.08,
    "max_iter": 80,
    "min_samples_leaf": 20,
    "l2_regularization": 1.0,
    "random_state": SEED,
}


def _assert_cols(cols: list[str]) -> None:
    blob = " ".join(cols).lower()
    for bad in BANNED_SUBSTRINGS:
        if bad in blob:
            raise SystemExit(f"banned feature substring {bad}")


def _train_idx(tr: np.ndarray, keep: np.ndarray | None) -> np.ndarray:
    if keep is None:
        return np.asarray(tr, dtype=int)
    return np.asarray([i for i in tr if keep[i]], dtype=int)


def _inner_C(x: np.ndarray, y: np.ndarray, groups: np.ndarray, w: np.ndarray | None) -> float:
    uniq = np.unique(groups)
    n_splits = min(3, int(len(uniq)))
    if n_splits < 2 or len(set(y.tolist())) < 2:
        return 0.2
    best_c, best_s = 0.2, -1.0
    gkf = GroupKFold(n_splits=n_splits)
    for grid in LOGREG_GRID:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            pred = _fit_logreg(x[tr], y[tr], x[va], C=grid["C"], w=None if w is None else w[tr])
            rec = auroc_auprc(y[va], pred)
            if rec.get("auprc") is not None:
                scores.append(float(rec["auprc"]))
        if scores and float(np.mean(scores)) > best_s:
            best_s = float(np.mean(scores))
            best_c = float(grid["C"])
    return best_c


def _fit_logreg(xtr: np.ndarray, ytr: np.ndarray, xte: np.ndarray, *, C: float, w: np.ndarray | None) -> np.ndarray:
    miss_tr = np.isnan(xtr)
    miss_te = np.isnan(xte)
    med = np.nanmedian(xtr, axis=0)
    use = np.isfinite(med)
    if np.any(use):
        filled_tr = np.where(np.isnan(xtr[:, use]), med[use], xtr[:, use])
        filled_te = np.where(np.isnan(xte[:, use]), med[use], xte[:, use])
        tr = np.hstack([filled_tr, miss_tr.astype(float)])
        te = np.hstack([filled_te, miss_te.astype(float)])
    else:
        tr = miss_tr.astype(float)
        te = miss_te.astype(float)
    scaler = StandardScaler()
    tr_s = scaler.fit_transform(tr)
    te_s = scaler.transform(te)
    clf = LogisticRegression(
        penalty="l2",
        C=float(C),
        solver="lbfgs",
        max_iter=800,
        class_weight=None if w is not None else "balanced",
        random_state=SEED,
    )
    clf.fit(tr_s, ytr, sample_weight=w)
    return clf.predict_proba(te_s)[:, 1]


def oof_logreg(
    x: np.ndarray,
    y_bin: np.ndarray,
    groups: np.ndarray,
    *,
    keep: np.ndarray | None = None,
    weights: np.ndarray | None = None,
    y_fit: np.ndarray | None = None,
) -> tuple[np.ndarray, list[dict[str, Any]]]:
    target = y_bin if y_fit is None else y_fit
    oof = np.full(len(y_bin), np.nan)
    chosen: list[dict[str, Any]] = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y_bin)), y_bin, groups)):
        tr_idx = _train_idx(tr, keep)
        finite = np.isfinite(target[tr_idx])
        tr_idx = tr_idx[finite]
        ytr = np.asarray(target[tr_idx], dtype=int)
        if tr_idx.size < 20 or len(set(ytr.tolist())) < 2:
            oof[te] = float(np.mean(y_bin[tr])) if tr.size else 0.0
            chosen.append({"fold": fold, "params": {"C": None}, "fallback": "mean"})
            continue
        w = None if weights is None else weights[tr_idx]
        c = _inner_C(x[tr_idx], ytr, groups[tr_idx], w)
        oof[te] = _fit_logreg(x[tr_idx], ytr, x[te], C=c, w=w)
        chosen.append({"fold": fold, "params": {"C": c}})
    return oof, chosen


def oof_reg(
    x: np.ndarray,
    y_bin: np.ndarray,
    groups: np.ndarray,
    target: np.ndarray,
    *,
    keep: np.ndarray | None = None,
    weights: np.ndarray | None = None,
) -> tuple[np.ndarray, list[dict[str, Any]]]:
    oof = np.full(len(y_bin), np.nan)
    chosen: list[dict[str, Any]] = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y_bin)), y_bin, groups)):
        tr_idx = _train_idx(tr, keep)
        finite = np.isfinite(target[tr_idx])
        tr_idx = tr_idx[finite]
        if tr_idx.size < 20:
            oof[te] = 0.0
            chosen.append({"fold": fold, "fallback": "zero"})
            continue
        w = None if weights is None else weights[tr_idx]
        model = HistGradientBoostingRegressor(**REG)
        model.fit(x[tr_idx], target[tr_idx], sample_weight=w)
        oof[te] = model.predict(x[te])
        chosen.append({"fold": fold, "params": dict(REG)})
    return oof, chosen


def _subset_metrics(y: np.ndarray, p: np.ndarray, keep: np.ndarray) -> dict[str, Any]:
    return auroc_auprc(y[keep].tolist(), p[keep].tolist())


def _pack_cand(
    cid: str,
    model: str,
    cols: list[str],
    oof: np.ndarray,
    y: np.ndarray,
    volume: np.ndarray,
    keep_clean: np.ndarray,
    chosen: list[dict[str, Any]],
) -> dict[str, Any]:
    _assert_cols(cols)
    gate = paired_delta_ci(y.tolist(), volume.tolist(), oof.tolist(), metric="auprc", seed=SEED, n_boot=N_BOOT)
    return {
        "id": cid,
        "model": model,
        "cols": cols,
        "fold_params": chosen,
        "metrics": auroc_auprc(y, oof),
        "paired_delta": gate,
        "passed": bool(gate.get("passed")),
        "subset_report": {
            "not_for_adoption": True,
            "metrics": _subset_metrics(y, oof, keep_clean),
        },
    }


def main() -> int:
    ensure_dirs()
    b = pack_train_bundle()
    y = b["y"]
    groups = b["groups"]
    volume = b["volume"]
    keep_a = b["keep_a"]
    keep_clean = b["keep_clean"]
    x = b["x_phys"]
    x_mut = b["x_mut"]
    w = b["weights"]
    delta = b["delta"]
    delta_doc = b["delta_doc"]
    y_mut = b["y_mut"]
    cols = list(b["phys_cols"])
    mut_cols = list(b["mut_cols"])
    print(json.dumps({"stage": "protein_oof", "n": int(len(y)), "n_proteins": int(len(set(groups.tolist())))}, ensure_ascii=False), flush=True)

    out: list[dict[str, Any]] = []
    print(json.dumps({"candidate": "A"}, ensure_ascii=False), flush=True)
    oof_a, ch_a = oof_logreg(x, y, groups, keep=keep_a)
    out.append(_pack_cand("A_clean_labels", "logreg", cols, oof_a, y, volume, keep_clean, ch_a))

    print(json.dumps({"candidate": "B"}, ensure_ascii=False), flush=True)
    oof_b, ch_b = oof_reg(x, y, groups, delta)
    out.append(_pack_cand("B_regress_logfc", "hgbr", cols, oof_b, y, volume, keep_clean, ch_b))

    print(json.dumps({"candidate": "C"}, ensure_ascii=False), flush=True)
    oof_c, ch_c = oof_logreg(x, y, groups, weights=w)
    out.append(_pack_cand("C_soft_weights", "logreg", cols, oof_c, y, volume, keep_clean, ch_c))

    print(json.dumps({"candidate": "D"}, ensure_ascii=False), flush=True)
    oof_d, ch_d = oof_reg(x, y, groups, delta_doc)
    out.append(_pack_cand("D_local_chembl_median", "hgbr", cols, oof_d, y, volume, keep_clean, ch_d))

    print(json.dumps({"candidate": "E"}, ensure_ascii=False), flush=True)
    oof_e, ch_e = oof_reg(x_mut, y, groups, y_mut)
    out.append(_pack_cand("E_mutation_aggregate", "hgbr", mut_cols, oof_e, y, volume, keep_clean, ch_e))

    print(json.dumps({"candidate": "F"}, ensure_ascii=False), flush=True)
    oof_f, ch_f = oof_reg(x, y, groups, delta_doc, keep=keep_a, weights=w)
    out.append(_pack_cand("F_A_plus_C_plus_D_reg", "hgbr", cols, oof_f, y, volume, keep_clean, ch_f))

    print(json.dumps({"stage": "scaffold_secondary"}, ensure_ascii=False), flush=True)
    oof_scf, ch_scf = oof_reg(x, y, b["scaffolds"], delta_doc, keep=keep_a, weights=w)
    scf_gate = paired_delta_ci(y.tolist(), volume.tolist(), oof_scf.tolist(), metric="auprc", seed=SEED, n_boot=N_BOOT)

    passed = [r for r in out if r.get("passed")]
    passed.sort(key=lambda r: float((r.get("paired_delta") or {}).get("delta") or -999), reverse=True)
    best = passed[0]["id"] if passed else None
    noise_ceiling = (not passed) and all(
        (r.get("paired_delta") or {}).get("delta") is not None and float((r.get("paired_delta") or {}).get("delta")) < 0.01
        for r in out
    )
    vol_sub = _subset_metrics(y, volume, keep_clean)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/l3-v3-plan.md",
        "status": "ok" if passed else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l3-small-0.1",
        "official_test_used": False,
        "n_frozen_test_held_out": len(b["test"]),
        "n": int(len(y)),
        "n_proteins": int(len(set(groups.tolist()))),
        "n_pos": int(y.sum()),
        "seed": SEED,
        "n_boot": N_BOOT,
        "denoise_status": b.get("denoise_status"),
        "baseline": "volume_rule",
        "volume_rule": auroc_auprc(y.tolist(), volume.tolist()),
        "label_repair": {
            "A_train_keep": b["spec_a"],
            "clean_subset": b["clean"],
            "note": "Main metrics use original y on all train-fold rows. Subset is not the gate.",
        },
        "candidates": out,
        "passed_ids": [r["id"] for r in passed],
        "best_passed": best,
        "sample_or_noise_ceiling": bool(noise_ceiling),
        "subset_report": {
            "not_for_adoption": True,
            "n": int(keep_clean.sum()),
            "n_pos": int(y[keep_clean].sum()),
            "volume_rule": vol_sub,
            "candidates": {r["id"]: r["subset_report"]["metrics"] for r in out},
        },
        "scaffold_secondary": {
            "note": "InChIKey-14 GroupKFold of F; not used for adoption.",
            "metrics": auroc_auprc(y, oof_scf),
            "paired_delta": scf_gate,
            "fold_params": ch_scf,
        },
        "leakage": {
            "p2rank_in_features": False,
            "fpocket_in_features": False,
            "test_accessions_scored": False,
            "missing_filled_with_zero": False,
            "eval_labels_cleaned": False,
            "bindingdb_used": False,
            "network_download": False,
        },
        "note": (
            "Train accessions only. Product remains the volume rule unless a candidate passes the preregistered "
            "AUPRC gate on the original full labels. Frozen test not scored. Clean-subset numbers are not a pass."
        ),
    }
    dest = RESULTS / "l3_v3_gate.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    summary = {
        "status": payload["status"],
        "best_passed": best,
        "deltas": {r["id"]: (r.get("paired_delta") or {}).get("delta") for r in out},
        "passed": payload["passed_ids"],
        "subset_volume_auprc": vol_sub.get("auprc"),
        "wrote_official_metrics": False,
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
