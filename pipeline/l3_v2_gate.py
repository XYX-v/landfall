"""L3 v2 train-fold gate. Frozen 55 test proteins are not scored. Volume rule is the product baseline."""

from __future__ import annotations

import json
import sys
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

from landfall.l3_chembl import PHYSCHEM, rule_score  # noqa: E402
from landfall.l3_v2_features import (  # noqa: E402
    HOTSPOT_FEATURES,
    INTERACT_FEATURES,
    RANK_FEATURES,
    RDKIT_FEATURES,
    SMALL_MUT,
    STRUCT_DIST_FEATURES,
    apply_hotspot,
    assert_no_banned,
    attach_compound_side,
    attach_protein_ranks,
    attach_struct_lookup,
    empty_struct_dist,
    hotspot_tables,
)
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l3_v2_data import (  # noqa: E402
    N_BOOT,
    SEED,
    build_ligand_index,
    frozen_test_accessions,
    load_train_rows,
    matrix,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402

# seed 20261201 and n_boot 200 are imported as SEED / N_BOOT from pipeline.l3_v2_data
LOGREG_GRID = [{"C": 0.2}, {"C": 1.0}]
TREE_GRID = [
    {"max_depth": 1, "min_samples_leaf": 20, "l2_regularization": 1.0, "max_iter": 80, "learning_rate": 0.08},
    {"max_depth": 2, "min_samples_leaf": 50, "l2_regularization": 5.0, "max_iter": 80, "learning_rate": 0.05},
]
BLEND_W = (0.3, 0.5, 0.7, 0.9)


def _volume(rows: list[dict[str, Any]]) -> np.ndarray:
    return np.array([abs(float(r["delta_volume"])) if r.get("delta_volume") is not None else float(rule_score(r, kind="volume") or 0.0) for r in rows], dtype=float)


def _load_ligand_map(rows: list[dict[str, Any]]) -> dict[str, Any]:
    path = RESULTS / "l3_v2_ligand_by_pos.json"
    if path.exists():
        raw = json.loads(path.read_text(encoding="utf-8"))
        by_acc_pos: dict[str, dict[int, dict[str, float | None]]] = {}
        for acc, posmap in raw.items():
            by_acc_pos[str(acc)] = {int(p): dict(rec) for p, rec in posmap.items()}
        cov_path = RESULTS / "l3_v2_ligand_index.json"
        coverage = json.loads(cov_path.read_text(encoding="utf-8")).get("coverage") if cov_path.exists() else {"source": "l3_v2_ligand_by_pos.json"}
        return {"by_acc_pos": by_acc_pos, "coverage": coverage}
    return build_ligand_index(rows)


def _prep_logreg(x_train: np.ndarray) -> dict[str, Any]:
    miss = np.isnan(x_train)
    med = np.nanmedian(x_train, axis=0)
    use = np.isfinite(med)
    return {"med": med, "use": use, "n_value": int(use.sum()), "n_miss": int(x_train.shape[1])}


def _apply_logreg_x(x: np.ndarray, spec: dict[str, Any]) -> np.ndarray:
    miss = np.isnan(x).astype(np.float64)
    use = spec["use"]
    parts = [miss]
    if np.any(use):
        filled = np.where(np.isnan(x[:, use]), spec["med"][use], x[:, use])
        parts = [filled, miss]
    stacked = np.hstack(parts)
    return stacked


def _fit_logreg(xtr: np.ndarray, ytr: np.ndarray, xte: np.ndarray, *, C: float) -> np.ndarray:
    spec = _prep_logreg(xtr)
    tr = _apply_logreg_x(xtr, spec)
    te = _apply_logreg_x(xte, spec)
    scaler = StandardScaler()
    tr_s = scaler.fit_transform(tr)
    te_s = scaler.transform(te)
    clf = LogisticRegression(
        penalty="l2",
        C=float(C),
        solver="lbfgs",
        max_iter=800,
        class_weight="balanced",
        random_state=SEED,
    )
    clf.fit(tr_s, ytr)
    return clf.predict_proba(te_s)[:, 1]


def _fit_tree(xtr: np.ndarray, ytr: np.ndarray, xte: np.ndarray, params: dict[str, Any]) -> np.ndarray:
    clf = HistGradientBoostingClassifier(
        random_state=SEED,
        max_depth=int(params["max_depth"]),
        learning_rate=float(params["learning_rate"]),
        max_iter=int(params["max_iter"]),
        min_samples_leaf=int(params["min_samples_leaf"]),
        l2_regularization=float(params["l2_regularization"]),
    )
    clf.fit(xtr, ytr)
    return clf.predict_proba(xte)[:, 1]


def _inner_pick_logreg(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict[str, Any]:
    uniq = np.unique(groups)
    n_splits = min(3, int(len(uniq)))
    if n_splits < 2 or len(set(y.tolist())) < 2:
        return {"C": 0.2}
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    best_s = -1.0
    for grid in LOGREG_GRID:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            pred = _fit_logreg(x[tr], y[tr], x[va], C=grid["C"])
            rec = auroc_auprc(y[va], pred)
            if rec.get("auprc") is not None:
                scores.append(float(rec["auprc"]))
        if scores and float(np.mean(scores)) > best_s:
            best_s = float(np.mean(scores))
            best = dict(grid)
    return best or {"C": 0.2}


def _inner_pick_tree(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict[str, Any]:
    uniq = np.unique(groups)
    n_splits = min(3, int(len(uniq)))
    if n_splits < 2 or len(set(y.tolist())) < 2:
        return dict(TREE_GRID[0])
    gkf = GroupKFold(n_splits=n_splits)
    best = None
    best_s = -1.0
    for grid in TREE_GRID:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
                continue
            pred = _fit_tree(x[tr], y[tr], x[va], grid)
            rec = auroc_auprc(y[va], pred)
            if rec.get("auprc") is not None:
                scores.append(float(rec["auprc"]))
        if scores and float(np.mean(scores)) > best_s:
            best_s = float(np.mean(scores))
            best = dict(grid)
    return best or dict(TREE_GRID[0])


def _oof_model(x: np.ndarray, y: np.ndarray, groups: np.ndarray, *, kind: str) -> tuple[np.ndarray, list[dict[str, Any]]]:
    oof = np.full(len(y), np.nan)
    chosen: list[dict[str, Any]] = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups)):
        if kind == "logreg":
            params = _inner_pick_logreg(x[tr], y[tr], groups[tr])
            oof[te] = _fit_logreg(x[tr], y[tr], x[te], C=params["C"])
        else:
            params = _inner_pick_tree(x[tr], y[tr], groups[tr])
            oof[te] = _fit_tree(x[tr], y[tr], x[te], params)
        chosen.append({"fold": fold, "params": params})
    return oof, chosen


def _volume_norm(train_v: np.ndarray, test_v: np.ndarray) -> np.ndarray:
    finite = train_v[np.isfinite(train_v)]
    if finite.size == 0:
        return np.full(len(test_v), np.nan)
    lo, hi = float(np.min(finite)), float(np.max(finite))
    if hi <= lo:
        return np.full(len(test_v), np.nan)
    out = (test_v - lo) / (hi - lo)
    return np.clip(out, 0.0, 1.0)


def _oof_blend(volume: np.ndarray, model: np.ndarray, y: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, list[dict[str, Any]]]:
    oof = np.full(len(y), np.nan)
    chosen: list[dict[str, Any]] = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups)):
        v_tr_n = _volume_norm(volume[tr], volume[tr])
        v_te_n = _volume_norm(volume[tr], volume[te])
        best_w, best_s = 0.5, -1.0
        for w in BLEND_W:
            pred = w * v_tr_n + (1.0 - w) * model[tr]
            rec = auroc_auprc(y[tr], pred)
            if rec.get("auprc") is not None and float(rec["auprc"]) > best_s:
                best_s = float(rec["auprc"])
                best_w = w
        oof[te] = best_w * v_te_n + (1.0 - best_w) * model[te]
        chosen.append({"fold": fold, "w": best_w, "train_auprc": best_s})
    return oof, chosen


def _with_hotspot(subset: list[dict[str, Any]], tables: dict[str, dict]) -> list[dict[str, Any]]:
    copies = [dict(r) for r in subset]
    apply_hotspot(copies, tables)
    return copies


def _oof_hotspot_model(rows: list[dict[str, Any]], y: np.ndarray, groups: np.ndarray, cols: list[str], *, kind: str) -> tuple[np.ndarray, list[dict[str, Any]]]:
    oof = np.full(len(y), np.nan)
    chosen: list[dict[str, Any]] = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(y)), y, groups)):
        tables = hotspot_tables([rows[i] for i in tr])
        train_rows = _with_hotspot([rows[i] for i in tr], tables)
        test_rows = _with_hotspot([rows[i] for i in te], tables)
        xtr = matrix(train_rows, cols)
        xte = matrix(test_rows, cols)
        if kind == "logreg":
            params = _inner_pick_logreg(xtr, y[tr], groups[tr])
            oof[te] = _fit_logreg(xtr, y[tr], xte, C=params["C"])
        else:
            params = _inner_pick_tree(xtr, y[tr], groups[tr])
            oof[te] = _fit_tree(xtr, y[tr], xte, params)
        chosen.append({"fold": fold, "params": params})
    return oof, chosen


def _candidate_x(rows: list[dict[str, Any]], cand: dict[str, Any]) -> tuple[np.ndarray, list[str]]:
    cols = list(cand["cols"])
    assert_no_banned(cols)
    return matrix(rows, cols), cols


def main() -> int:
    ensure_dirs()
    test = frozen_test_accessions()
    rows = load_train_rows()
    for row in rows:
        v = row.get("delta_volume")
        row["abs_delta_volume"] = None if v is None else abs(float(v))
        for key, val in empty_struct_dist().items():
            row.setdefault(key, val)
    lig = _load_ligand_map(rows)
    attach_struct_lookup(rows, lig["by_acc_pos"])
    used_rdkit = attach_compound_side(rows)
    attach_protein_ranks(rows)
    y = np.array([int(r["y"]) for r in rows], dtype=int)
    groups = np.array([str(r["accession"]) for r in rows])
    scaffolds = np.array([str(r.get("scaffold") or r.get("molregno") or i) for i, r in enumerate(rows)])
    volume = _volume(rows)
    phys = SMALL_MUT + ["n_subs", "abs_delta_volume"]
    candidates: list[dict[str, Any]] = [
        {"id": "logreg_physchem", "model": "logreg", "cols": list(phys), "hotspot": False},
        {"id": "tree_physchem", "model": "tree", "cols": list(phys), "hotspot": False},
        {"id": "struct_dist+logreg", "model": "logreg", "cols": phys + STRUCT_DIST_FEATURES, "hotspot": False},
        {"id": "interact+logreg", "model": "logreg", "cols": phys + PHYSCHEM + RDKIT_FEATURES + INTERACT_FEATURES, "hotspot": False},
        {"id": "rank+logreg", "model": "logreg", "cols": phys + RANK_FEATURES, "hotspot": False},
        {"id": "hotspot+logreg", "model": "logreg", "cols": phys + HOTSPOT_FEATURES, "hotspot": True},
        {
            "id": "all_small",
            "model": "logreg",
            "cols": phys + STRUCT_DIST_FEATURES + PHYSCHEM + RDKIT_FEATURES + INTERACT_FEATURES + RANK_FEATURES + HOTSPOT_FEATURES,
            "hotspot": True,
        },
        {
            "id": "all_small_tree",
            "model": "tree",
            "cols": phys + STRUCT_DIST_FEATURES + PHYSCHEM + RDKIT_FEATURES + INTERACT_FEATURES + RANK_FEATURES + HOTSPOT_FEATURES,
            "hotspot": True,
        },
    ]
    print(json.dumps({"stage": "protein_oof", "n": len(rows), "n_cand": len(candidates), "rdkit": used_rdkit}, ensure_ascii=False), flush=True)
    oof_store: dict[str, np.ndarray] = {}
    rows_out: list[dict[str, Any]] = []
    for cand in candidates:
        print(json.dumps({"candidate": cand["id"]}, ensure_ascii=False), flush=True)
        cols = list(cand["cols"])
        assert_no_banned(cols)
        if cand.get("hotspot"):
            oof, chosen = _oof_hotspot_model(rows, y, groups, cols, kind=cand["model"])
        else:
            x, cols = _candidate_x(rows, cand)
            oof, chosen = _oof_model(x, y, groups, kind=cand["model"])
        oof_store[cand["id"]] = oof
        gate = paired_delta_ci(y.tolist(), volume.tolist(), oof.tolist(), metric="auprc", seed=SEED, n_boot=N_BOOT)
        rows_out.append(
            {
                "id": cand["id"],
                "model": cand["model"],
                "cols": cols,
                "fold_params": chosen,
                "metrics": auroc_auprc(y, oof),
                "paired_delta": gate,
                "passed": bool(gate.get("passed")),
            }
        )
    logreg_oof = oof_store["logreg_physchem"]
    blend, blend_w = _oof_blend(volume, logreg_oof, y, groups)
    gate_blend = paired_delta_ci(y.tolist(), volume.tolist(), blend.tolist(), metric="auprc", seed=SEED, n_boot=N_BOOT)
    rows_out.append(
        {
            "id": "stack_volume",
            "model": "blend",
            "cols": ["abs_delta_volume", "p_logreg_physchem"],
            "fold_params": blend_w,
            "metrics": auroc_auprc(y, blend),
            "paired_delta": gate_blend,
            "passed": bool(gate_blend.get("passed")),
        }
    )
    print(json.dumps({"stage": "scaffold_secondary"}, ensure_ascii=False), flush=True)
    x_phys = matrix(rows, phys)
    scf_oof, scf_params = _oof_model(x_phys, y, scaffolds, kind="logreg")
    scf_gate = paired_delta_ci(y.tolist(), volume.tolist(), scf_oof.tolist(), metric="auprc", seed=SEED, n_boot=N_BOOT)
    passed = [r for r in rows_out if r.get("passed")]
    passed.sort(key=lambda r: float((r.get("paired_delta") or {}).get("delta") or -999), reverse=True)
    best = passed[0]["id"] if passed else None
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/l3-v2-plan.md",
        "status": "ok" if passed else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l3-small-0.1",
        "official_test_used": False,
        "n_frozen_test_held_out": len(test),
        "n": len(rows),
        "n_proteins": len(set(groups.tolist())),
        "n_pos": int(y.sum()),
        "seed": SEED,
        "n_boot": N_BOOT,
        "rdkit_used": used_rdkit,
        "ligand_coverage": lig.get("coverage"),
        "baseline": "volume_rule",
        "volume_rule": auroc_auprc(y.tolist(), volume.tolist()),
        "candidates": rows_out,
        "passed_ids": [r["id"] for r in passed],
        "best_passed": best,
        "scaffold_secondary": {
            "note": "InChIKey-14 GroupKFold; not used for adoption.",
            "logreg_physchem": auroc_auprc(y, scf_oof),
            "paired_delta": scf_gate,
            "fold_params": scf_params,
        },
        "leakage": {
            "p2rank_in_features": False,
            "fpocket_in_features": False,
            "test_accessions_scored": False,
            "missing_filled_with_zero": False,
            "hotspot_from_test_or_external_list": False,
        },
        "note": "Train accessions only. Product remains the volume rule unless a candidate passes the preregistered AUPRC gate. Frozen test not scored.",
    }
    (RESULTS / "l3_v2_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    summary = {
        "status": payload["status"],
        "best_passed": best,
        "deltas": {r["id"]: (r.get("paired_delta") or {}).get("delta") for r in rows_out},
        "passed": payload["passed_ids"],
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
