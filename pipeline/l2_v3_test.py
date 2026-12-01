"""Score frozen L2 32 once after the L2 v3 train-fold gate. Does not overwrite l2-evo-0.1."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import attach_l2_v2_features, cols_for  # noqa: E402
from landfall.l2_v3_features import (  # noqa: E402
    POCKET2S_FEATURES,
    apply_fold_pca,
    attach_l2_v3_row_features,
    cols_for_v3,
    embedding_matrix,
    fit_fold_pca,
    pca_column_names,
    pocket_stage_feature_rows,
)
from landfall.ml_metrics import auroc_auprc, bootstrap_ci, paired_delta_ci, per_group_metrics  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO, _overlay  # noqa: E402
from pipeline.l2_evo_test import _ensure_af, _external_baselines, _fill_missing_caches, _metric_slice  # noqa: E402
from pipeline.l2_v2_gate import (  # noqa: E402
    _frozen_gbdt_params,
    _frozen_test_set,
    _inner_search,
    _is_frozen,
    build_train,
)
from pipeline.l2_v3_embed import ensure_hidden, load_hidden  # noqa: E402
from pipeline.l2_v3_gate import CANDIDATES, _gbdt_fit, _logp_tables  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import matrix, residue_rows  # noqa: E402

VERSION = "l2-evo-0.2"
FROZEN_USE_COUNT = 4
BOOT_SEED = 20261201
N_BOOT = 200
MIN_DELTA = 0.01
PREREGISTERED_AT = "2026-12-02T01:23:28+08:00"
OFFICIAL_METRIC_PATHS = (
    RESULTS / "models" / "l2" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.1" / "metrics.json",
)


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def spec_by_id(cand_id: str) -> dict[str, Any]:
    for cand in CANDIDATES:
        if cand["id"] == cand_id:
            return cand
    raise KeyError(cand_id)


def select_best_candidate(gate: dict[str, Any], *, embed_available: bool) -> dict[str, Any]:
    """Max train-fold Δ among combinations whose dependencies can be built on test proteins."""
    ranked: list[tuple[float, dict[str, Any], dict[str, Any]]] = []
    for rec in gate.get("candidates") or []:
        cid = rec.get("id")
        try:
            spec = spec_by_id(str(cid))
        except KeyError:
            continue
        if int(spec.get("embed") or 0) and not embed_available:
            continue
        delta = (rec.get("paired_delta") or {}).get("delta")
        if delta is None:
            continue
        ranked.append((float(delta), rec, spec))
    if not ranked:
        raise RuntimeError("no L2 v3 candidate with usable test-protein dependencies")
    ranked.sort(key=lambda item: -item[0])
    delta, rec, spec = ranked[0]
    return {"id": spec["id"], "spec": spec, "gate": rec, "delta": delta}


def adoption_decision(
    *,
    test_auprc: float | None,
    baseline_auprc: float | None,
    paired_ci_lower: float | None,
    min_delta: float = MIN_DELTA,
) -> bool:
    if test_auprc is None or baseline_auprc is None or paired_ci_lower is None:
        return False
    return bool(float(test_auprc) >= float(baseline_auprc) + float(min_delta) and float(paired_ci_lower) > 0.0)


def _snapshot(paths: tuple[Path, ...]) -> dict[str, tuple[int, int] | None]:
    out: dict[str, tuple[int, int] | None] = {}
    for path in paths:
        if not path.exists():
            out[str(path)] = None
            continue
        st = path.stat()
        out[str(path)] = (int(st.st_size), int(st.st_mtime_ns))
    return out


def _assert_unchanged(before: dict[str, tuple[int, int] | None], paths: tuple[Path, ...]) -> None:
    after = _snapshot(paths)
    if after != before:
        raise RuntimeError(f"official metrics.json changed: {before} -> {after}")


def _rows_for_gene(gene: dict[str, Any]) -> tuple[list[dict[str, Any]], list]:
    symbol, acc = gene.get("symbol"), gene.get("uniprot")
    path = _af_path(acc)
    if path is None or not symbol or not acc:
        return [], []
    trace = add_pocket_features(add_geometry(read_ca_trace(path)))
    built = residue_rows(symbol, acc, trace, gene, {})
    by_pos = {int(t["pos"]): t for t in trace}
    rows = []
    for row in built:
        copy = _overlay(row, acc)
        atom = by_pos.get(int(copy["protein_pos"])) or {}
        copy["ca_x"] = atom.get("x")
        copy["ca_y"] = atom.get("y")
        copy["ca_z"] = atom.get("z")
        rows.append(copy)
    return rows, trace


def build_test(frozen: set[str], labels: dict[str, Any]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    traces: dict[str, list] = {}
    genes_by_symbol: dict[str, dict[str, Any]] = {}
    for gene in labels.get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or not acc:
            continue
        if not _is_frozen(symbol, acc, frozen):
            continue
        built, trace = _rows_for_gene(gene)
        if not built:
            print({"split": "test", "symbol": symbol, "n": 0, "skip": "no_af_or_rows"}, flush=True)
            continue
        traces[str(symbol)] = trace
        genes_by_symbol[str(symbol)] = gene
        rows.extend(built)
        print({"split": "test", "symbol": symbol, "n": len(built)}, flush=True)
    attach_l2_v2_features(rows)
    return {"rows": rows, "traces": traces, "genes": genes_by_symbol}


def _embed_missing(embed: np.ndarray) -> np.ndarray:
    return np.where(np.all(np.isfinite(embed), axis=1), 0.0, 1.0).reshape(-1, 1)


def attach_pca_train_test(
    x_tr: np.ndarray,
    x_te: np.ndarray,
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
    n_pca: int,
) -> tuple[np.ndarray, np.ndarray, Any]:
    """Fit PCA on train embeddings only; missing rows stay NaN, never filled with 0."""
    pca = fit_fold_pca(embed_tr, n_pca)
    pcs_tr = apply_fold_pca(pca, embed_tr, n_pca)
    pcs_te = apply_fold_pca(pca, embed_te, n_pca)
    x_tr_out = np.hstack([x_tr, pcs_tr, _embed_missing(embed_tr)])
    x_te_out = np.hstack([x_te, pcs_te, _embed_missing(embed_te)])
    return x_tr_out, x_te_out, pca


def _feature_names(spec: dict[str, Any]) -> list[str]:
    n_pca = int(spec.get("embed") or 0)
    cols = list(L2_EVO) + cols_for(seq=True, struct=True, zscore=True)
    cols = cols + cols_for_v3(spatial=bool(spec["spatial"]), rankz=bool(spec["rankz"]), pocket2s=False)
    if n_pca:
        cols = cols + pca_column_names(n_pca)
    if spec.get("pocket2s"):
        cols = cols + list(POCKET2S_FEATURES)
    leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    return cols


def _embed_available(test_accs: list[str], train_dim: int | None) -> bool:
    if not train_dim:
        return False
    for acc in test_accs:
        arr = load_hidden(acc)
        if arr is not None and arr.ndim == 2 and int(arr.shape[1]) == int(train_dim):
            return True
    return False


def _train_embed_dim(train_accs: list[str]) -> int | None:
    for acc in train_accs:
        arr = load_hidden(acc)
        if arr is not None and arr.ndim == 2 and arr.shape[1] > 0:
            return int(arr.shape[1])
    return None


def fit_predict(
    spec: dict[str, Any],
    train_rows: list[dict[str, Any]],
    test_rows: list[dict[str, Any]],
    train_traces: dict[str, list],
    test_traces: dict[str, list],
    embed_tr: np.ndarray,
    embed_te: np.ndarray,
    frozen_params: dict[str, Any],
) -> dict[str, Any]:
    y_tr = np.array([int(r["y"]) for r in train_rows], dtype=np.int32)
    groups = np.array([r["symbol"] for r in train_rows])
    n_pca = int(spec.get("embed") or 0)
    base_cols = list(L2_EVO) + cols_for(seq=True, struct=True, zscore=True)
    extra = cols_for_v3(spatial=bool(spec["spatial"]), rankz=bool(spec["rankz"]), pocket2s=False)
    cols = base_cols + extra
    leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    x_tr = matrix(train_rows, cols)
    x_te = matrix(test_rows, cols)
    pca = None
    if n_pca:
        x_tr, x_te, pca = attach_pca_train_test(x_tr, x_te, embed_tr, embed_te, n_pca)
        print({"stage": "pca", "n_pca": n_pca, "fitted": pca is not None}, flush=True)
    clf1 = None
    if spec.get("pocket2s"):
        clf1 = _gbdt_fit(x_tr, y_tr, frozen_params)
        p_tr = clf1.predict_proba(x_tr)[:, 1]
        p_te = clf1.predict_proba(x_te)[:, 1]
        p2_tr = pocket_stage_feature_rows(train_rows, range(len(train_rows)), p_tr, train_traces)
        p2_te = pocket_stage_feature_rows(test_rows, range(len(test_rows)), p_te, test_traces)
        x_tr = np.hstack([x_tr, p2_tr])
        x_te = np.hstack([x_te, p2_te])
        print({"stage": "pocket2s", "train_finite": int(np.isfinite(p2_tr).sum())}, flush=True)
    seed = int(frozen_params.get("seed") or 20261119)
    chosen = _inner_search(x_tr, y_tr, groups, seed=seed)
    print({"stage": "search", "params": chosen}, flush=True)
    clf2 = _gbdt_fit(x_tr, y_tr, chosen)
    pred = clf2.predict_proba(x_te)[:, 1]
    return {
        "pred": pred,
        "model": clf2,
        "stage1": clf1,
        "pca": pca,
        "params": chosen,
        "n_features": int(x_tr.shape[1]),
        "feature_cols": _feature_names(spec),
    }


def main() -> int:
    ensure_dirs()
    dest = RESULTS / "l2_v3_test.json"
    dest_dir = RESULTS / "models" / VERSION
    if dest.exists():
        print(json.dumps({"status": "skipped", "reason": "frozen 32 already scored; results/l2_v3_test.json exists"}), flush=True)
        return 0
    official_before = _snapshot(OFFICIAL_METRIC_PATHS)
    gate = _load(RESULTS / "l2_v3_gate.json")
    if not gate.get("best_passed"):
        print(json.dumps({"status": "skipped", "reason": "train-fold gate did not pass"}), flush=True)
        return 0
    evo_test = _load(RESULTS / "l2_evo_test.json")
    baseline_auprc = float((evo_test.get("test") or {}).get("auprc"))
    baseline_auroc = float((evo_test.get("test") or {}).get("auroc"))
    official = _load(RESULTS / "models" / "l2" / "metrics.json")
    frozen = _frozen_test_set(official)
    labels = _load(RESULTS / "l2_labels.json")
    test_genes = []
    for gene in labels.get("genes") or []:
        if _is_frozen(gene.get("symbol"), gene.get("uniprot"), frozen):
            test_genes.append(gene)
    test_accs = [str(g["uniprot"]) for g in test_genes if g.get("uniprot")]
    cache_log = _fill_missing_caches(test_accs)
    _ensure_af(test_accs)
    print({"stage": "build_train"}, flush=True)
    train_pack = build_train()
    train_rows = train_pack["rows"]
    print({"stage": "build_test", "n_frozen": len(frozen)}, flush=True)
    test_pack = build_test(frozen, labels)
    test_rows = test_pack["rows"]
    if not train_rows or not test_rows:
        raise RuntimeError(f"empty split: n_train={len(train_rows)} n_test={len(test_rows)}")
    logp_by_acc = _logp_tables(train_rows + test_rows)
    attach_l2_v3_row_features(train_rows, logp_by_acc)
    attach_l2_v3_row_features(test_rows, logp_by_acc)
    train_accs = sorted({str(r.get("uniprot") or "") for r in train_rows if r.get("uniprot")})
    accs = sorted(set(train_accs) | set(test_accs))
    print({"stage": "embed", "n_acc": len(accs), "n_test_acc": len(test_accs)}, flush=True)
    embed_info = ensure_hidden(accs)
    train_dim = _train_embed_dim(train_accs)
    embed_ok = _embed_available(test_accs, train_dim)
    chosen = select_best_candidate(gate, embed_available=embed_ok)
    spec = chosen["spec"]
    print({"stage": "candidate", "id": chosen["id"], "embed_available": embed_ok, "train_delta": chosen["delta"]}, flush=True)
    hidden_by_acc = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            hidden_by_acc[acc] = arr
    embed_tr = embedding_matrix(train_rows, hidden_by_acc)
    embed_te = embedding_matrix(test_rows, hidden_by_acc)
    frozen_params = _frozen_gbdt_params()
    fitted = fit_predict(
        spec,
        train_rows,
        test_rows,
        train_pack["traces"],
        test_pack["traces"],
        embed_tr,
        embed_te,
        frozen_params,
    )
    evo_model = pickle.load((RESULTS / "models" / "l2-evo-0.1" / "gbdt.pkl").open("rb"))
    pred_base = evo_model.predict_proba(matrix(test_rows, L2_EVO))[:, 1]
    pred = fitted["pred"]
    y_test = [int(r["y"]) for r in test_rows]
    point = auroc_auprc(y_test, pred.tolist())
    ci = bootstrap_ci(y_test, pred.tolist(), n_boot=N_BOOT, seed=BOOT_SEED)
    paired = paired_delta_ci(y_test, pred_base.tolist(), pred.tolist(), metric="auprc", seed=BOOT_SEED, n_boot=N_BOOT)
    base_point = auroc_auprc(y_test, pred_base.tolist())
    ci_lower = None if not paired.get("delta_ci") else float(paired["delta_ci"][0])
    adopt = adoption_decision(
        test_auprc=None if point.get("auprc") is None else float(point["auprc"]),
        baseline_auprc=baseline_auprc,
        paired_ci_lower=ci_lower,
    )
    scored = [{**r, "p": float(p)} for r, p in zip(test_rows, pred)]
    n_llr = sum(1 for r in test_rows if r.get("esm_llr_missing") == 0.0) / max(len(test_rows), 1)
    n_emb = int(np.all(np.isfinite(embed_te), axis=1).sum()) / max(len(test_rows), 1) if embed_te.size else 0.0
    dest_dir.mkdir(parents=True, exist_ok=True)
    pickle.dump(fitted["model"], (dest_dir / "gbdt.pkl").open("wb"))
    if fitted["stage1"] is not None:
        pickle.dump(fitted["stage1"], (dest_dir / "gbdt_stage1.pkl").open("wb"))
    if fitted["pca"] is not None:
        pickle.dump(fitted["pca"], (dest_dir / "pca.pkl").open("wb"))
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "preregistered_at": PREREGISTERED_AT,
        "model_version": VERSION,
        "replaces_l2_evo_0_1": adopt,
        "adopted": adopt,
        "official_test_used": True,
        "frozen_test_use_count": FROZEN_USE_COUNT,
        "candidate_id": chosen["id"],
        "candidate_train_delta": chosen["delta"],
        "embed_available": embed_ok,
        "n_train": len(train_rows),
        "n_test": len(test_rows),
        "n_train_proteins": len({r["symbol"] for r in train_rows}),
        "n_test_proteins": len({r["symbol"] for r in test_rows}),
        "feature_cols": fitted["feature_cols"],
        "n_features": fitted["n_features"],
        "params_stage1": frozen_params,
        "params": fitted["params"],
        "test": point,
        "test_ci": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "l2_evo_0_1_test": {
            "auroc": baseline_auroc,
            "auprc": baseline_auprc,
            "rescored": base_point,
        },
        "delta_vs_l2_evo_0_1": {
            "auroc": None if point.get("auroc") is None else float(point["auroc"]) - baseline_auroc,
            "auprc": None if point.get("auprc") is None else float(point["auprc"]) - baseline_auprc,
        },
        "paired_vs_l2_evo_0_1": {
            "n": paired.get("n"),
            "metric": paired.get("metric"),
            "delta": paired.get("delta"),
            "delta_ci": paired.get("delta_ci"),
            "n_boot": paired.get("n_boot"),
            "passed": paired.get("passed"),
            "base": paired.get("base"),
            "new": paired.get("new"),
        },
        "per_gene": per_group_metrics(scored, score_key="p"),
        "comparison": {
            "l2_evo_0_2": {**point, "auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
            "l2_evo_0_1": _metric_slice(evo_test.get("test")),
            "external_baselines": _external_baselines(),
        },
        "coverage_train": {
            "msa": sum(1 for r in train_rows if r.get("cons_missing") == 0.0) / max(len(train_rows), 1),
            "esm": sum(1 for r in train_rows if r.get("esm_missing") == 0.0) / max(len(train_rows), 1),
            "esm_llr": sum(1 for r in train_rows if r.get("esm_llr_missing") == 0.0) / max(len(train_rows), 1),
            "esm_hidden_rows": int(np.all(np.isfinite(embed_tr), axis=1).sum()) / max(len(train_rows), 1) if embed_tr.size else 0.0,
        },
        "coverage_test": {
            "msa": sum(1 for r in test_rows if r.get("cons_missing") == 0.0) / max(len(test_rows), 1),
            "esm": sum(1 for r in test_rows if r.get("esm_missing") == 0.0) / max(len(test_rows), 1),
            "esm_llr": n_llr,
            "esm_hidden_rows": n_emb,
        },
        "cache_fill": cache_log,
        "embed": {k: embed_info.get(k) for k in ("status", "model", "device", "gpu", "n_requested", "n_reused", "n_written", "n_skipped")},
        "train_gate": {
            k: gate.get(k)
            for k in ("status", "n", "n_proteins", "best_id", "best_passed", "gate", "coverage")
        },
        "adoption_rule": {
            "test_auprc_min": baseline_auprc + MIN_DELTA,
            "baseline_auprc": baseline_auprc,
            "baseline_auroc": baseline_auroc,
            "paired_ci_lower_must_be_positive": True,
            "seed": BOOT_SEED,
            "n_boot": N_BOOT,
            "fpocket_auprc_reference_only": 0.360,
        },
        "tests": {
            "frozen_test_use_count": FROZEN_USE_COUNT,
            "same_32_scorings": ["l2-small-0.4", "l2-small-0.5", "l2-evo-0.1", "l2-evo-0.2"],
            "pocket_center_hit": "l2-small-0.4 0/32; not scored this round",
            "note": "Fourth scoring of the same 32 proteins. ESM pretraining may include homologs of test proteins. fpocket/P2Rank are external baselines, not Landfall features.",
        },
        "note": "Frozen test scored once. Official results/models/l2/metrics.json and results/models/l2-evo-0.1/metrics.json not overwritten. Missing features left as NaN. PCA fit on train embeddings only. ESM pretraining may include homologs of test proteins. fpocket/P2Rank are external baselines.",
    }
    text = json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n"
    (dest_dir / "metrics.json").write_text(text, encoding="utf-8")
    dest.write_text(text, encoding="utf-8")
    _assert_unchanged(official_before, OFFICIAL_METRIC_PATHS)
    print(
        json.dumps(
            {
                "status": "ok",
                "adopted": adopt,
                "candidate_id": chosen["id"],
                "test": point,
                "delta_vs_l2_evo_0_1": payload["delta_vs_l2_evo_0_1"],
                "paired_ci": paired.get("delta_ci"),
            },
            ensure_ascii=False,
            default=str,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
