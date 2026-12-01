"""Score frozen L2 test once after the train-fold evo gate. Does not overwrite l2-small-0.4."""

from __future__ import annotations

import json
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc, bootstrap_ci, per_group_metrics  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO, _overlay  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix, residue_rows  # noqa: E402

VERSION = "l2-evo-0.1"
PY = sys.executable


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _metric_slice(rec: dict | None, keys: tuple[str, ...] = ("n", "n_pos", "n_neg", "auroc", "auprc", "auroc_ci", "auprc_ci", "n_boot")) -> dict:
    rec = rec or {}
    return {k: rec.get(k) for k in keys}


def _fill_missing_caches(accs: list[str]) -> dict:
    miss_msa = [a for a in accs if not (CACHE / "swiss_msa" / f"{a}.json").exists()]
    miss_esm = [a for a in accs if not (CACHE / "esm" / f"{a}.json").exists()]
    ran = []
    if miss_msa:
        subprocess.run([PY, str(ROOT / "pipeline" / "build_swiss_msa.py"), "all"], cwd=str(ROOT), check=True)
        ran.append("build_swiss_msa.py all")
    if miss_esm:
        subprocess.run([PY, str(ROOT / "pipeline" / "build_esm_llr.py"), "all"], cwd=str(ROOT), check=True)
        ran.append("build_esm_llr.py all")
    still_msa = [a for a in accs if not (CACHE / "swiss_msa" / f"{a}.json").exists()]
    still_esm = [a for a in accs if not (CACHE / "esm" / f"{a}.json").exists()]
    return {
        "miss_msa_before": miss_msa,
        "miss_esm_before": miss_esm,
        "ran": ran,
        "still_missing_msa": still_msa,
        "still_missing_esm": still_esm,
    }


def _ensure_af(accs: list[str]) -> None:
    missing = [a for a in accs if a and _af_path(a) is None]
    if not missing:
        return
    from pipeline.extract_af_panel import ensure_af_models

    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    ensure_af_models(missing, tar_path=tar if tar.exists() else None)


def _evo_rows(symbol: str, acc: str, gene: dict) -> list[dict]:
    path = _af_path(acc)
    if path is None:
        return []
    trace = add_pocket_features(add_geometry(read_ca_trace(path)))
    built = residue_rows(symbol, acc, trace, gene, {})
    return [_overlay(r, acc) for r in built]


def _frozen_params(clf) -> dict:
    raw = clf.get_params()
    params = {k: raw[k] for k in ("max_depth", "learning_rate", "max_iter", "random_state") if k in raw}
    if "random_state" in params:
        params["seed"] = params.pop("random_state")
    return {k: params[k] for k in params if k in ("max_depth", "learning_rate", "max_iter", "seed")}


def _external_baselines() -> dict:
    ext_path = RESULTS / "l2_external_baselines.json"
    sum_path = RESULTS / "l2_pocket_summary.json"
    if ext_path.exists():
        doc = _load(ext_path)
        source = "results/l2_external_baselines.json"
    elif sum_path.exists():
        doc = _load(sum_path)
        source = "results/l2_pocket_summary.json"
    else:
        return {"source": None, "fpocket": None, "p2rank": None, "role": "external_baseline"}
    return {
        "source": source,
        "role": "external_baseline",
        "note": "fpocket/P2Rank are external baselines, not Landfall features and not Landfall predicted pockets.",
        "fpocket": _metric_slice(doc.get("B1_fpocket")),
        "p2rank": _metric_slice(doc.get("B1_p2rank")),
    }


def main() -> int:
    ensure_dirs()
    dest = RESULTS / "l2_evo_test.json"
    if dest.exists():
        print(json.dumps({"status": "skipped", "reason": "frozen 32 already scored; results/l2_evo_test.json exists"}), flush=True)
        return 0
    gate = _load(RESULTS / "l2_evo_gate.json")
    if not (gate.get("paired_delta") or {}).get("passed"):
        print(json.dumps({"status": "skipped", "reason": "train-fold gate did not pass"}), flush=True)
        return 0
    official = _load(RESULTS / "models" / "l2" / "metrics.json")
    frozen_gbdt = ((official.get("test") or {}).get("B2_gbdt") or {})
    frozen_auroc = frozen_gbdt.get("auroc")
    frozen_auprc = frozen_gbdt.get("auprc")
    test_symbols = list((official.get("split") or {}).get("test_symbols") or official.get("test_symbols") or [])
    test_set = set(test_symbols)
    labels = {g["symbol"]: g for g in _load(RESULTS / "l2_labels.json").get("genes") or []}
    test_genes = [labels[s] for s in test_symbols if s in labels]
    test_accs = [g["uniprot"] for g in test_genes if g.get("uniprot")]
    cache_log = _fill_missing_caches(test_accs)
    _ensure_af(test_accs)
    frozen = pickle.load((RESULTS / "models" / "l2" / "gbdt.pkl").open("rb"))
    gbdt_kw = _frozen_params(frozen)
    train_rows: list[dict] = []
    for gene in _load(RESULTS / "l2_labels.json").get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or symbol in test_set or not gene.get("ok") or not acc:
            continue
        built = _evo_rows(symbol, acc, gene)
        if len(built) < 60 or sum(int(r["y"]) for r in built) < 8:
            continue
        train_rows.extend(built)
        print({"split": "train", "symbol": symbol, "n": len(built)}, flush=True)
    test_rows: list[dict] = []
    for gene in test_genes:
        symbol, acc = gene["symbol"], gene["uniprot"]
        built = _evo_rows(symbol, acc, gene)
        test_rows.extend(built)
        print({"split": "test", "symbol": symbol, "n": len(built)}, flush=True)
    y_train = np.array([int(r["y"]) for r in train_rows])
    model = _gbdt(**gbdt_kw)
    model.fit(matrix(train_rows, L2_EVO), y_train)
    pred = model.predict_proba(matrix(test_rows, L2_EVO))[:, 1]
    y_test = [int(r["y"]) for r in test_rows]
    point = auroc_auprc(y_test, pred.tolist())
    ci = bootstrap_ci(y_test, pred.tolist(), n_boot=200, seed=20261201)
    delta_auprc = None if point.get("auprc") is None or frozen_auprc is None else float(point["auprc"]) - float(frozen_auprc)
    delta_auroc = None if point.get("auroc") is None or frozen_auroc is None else float(point["auroc"]) - float(frozen_auroc)
    adopt = bool(
        delta_auprc is not None
        and delta_auroc is not None
        and delta_auprc >= 0.01
        and float(point["auroc"]) >= float(frozen_auroc)
    )
    scored = [{**r, "p": float(p)} for r, p in zip(test_rows, pred)]
    dest_dir = RESULTS / "models" / VERSION
    dest_dir.mkdir(parents=True, exist_ok=True)
    pickle.dump(model, (dest_dir / "gbdt.pkl").open("wb"))
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "model_version": VERSION,
        "replaces_l2_small_0_4": False,
        "adopted": adopt,
        "official_test_used": True,
        "frozen_test_use_count": 3,
        "n_train": len(train_rows),
        "n_test": len(test_rows),
        "n_train_proteins": len({r["symbol"] for r in train_rows}),
        "n_test_proteins": len({r["symbol"] for r in test_rows}),
        "feature_cols": list(L2_EVO),
        "base_features": list(L2_FEATURES),
        "params": gbdt_kw,
        "test": point,
        "test_ci": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "official_gbdt_test": _metric_slice(frozen_gbdt),
        "delta_vs_official": {"auroc": delta_auroc, "auprc": delta_auprc},
        "per_gene": per_group_metrics(scored, score_key="p"),
        "comparison": {
            "l2_evo_0_1": {**point, "auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
            "l2_small_0_4": _metric_slice(frozen_gbdt),
            "external_baselines": _external_baselines(),
        },
        "coverage_train": {
            "msa": sum(1 for r in train_rows if r.get("cons_missing") == 0.0) / max(len(train_rows), 1),
            "esm": sum(1 for r in train_rows if r.get("esm_missing") == 0.0) / max(len(train_rows), 1),
        },
        "coverage_test": {
            "msa": sum(1 for r in test_rows if r.get("cons_missing") == 0.0) / max(len(test_rows), 1),
            "esm": sum(1 for r in test_rows if r.get("esm_missing") == 0.0) / max(len(test_rows), 1),
        },
        "cache_fill": cache_log,
        "train_gate": {
            k: gate.get(k)
            for k in ("status", "n", "n_proteins", "without_evo", "with_evo", "paired_delta", "coverage")
        },
        "tests": {
            "frozen_test_use_count": 3,
            "same_32_scorings": ["l2-small-0.4", "l2-small-0.5", "l2-evo-0.1"],
            "pocket_center_hit": "l2-small-0.4 0/32; not scored this round",
            "note": "Third scoring of the same 32 proteins (l2-small-0.4 once, l2-small-0.5 once and not adopted, this l2-evo-0.1). Pocket-center hit remains the 0.4 result and is not scored this round. fpocket/P2Rank are external baselines, not Landfall features.",
        },
        "note": "Frozen test scored once. Official results/models/l2/metrics.json not overwritten. Missing features left as NaN. ESM pretraining may include homologs of test proteins. fpocket/P2Rank are external baselines.",
    }
    text = json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n"
    (dest_dir / "metrics.json").write_text(text, encoding="utf-8")
    dest.write_text(text, encoding="utf-8")
    print(json.dumps({"status": "ok", "adopted": adopt, "test": point, "delta_vs_official": payload["delta_vs_official"]}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
