"""Add 250-panel genes that are not homologous to frozen test clusters. Train-fold gate only."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.clinvar_l1 import iter_panel_clinvar, map_rows  # noqa: E402
from landfall.conservation import per_site_conservation  # noqa: E402
from landfall.gtf_transcripts import build_transcripts  # noqa: E402
from landfall.ml_metrics import auroc_auprc, paired_delta_ci  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    MAX_GEOMETRY_LEN,
    add_geometry,
    cluster_sequences,
    read_ca_trace,
    sequence_from_trace,
)
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.extract_af_panel import panel_config  # noqa: E402
from pipeline.fetch_structures import fetch_alphafold  # noqa: E402
from pipeline.l1_conformal import FEATURE_C, PARAMS, _features_for, _load, _predict  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import _gbdt, attach_features, load_constraint, load_pockets_by_uniprot, matrix  # noqa: E402


def _oof(rows: list[dict], groups: np.ndarray) -> np.ndarray:
    y = np.array([int(r["y"]) for r in rows])
    oof = np.full(len(rows), np.nan)
    n_splits = min(3, len(set(groups.tolist())))
    if n_splits < 2:
        return oof
    for tr, te in GroupKFold(n_splits=n_splits).split(np.zeros(len(rows)), y, groups):
        model = _gbdt(**PARAMS)
        model.fit(matrix([rows[i] for i in tr], FEATURE_C), y[tr])
        oof[te] = _predict(model, [rows[i] for i in te])
    return oof


def main() -> int:
    ensure_dirs()
    panel = panel_config()
    metrics = _load(RESULTS / "models" / "l1" / "metrics.json")
    test_symbols = set((metrics.get("split") or {}).get("test_symbols") or [])
    train_saved = [r for r in _load(RESULTS / "models" / "l1" / "rows.json") if r.get("split") == "train"]
    train_symbols = {r["symbol"] for r in train_saved}
    extra_cfg = _load(RESULTS / "gene_panel_250.json")["genes"]
    candidates = [g for g in extra_cfg if g.get("uniprot") and g["symbol"] not in test_symbols and g["symbol"] not in train_symbols]
    uniprot_panel = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    seqs = {}
    traces = {}
    for symbol in sorted(train_symbols | test_symbols):
        acc = uniprot_panel.get(symbol)
        path = _af_path(acc or "")
        if path is None:
            continue
        raw = read_ca_trace(path)
        if len(raw) > MAX_GEOMETRY_LEN:
            continue
        tr = add_geometry(raw)
        traces[symbol] = tr
        seqs[symbol] = sequence_from_trace(tr)
    skipped = []
    kept = []
    extra_uniprot = {}
    for gene in candidates:
        symbol, acc = gene["symbol"], gene["uniprot"]
        path = _af_path(acc)
        if path is None:
            try:
                af = fetch_alphafold(acc)
                cand = Path(str(af.get("cif_path") or ""))
                path = cand if cand.is_file() else None
            except Exception as exc:  # noqa: BLE001
                skipped.append({"symbol": symbol, "reason": f"fetch:{type(exc).__name__}"})
                continue
        if path is None:
            skipped.append({"symbol": symbol, "reason": "no_af"})
            continue
        raw = read_ca_trace(path)
        if len(raw) > MAX_GEOMETRY_LEN:
            skipped.append({"symbol": symbol, "reason": f"too_long:{len(raw)}"})
            continue
        seqs[symbol] = sequence_from_trace(add_geometry(raw))
        traces[symbol] = add_geometry(raw)
        extra_uniprot[symbol] = acc
        kept.append(symbol)
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    test_clusters = {cluster_of[s] for s in test_symbols if s in cluster_of}
    usable = []
    leak = []
    for symbol in kept:
        cid = cluster_of.get(symbol)
        if cid in test_clusters:
            leak.append(symbol)
            traces.pop(symbol, None)
            seqs.pop(symbol, None)
            extra_uniprot.pop(symbol, None)
            continue
        usable.append(symbol)
    if not usable:
        payload = {
            "retrieved_at": utc_now(),
            "git_commit": git_commit(ROOT),
            "status": "no_extra_genes",
            "adopted": False,
            "official_test_used": False,
            "n_candidates": len(candidates),
            "skipped": skipped[:40],
            "leaked_to_test_cluster": leak,
        }
        (RESULTS / "l1_expand_train_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(payload, ensure_ascii=False)[:800], flush=True)
        return 0
    vcf = ROOT / panel["clinvar_vcf"] if not Path(panel["clinvar_vcf"]).is_absolute() else Path(panel["clinvar_vcf"])
    gtf = ROOT / panel["gencode_gtf"] if not Path(panel["gencode_gtf"]).is_absolute() else Path(panel["gencode_gtf"])
    cds = ROOT / panel["cds_fasta"] if not Path(panel["cds_fasta"]).is_absolute() else Path(panel["cds_fasta"])
    transcripts = build_transcripts(gtf, cds, usable)
    raw = iter_panel_clinvar(vcf, usable, min_stars=2)
    mapped, stats = map_rows(raw, transcripts, {s: seqs[s] for s in usable})
    constraint = load_constraint(ROOT / panel["constraint_tsv"] if not Path(panel["constraint_tsv"]).is_absolute() else Path(panel["constraint_tsv"]), list(train_symbols | set(usable)))
    pockets = load_pockets_by_uniprot()
    cons = per_site_conservation({s: seqs[s] for s in set(seqs) - test_symbols}, {s: cluster_of[s] for s in seqs if s not in test_symbols}, max_homologs=8)
    extra_rows = attach_features(mapped, traces, constraint, pockets, extra_uniprot, cons)
    for row in extra_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
        row["split"] = "train_extra"
    original = _features_for(train_saved, cons=cons)
    for row in original:
        row["cluster"] = str(row.get("cluster") or row["symbol"])
    combined = original + extra_rows
    groups_orig = np.array([r["cluster"] for r in original])
    y_orig = [int(r["y"]) for r in original]
    oof_base = _oof(original, groups_orig)
    index = {id(r): i for i, r in enumerate(combined)}
    groups_all = np.array([r["cluster"] for r in combined])
    y_all = np.array([int(r["y"]) for r in combined])
    oof_all = np.full(len(combined), np.nan)
    n_splits = min(3, len(set(groups_orig.tolist())))
    for tr, te in GroupKFold(n_splits=n_splits).split(np.zeros(len(original)), np.array(y_orig), groups_orig):
        hold = {original[i]["cluster"] for i in te}
        train_idx = [i for i, r in enumerate(combined) if r["cluster"] not in hold]
        eval_idx = [index[id(original[i])] for i in te]
        model = _gbdt(**PARAMS)
        model.fit(matrix([combined[i] for i in train_idx], FEATURE_C), y_all[train_idx])
        oof_all[eval_idx] = _predict(model, [combined[i] for i in eval_idx])
    orig_idx = [index[id(r)] for r in original]
    oof_exp = oof_all[orig_idx]
    gate = paired_delta_ci(y_orig, oof_base.tolist(), oof_exp.tolist(), metric="auroc")
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "status": "ok" if gate["passed"] else "gate_fail",
        "adopted": False,
        "model_version_unchanged": "l1-small-0.3",
        "official_test_used": False,
        "frozen_test_use_count_if_scored": 2,
        "gate": "on original train rows, OOF AUROC with extra genes minus without: delta >= 0.01 and paired bootstrap 95% CI lower > 0",
        "n_candidates": len(candidates),
        "n_usable": len(usable),
        "usable_symbols": usable,
        "leaked_to_test_cluster": leak,
        "n_skipped": len(skipped),
        "skipped_head": skipped[:30],
        "mapping": stats,
        "n_extra_rows": len(extra_rows),
        "n_original_train": len(original),
        "without_extra": auroc_auprc(y_orig, oof_base.tolist()),
        "with_extra": auroc_auprc(y_orig, oof_exp.tolist()),
        "paired_delta": gate,
        "note": "Extra genes are ≥2-star ClinVar missense with Swiss-Prot and AlphaFold, clustered away from frozen test symbols. Frozen test not scored.",
    }
    (RESULTS / "l1_expand_train_gate.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "n_usable", "n_extra_rows", "paired_delta")}, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
