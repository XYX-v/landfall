"""Close L1/L2/L3 reporting gaps from frozen artifacts. Does not retrain or rescore the L3 test set."""

from __future__ import annotations

import json
import shutil
import statistics
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.structure_features import add_geometry, neighborhood, read_ca_trace  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402

GATE_TRIPLETS = 500
GATE_TARGETS = 10
GATE_SCAFFOLDS = 100


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")


def _git_commit() -> str | None:
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=8,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if proc.returncode != 0:
        return None
    text = (proc.stdout or "").strip()
    return text or None


def _mean(vals: list[float]) -> float | None:
    return None if not vals else float(sum(vals) / len(vals))


def _median(vals: list[float]) -> float | None:
    return None if not vals else float(statistics.median(vals))


def rewrite_feasibility() -> dict[str, Any]:
    src = RESULTS / "l3_feasibility.json"
    backup = RESULTS / "l3_feasibility_sqlite.json"
    if src.exists() and not backup.exists():
        shutil.copy2(src, backup)
    extract = _load(RESULTS / "l3_extract.json")
    counts = extract.get("counts") or {}
    n_pairs = int(counts.get("n_pairs") or 0)
    n_targets = int(counts.get("n_targets") or 0)
    n_scaffolds = int(counts.get("n_scaffolds") or 0)
    passed = n_pairs >= GATE_TRIPLETS and n_targets >= GATE_TARGETS and n_scaffolds >= GATE_SCAFFOLDS
    payload = {
        "retrieved_at": utc_now(),
        "source": "results/l3_extract.json",
        "sqlite_inventory": "results/l3_feasibility_sqlite.json",
        "gate": {
            "n_triplets_min": GATE_TRIPLETS,
            "n_targets_min": GATE_TARGETS,
            "n_scaffolds_min": GATE_SCAFFOLDS,
            "written_before_modelling": True,
            "note": "Thresholds match 项目B §8A. Actual extract finished 2026-11-20 before l3-small-0.1.",
        },
        "counts": counts,
        "label": extract.get("label"),
        "pairing": extract.get("pairing"),
        "pairs_path": extract.get("pairs_path"),
        "result": "pass" if passed else "fail",
        "scheme": "paired_classification" if passed else "fallback",
        "n_triplets": n_pairs,
        "n_targets": n_targets,
        "n_scaffolds": n_scaffolds,
        "pass": passed,
    }
    _write(src, payload)
    return payload


def per_target_table() -> dict[str, Any]:
    rows = _load(RESULTS / "models" / "l3" / "rows_target.json")
    buckets: dict[str, dict[str, Any]] = {}
    for row in rows:
        acc = str(row.get("accession") or "")
        if not acc:
            continue
        rec = buckets.setdefault(acc, {"accession": acc, "split": row.get("split"), "n": 0, "n_pos": 0})
        rec["n"] += 1
        if int(row.get("y") or 0) == 1:
            rec["n_pos"] += 1
        split = row.get("split")
        if rec.get("split") and split and rec["split"] != split:
            rec["split_conflict"] = True
    table = sorted(buckets.values(), key=lambda r: (-int(r["n"]), r["accession"]))
    test = [r for r in table if r.get("split") == "test"]
    train = [r for r in table if r.get("split") == "train"]
    payload = {
        "retrieved_at": utc_now(),
        "model_version": "l3-small-0.1",
        "source": "results/models/l3/rows_target.json",
        "n_targets": len(table),
        "n_train_targets": len(train),
        "n_test_targets": len(test),
        "test": test,
        "train": train,
        "note": "Official split is UniProt hold-out. Counts are pair rows, not unique compounds.",
    }
    _write(RESULTS / "l3_per_target.json", payload)
    return payload


def l2_pocket_summary() -> dict[str, Any]:
    metrics = _load(RESULTS / "models" / "l2" / "metrics.json")
    ext = _load(RESULTS / "l2_external_baselines.json")
    pocket_rows = ((metrics.get("test") or {}).get("pocket_recall")) or []
    recalls = [float(r["recall"]) for r in pocket_rows if r.get("recall") is not None]
    top20 = [float(r["top20_hit"]) for r in pocket_rows if r.get("top20_hit") is not None]
    center = []
    for r in pocket_rows:
        hit = (r.get("center_hit_4A") or {}).get("hit_rate")
        if hit is not None:
            center.append(float(hit))
    b1_pr = ext.get("B1_p2rank") or {}
    b1_fp = ext.get("B1_fpocket") or {}
    loc_pr = ext.get("localization_p2rank") or {}
    loc_fp = ext.get("localization_fpocket") or {}
    payload = {
        "retrieved_at": utc_now(),
        "model_version": metrics.get("model_version"),
        "landfall_pocket_on_frozen_test": {
            "n_proteins": len(pocket_rows),
            "mean_residue_recall_topn": _mean(recalls),
            "median_residue_recall_topn": _median(recalls),
            "mean_top20_hit": _mean(top20),
            "median_top20_hit": _median(top20),
            "mean_center_hit_4A": _mean(center),
            "median_center_hit_4A": _median(center),
            "source": "results/models/l2/metrics.json test.pocket_recall",
        },
        "B1_p2rank": {
            "n": b1_pr.get("n"),
            "n_pos": b1_pr.get("n_pos"),
            "auroc": b1_pr.get("auroc"),
            "auprc": b1_pr.get("auprc"),
            "auroc_ci": b1_pr.get("auroc_ci"),
            "auprc_ci": b1_pr.get("auprc_ci"),
            "source": "results/l2_external_baselines.json",
        },
        "B1_fpocket": {
            "n": b1_fp.get("n"),
            "n_pos": b1_fp.get("n_pos"),
            "auroc": b1_fp.get("auroc"),
            "auprc": b1_fp.get("auprc"),
            "auroc_ci": b1_fp.get("auroc_ci"),
            "auprc_ci": b1_fp.get("auprc_ci"),
            "source": "results/l2_external_baselines.json",
        },
        "localization_p2rank": loc_pr,
        "localization_fpocket": loc_fp,
        "ligand_type_strata": (metrics.get("test") or {}).get("ligand_type_strata"),
        "note": "fpocket/P2Rank are external baselines. Landfall official residue metrics stay in models/l2/metrics.json and are not replaced.",
    }
    _write(RESULTS / "l2_pocket_summary.json", payload)
    return payload


def l3_pocket_rule_from_geom() -> dict[str, Any]:
    geom = _load(RESULTS / "l3_geom_train.json")
    oof = geom.get("train_oof") or {}
    payload = {
        "retrieved_at": utc_now(),
        "model_version": "l3-small-0.1",
        "split": "train GroupKFold OOF only",
        "source": "results/l3_geom_train.json",
        "leakage": geom.get("leakage"),
        "test_accessions_scored": False,
        "volume_rule": oof.get("volume_rule"),
        "ligsite_rule": oof.get("ligsite_rule"),
        "pocketness_rule": oof.get("pocketness_rule"),
        "note": "Spec baseline 'mutation in pocket → potency drop' is represented by ligsite/pocketness rules on the 127 train proteins. Frozen test UniProts were not scored.",
    }
    _write(RESULTS / "l3_pocket_rule_train.json", payload)
    return payload


def patch_index(l2_sum: dict[str, Any], feas: dict[str, Any], per_target: dict[str, Any]) -> dict[str, Any]:
    l1 = _load(RESULTS / "models" / "l1" / "metrics.json")
    test = l1.get("test") or {}
    models = test.get("models") or {}
    bases = test.get("baselines") or {}
    abl = test.get("ablation") or l1.get("ablation") or {}
    fails = (l1.get("fail_cases") or [])[:20]
    c = models.get("C_gbdt") or {}
    d = models.get("D_gnn") or {}
    index_path = DEMO / "index.json"
    index = _load(index_path) if index_path.exists() else {}
    l2_block = dict(index.get("l2") or {})
    l2_block["fpocket_auroc"] = (l2_sum.get("B1_fpocket") or {}).get("auroc")
    l2_block["fpocket_auprc"] = (l2_sum.get("B1_fpocket") or {}).get("auprc")
    l2_block["p2rank_auroc"] = (l2_sum.get("B1_p2rank") or {}).get("auroc")
    l2_block["p2rank_auprc"] = (l2_sum.get("B1_p2rank") or {}).get("auprc")
    l2_block["mean_pocket_recall"] = (l2_sum.get("landfall_pocket_on_frozen_test") or {}).get("mean_residue_recall_topn")
    index["l2"] = l2_block
    l1_block = dict(index.get("l1") or {})
    l1_block["gbdt_auroc_ci"] = c.get("auroc_ci")
    l1_block["gbdt_auprc_ci"] = c.get("auprc_ci")
    l1_block["gnn_auroc_ci"] = d.get("auroc_ci")
    l1_block["gnn_auprc_ci"] = d.get("auprc_ci")
    l1_block["gbdt_brier"] = c.get("brier")
    l1_block["gnn_brier"] = d.get("brier")
    l1_block["am_auroc"] = (bases.get("B_alphamissense") or {}).get("auroc")
    l1_block["loeuf_auroc"] = (bases.get("A_loeuf") or {}).get("auroc")
    l1_block["clinvar_af_auroc"] = (bases.get("A_clinvar_pop_af") or {}).get("auroc")
    l1_block["ablation"] = {
        key: {"auroc": (abl.get(key) or {}).get("auroc"), "auprc": (abl.get(key) or {}).get("auprc")}
        for key in ("no_structure", "no_pocket", "no_plddt")
        if key in abl
    }
    l1_block["fail_cases"] = [
        {
            "symbol": f.get("symbol"),
            "protein_pos": f.get("protein_pos"),
            "aa_ref": f.get("aa_ref"),
            "aa_alt": f.get("aa_alt"),
            "y": f.get("y"),
            "p": f.get("p"),
            "kind": f.get("kind"),
        }
        for f in fails
    ]
    index["l1"] = l1_block
    gate = dict(index.get("l3_gate") or {})
    gate.update(
        {
            "n_triplets": feas.get("n_triplets"),
            "n_targets": feas.get("n_targets"),
            "n_scaffolds": feas.get("n_scaffolds"),
            "result": feas.get("result"),
            "scheme": feas.get("scheme"),
            "rule": feas.get("label"),
        }
    )
    index["l3_gate"] = gate
    l3_block = dict(index.get("l3") or {})
    l3_block["n_test_targets"] = per_target.get("n_test_targets")
    l3_block["n_train_targets"] = per_target.get("n_train_targets")
    l3_block["per_target_test"] = (per_target.get("test") or [])[:20]
    index["l3"] = l3_block
    index["spec_reports_at"] = utc_now()
    _write(index_path, index)
    web_index = WEB_DEMO / "index.json"
    if web_index.parent.exists():
        _write(web_index, index)
    return index


def _af_path(accession: str) -> Path | None:
    candidates = [
        SLICES / "af_models" / f"AF-{accession}-F1-model_v6.cif.gz",
        SLICES / "af_models" / f"AF-{accession}-F1-model_v4.cif.gz",
        RAW / "alphafold" / f"AF-{accession}-F1-model_v6.cif",
        RAW / "alphafold" / f"AF-{accession}-F1-model_v4.cif",
    ]
    for path in candidates:
        if path.exists() and path.stat().st_size > 0:
            return path
    return None


def attach_l1_neighbors() -> list[dict[str, Any]]:
    genes_cfg = _load(CONFIG / "genes.json")
    traces: dict[str, list] = {}
    for gene in genes_cfg.get("demo_genes") or []:
        path = _af_path(gene["uniprot"])
        if path is not None:
            traces[gene["symbol"]] = add_geometry(read_ca_trace(path, keep_heavy=True))
    out = []
    for gene in genes_cfg.get("demo_genes") or []:
        symbol = gene["symbol"]
        path = DEMO / "genes" / f"{symbol}.json"
        if not path.exists():
            continue
        doc = _load(path)
        at = ((doc.get("models") or {}).get("l1") or {}).get("at_query") or {}
        pos = at.get("protein_pos")
        neighbors: list[int] = []
        if pos is not None and traces.get(symbol):
            hit = neighborhood(traces[symbol], int(pos), radius=10.0, min_neighbors=12)
            if hit:
                neighbors = [int(atom["pos"]) for atom in hit[0]]
        features = ((doc.get("uniprot") or {}).get("features")) or []
        domain = None
        if pos is not None:
            for feat in features:
                if str(feat.get("type") or "").lower() not in {"domain", "region", "repeat"}:
                    continue
                begin = feat.get("begin")
                end = feat.get("end")
                if begin is None or end is None:
                    continue
                if int(begin) <= int(pos) <= int(end):
                    domain = {
                        "type": feat.get("type"),
                        "begin": int(begin),
                        "end": int(end),
                        "description": feat.get("description"),
                    }
                    break
        landfall_pos: set[int] = set()
        for pocket in (((doc.get("structure") or {}).get("predicted") or {}).get("landfall") or {}).get("pockets") or []:
            for row in pocket.get("residues") or []:
                if row.get("uniprot_pos") is not None:
                    landfall_pos.add(int(row["uniprot_pos"]))
        exp_pos: set[int] = set()
        for pocket in (((doc.get("structure") or {}).get("experimental") or {}).get("pockets") or {}).get("pockets") or []:
            for row in pocket.get("residues") or []:
                if row.get("uniprot_pos") is not None:
                    exp_pos.add(int(row["uniprot_pos"]))
        predicted_binding = bool(pos is not None and int(pos) in landfall_pos)
        experimental_binding = bool(pos is not None and int(pos) in exp_pos)
        l1 = (doc.get("models") or {}).setdefault("l1", {})
        at = dict(l1.get("at_query") or {})
        at["neighbors_10A"] = neighbors
        at["uniprot_domain"] = domain
        at["predicted_binding"] = predicted_binding
        at["experimental_binding"] = experimental_binding
        at["interval_note"] = "point estimates; test Brier in index.l1; no per-variant bootstrap"
        l1["at_query"] = at
        _write(path, doc)
        web_path = WEB_DEMO / "genes" / f"{symbol}.json"
        if web_path.parent.exists():
            _write(web_path, doc)
        out.append(
            {
                "symbol": symbol,
                "n_neighbors": len(neighbors),
                "domain": (domain or {}).get("description"),
                "predicted_binding": predicted_binding,
                "experimental_binding": experimental_binding,
            }
        )
    _write(RESULTS / "l1_query_context.json", {"retrieved_at": utc_now(), "genes": out})
    return out


def run() -> dict[str, Any]:
    ensure_dirs()
    feas = rewrite_feasibility()
    per_target = per_target_table()
    l2_sum = l2_pocket_summary()
    pocket_rule = l3_pocket_rule_from_geom()
    index = patch_index(l2_sum, feas, per_target)
    neighbors = attach_l1_neighbors()
    summary = {
        "retrieved_at": utc_now(),
        "git_commit": _git_commit(),
        "feasibility": {
            "result": feas.get("result"),
            "n_triplets": feas.get("n_triplets"),
            "n_targets": feas.get("n_targets"),
            "n_scaffolds": feas.get("n_scaffolds"),
        },
        "per_target": {"n_targets": per_target.get("n_targets"), "n_test_targets": per_target.get("n_test_targets")},
        "l2_b1": {
            "fpocket_auroc": (l2_sum.get("B1_fpocket") or {}).get("auroc"),
            "p2rank_auroc": (l2_sum.get("B1_p2rank") or {}).get("auroc"),
            "mean_pocket_recall": (l2_sum.get("landfall_pocket_on_frozen_test") or {}).get("mean_residue_recall_topn"),
        },
        "l3_pocket_rule_train": {
            "volume_auprc": ((pocket_rule.get("volume_rule") or {}).get("auprc")),
            "ligsite_auprc": ((pocket_rule.get("ligsite_rule") or {}).get("auprc")),
            "test_accessions_scored": pocket_rule.get("test_accessions_scored"),
        },
        "l1_query_context": neighbors,
        "index_l2_fpocket_auroc": ((index.get("l2") or {}).get("fpocket_auroc")),
        "index_l2_p2rank_auroc": ((index.get("l2") or {}).get("p2rank_auroc")),
    }
    _write(RESULTS / "spec_close_reports.json", summary)
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
