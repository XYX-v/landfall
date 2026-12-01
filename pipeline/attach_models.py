"""Write L1/L2 scores into demo gene JSON and index.json. Numbers only from trained artifacts."""

from __future__ import annotations

import json
import pickle
import shutil
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

import torch

from landfall.conservation import site_scores  # noqa: E402
from landfall.gnn import GraphReadoutNet  # noqa: E402
from landfall.parse import parse_query  # noqa: E402
from landfall.pockets import residue_overlap  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    add_geometry,
    attach_conservation,
    l2_table_row,
    read_ca_trace,
    substitution_features,
)
from pipeline.extract_af_panel import extract_af_panel  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l1 import FEATURE_C, matrix, predict_gnn  # noqa: E402
from pipeline.train_l2 import L2_FEATURES, matrix as matrix_l2, pockets_from_scores  # noqa: E402


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _l1_at_query(symbol: str, rows: list[dict[str, Any]], query: str) -> dict[str, Any] | None:
    parsed = parse_query(query)
    if parsed.gene != symbol or not parsed.aa_pos or not parsed.aa_alt:
        return None
    for row in rows:
        if row.get("symbol") != symbol:
            continue
        if int(row.get("protein_pos") or 0) != int(parsed.aa_pos):
            continue
        if (row.get("aa_alt") or "") != parsed.aa_alt:
            continue
        return {
            "protein_pos": parsed.aa_pos,
            "aa_ref": parsed.aa_ref,
            "aa_alt": parsed.aa_alt,
            "y": row.get("y"),
            "p_gbdt": row.get("p_gbdt"),
            "p_gnn": row.get("p_gnn"),
            "am_pathogenicity": row.get("am_pathogenicity"),
            "origin": row.get("split"),
        }
    return {
        "protein_pos": parsed.aa_pos,
        "aa_ref": parsed.aa_ref,
        "aa_alt": parsed.aa_alt,
        "origin": "unlabelled",
    }


def _load_l1_gnns():
    path = RESULTS / "models" / "l1" / "gnn.pt"
    if not path.exists():
        return [], {}
    blob = torch.load(path, map_location="cpu")
    if not isinstance(blob, dict) or "state_dict" not in blob:
        return [], {}
    n_in = int(blob.get("n_in") or 0)
    if n_in <= 0:
        return [], {}
    kwargs = {
        "n_in": n_in,
        "hidden": int(blob.get("hidden") or 32),
        "extra": int(blob.get("extra") or 40),
        "dropout": float(blob.get("dropout") or 0.1),
        "n_layers": int(blob.get("n_layers") or 2),
    }
    states = blob.get("states") or [blob["state_dict"]]
    models = []
    for state in states:
        model = GraphReadoutNet(**kwargs)
        model.load_state_dict(state)
        model.eval()
        models.append(model)
    return models, kwargs


def _score_unlabelled(
    gene: dict[str, Any],
    gbdt,
    gnn_models,
    traces: dict[str, list],
    l1_rows: list[dict[str, Any]],
    query: str,
    pockets: dict[str, set[int]],
    cons_docs: dict[str, Any],
    cfg: dict[str, Any],
) -> dict[str, Any] | None:
    parsed = parse_query(query)
    symbol = gene.get("symbol")
    if parsed.gene != symbol or not parsed.aa_pos or not parsed.aa_alt:
        return None
    atom = next((t for t in traces.get(symbol, []) if int(t["pos"]) == int(parsed.aa_pos)), None)
    if atom is None:
        return None
    proto = next((r for r in l1_rows if r.get("symbol") == symbol), {})
    raw_acc = gene.get("uniprot")
    if isinstance(raw_acc, dict):
        acc = str(raw_acc.get("accession") or "")
    else:
        acc = str(raw_acc or proto.get("uniprot") or "")
    sub = substitution_features(parsed.aa_ref or atom.get("aa") or "X", parsed.aa_alt)
    evo = site_scores(cons_docs.get(symbol), int(parsed.aa_pos), parsed.aa_ref or atom.get("aa") or "X", parsed.aa_alt)
    feat = {
        **sub,
        "plddt": atom.get("plddt"),
        "burial": atom.get("burial"),
        "in_pocket": 1.0 if int(parsed.aa_pos) in (pockets.get(acc) or set()) else 0.0,
        "lig_dist": None,
        "ss_H": atom.get("ss_H"),
        "ss_E": atom.get("ss_E"),
        "ss_C": atom.get("ss_C"),
        "loeuf": proto.get("loeuf"),
        "mis_z": proto.get("mis_z"),
        "win_plddt": atom.get("win_plddt"),
        "win_burial": atom.get("win_burial"),
        "win_hydro": atom.get("win_hydro"),
        "nb_charge": atom.get("nb_charge"),
        "nb_polar": atom.get("nb_polar"),
        "ss_boundary": atom.get("ss_boundary"),
        "exposure": atom.get("exposure"),
        "cleft": atom.get("cleft"),
        "convexity": atom.get("convexity"),
        **evo,
        "symbol": symbol,
        "uniprot": acc,
        "protein_pos": int(parsed.aa_pos),
        "aa_ref": parsed.aa_ref or atom.get("aa") or "X",
        "aa_alt": parsed.aa_alt,
        "y": 0,
    }
    p_gbdt = float(gbdt.predict_proba(matrix([feat], FEATURE_C))[0, 1]) if gbdt is not None else None
    p_gnn = None
    if gnn_models:
        preds = [predict_gnn(m, [feat], traces, cfg, pockets)[0] for m in gnn_models]
        vals = [p for p in preds if p is not None]
        p_gnn = None if not vals else float(sum(vals) / len(vals))
    return {
        "protein_pos": parsed.aa_pos,
        "aa_ref": parsed.aa_ref,
        "aa_alt": parsed.aa_alt,
        "p_gbdt": p_gbdt,
        "p_gnn": p_gnn,
        "origin": "infer",
    }


def _l2_pockets_for_gene(symbol: str, gbdt, traces: dict[str, list], threshold: float) -> dict[str, Any]:
    trace = traces.get(symbol) or []
    if not trace or gbdt is None:
        return {"status": "not_trained", "pockets": []}
    rows = []
    for atom in trace:
        row = l2_table_row(atom)
        row["protein_pos"] = int(atom["pos"])
        rows.append(row)
    pred = gbdt.predict_proba(matrix_l2(rows, L2_FEATURES))[:, 1]
    scores = {int(rows[i]["protein_pos"]): float(pred[i]) for i in range(len(rows))}
    pockets = pockets_from_scores(trace, scores, top_frac=0.1)
    return {
        "status": "ok",
        "pockets": pockets,
        "n_pockets": len(pockets),
        "n_residues_scored": len(rows),
        "method": "top 10% residues clustered",
    }


def run() -> dict[str, Any]:
    ensure_dirs()
    l1_metrics_path = RESULTS / "models" / "l1" / "metrics.json"
    l2_metrics_path = RESULTS / "models" / "l2" / "metrics.json"
    l1_rows = _load(RESULTS / "models" / "l1" / "rows.json") if (RESULTS / "models" / "l1" / "rows.json").exists() else []
    l1_metrics = _load(l1_metrics_path) if l1_metrics_path.exists() else None
    l2_metrics = _load(l2_metrics_path) if l2_metrics_path.exists() else None
    l1_gbdt = pickle.load((RESULTS / "models" / "l1" / "gbdt.pkl").open("rb")) if (RESULTS / "models" / "l1" / "gbdt.pkl").exists() else None
    l1_gnns, _gnn_meta = _load_l1_gnns()
    l2_gbdt = pickle.load((RESULTS / "models" / "l2" / "gbdt.pkl").open("rb")) if (RESULTS / "models" / "l2" / "gbdt.pkl").exists() else None
    l1_cfg = json.loads((ROOT / "configs" / "l1_small.yaml").read_text(encoding="utf-8"))
    l2_cfg = json.loads((ROOT / "configs" / "l2_small.yaml").read_text(encoding="utf-8"))
    genes_cfg = json.loads((CONFIG / "genes.json").read_text(encoding="utf-8"))
    cons_doc = {}
    cons_path = RESULTS / "conservation.json"
    if cons_path.exists():
        cons_doc = (json.loads(cons_path.read_text(encoding="utf-8")).get("genes")) or {}
    pockets: dict[str, set[int]] = {}
    l2_labels = RESULTS / "l2_labels.json"
    if l2_labels.exists():
        for gene in json.loads(l2_labels.read_text(encoding="utf-8")).get("genes") or []:
            acc = gene.get("uniprot")
            if acc:
                pockets[acc] = {int(p) for p in gene.get("positive_positions") or []}
    af = extract_af_panel()
    traces: dict[str, list] = {}
    for gene in genes_cfg["demo_genes"]:
        path = Path(af["paths"].get(gene["uniprot"], ""))
        if path.exists():
            tr = add_pocket_features(add_geometry(read_ca_trace(path, keep_heavy=True)))
            rec = cons_doc.get(gene["symbol"]) or {}
            attach_conservation(tr, rec.get("cons"), rec.get("wt_freq"))
            traces[gene["symbol"]] = tr
    queries = genes_cfg.get("demo_queries") or []
    attached = []
    for gene in genes_cfg["demo_genes"]:
        symbol = gene["symbol"]
        path = DEMO / "genes" / f"{symbol}.json"
        if not path.exists():
            continue
        doc = _load(path)
        q = next((item for item in queries if item.upper().startswith(symbol.upper())), None)
        at = _l1_at_query(symbol, l1_rows, q) if q else None
        if at and q and (at.get("p_gbdt") is None or at.get("p_gnn") is None):
            inferred = _score_unlabelled(doc, l1_gbdt, l1_gnns, traces, l1_rows, q, pockets, cons_doc, l1_cfg)
            if inferred:
                at = {**at, **{k: v for k, v in inferred.items() if at.get(k) is None}}
        l1_block = None
        if l1_metrics:
            l1_block = {
                "status": "ok",
                "model_version": l1_metrics.get("model_version"),
                "data_version": l1_metrics.get("data_version"),
                "git_commit": l1_metrics.get("git_commit"),
                "at_query": at,
                "note": "C/GNN do not use AlphaMissense as a feature. Unlabelled demo variants are scored by the trained GBDT and GNN.",
            }
        l2_pred = _l2_pockets_for_gene(symbol, l2_gbdt, traces, float(l2_cfg.get("prob_threshold") or 0.35))
        if l2_metrics:
            l2_pred["model_version"] = l2_metrics.get("model_version")
            l2_pred["data_version"] = l2_metrics.get("data_version")
            l2_pred["git_commit"] = l2_metrics.get("git_commit")
        exp_pos = set()
        for pocket in ((doc.get("structure") or {}).get("experimental") or {}).get("pockets", {}).get("pockets") or []:
            for row in pocket.get("residues") or []:
                if row.get("uniprot_pos") is not None:
                    exp_pos.add(int(row["uniprot_pos"]))
        if exp_pos and l2_pred.get("pockets"):
            l2_pred["overlap_top3"] = residue_overlap(l2_pred["pockets"], exp_pos, top_n=int(l2_cfg.get("top_n_pockets") or 3))
        doc.setdefault("models", {})
        if l1_block:
            doc["models"]["l1"] = l1_block
        if l2_metrics:
            doc["models"]["l2"] = {
                "status": l2_pred.get("status"),
                "model_version": l2_metrics.get("model_version"),
                "data_version": l2_metrics.get("data_version"),
                "git_commit": l2_metrics.get("git_commit"),
            }
        predicted = (doc.get("structure") or {}).setdefault("predicted", {})
        predicted["landfall"] = l2_pred
        _write(path, doc)
        attached.append({"symbol": symbol, "l1": at, "l2_n_pockets": l2_pred.get("n_pockets")})
    index_path = DEMO / "index.json"
    index = _load(index_path) if index_path.exists() else {}
    if l1_metrics:
        c = ((l1_metrics.get("test") or {}).get("models") or {}).get("C_gbdt") or {}
        d = ((l1_metrics.get("test") or {}).get("models") or {}).get("D_gnn") or {}
        index["l1"] = {
            "model_version": l1_metrics.get("model_version"),
            "n_test": l1_metrics.get("n_test"),
            "gbdt_auroc": c.get("auroc"),
            "gbdt_auprc": c.get("auprc"),
            "gnn_auroc": d.get("auroc"),
            "gnn_auprc": d.get("auprc"),
        }
    if l2_metrics:
        b2 = (l2_metrics.get("test") or {}).get("B2_gbdt") or {}
        d2 = (l2_metrics.get("test") or {}).get("D_gnn") or {}
        fp = (l2_metrics.get("test") or {}).get("B1_fpocket") or {}
        pr = (l2_metrics.get("test") or {}).get("B1_p2rank") or {}
        ext_path = RESULTS / "l2_external_baselines.json"
        if ext_path.exists():
            ext = _load(ext_path)
            if fp.get("auroc") is None:
                fp = ext.get("B1_fpocket") or fp
            if pr.get("auroc") is None:
                pr = ext.get("B1_p2rank") or pr
        index["l2"] = {
            "model_version": l2_metrics.get("model_version"),
            "n_test": l2_metrics.get("n_test"),
            "gbdt_auroc": b2.get("auroc"),
            "gbdt_auprc": b2.get("auprc"),
            "gnn_auroc": d2.get("auroc"),
            "gnn_auprc": d2.get("auprc"),
            "fpocket_auroc": fp.get("auroc"),
            "p2rank_auroc": pr.get("auroc"),
            "n_test_genes": ((l2_metrics.get("test") or {}).get("tool_coverage") or {}).get("n_test_genes"),
        }
    from pipeline.attach_l3 import apply_l3  # noqa: E402

    l3_summary = apply_l3(index, copy_web=False)
    index = _load(index_path) if index_path.exists() else index
    index["models_attached_at"] = utc_now()
    _write(index_path, index)
    if WEB_DEMO.exists():
        shutil.copytree(DEMO, WEB_DEMO, dirs_exist_ok=True)
    else:
        shutil.copytree(DEMO, WEB_DEMO)
    summary = {
        "retrieved_at": utc_now(),
        "attached": attached,
        "l1": index.get("l1"),
        "l2": index.get("l2"),
        "l3": l3_summary.get("l3") if isinstance(l3_summary, dict) else None,
    }
    (RESULTS / "models_attached.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    print(json.dumps(run(), ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
