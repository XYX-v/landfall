"""L2 extra baselines on frozen labels: conservation B0 and metal stratum. No retraining."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import conservation_method, per_site_conservation  # noqa: E402
from landfall.ligands import classify_comp  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci  # noqa: E402
from landfall.pockets import experimental_pockets  # noqa: E402
from landfall.structure_features import cluster_sequences, read_ca_trace, sequence_from_trace  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _cif_path  # noqa: E402


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")


def conservation_b0() -> dict[str, Any]:
    metrics = _load(RESULTS / "models" / "l2" / "metrics.json")
    test_symbols = set(((metrics.get("split") or {}).get("test_symbols")) or [])
    labels = _load(RESULTS / "l2_labels.json")
    seqs: dict[str, str] = {}
    n_seq_fail = 0
    for gene in labels.get("genes") or []:
        if not gene.get("ok"):
            continue
        acc = str(gene.get("uniprot") or "")
        path = _af_path(acc)
        if not acc or path is None:
            n_seq_fail += 1
            continue
        try:
            seq = sequence_from_trace(read_ca_trace(path))
        except Exception:
            n_seq_fail += 1
            continue
        if seq:
            seqs[acc] = seq
    cluster_of = cluster_sequences(seqs, threshold=0.12) if seqs else {}
    cons_docs = per_site_conservation(seqs, cluster_of) if seqs else {}
    y: list[int] = []
    p: list[float] = []
    n_missing = 0
    n_genes = 0
    n_homologs = 0
    for gene in labels.get("genes") or []:
        symbol = gene.get("symbol")
        acc = str(gene.get("uniprot") or "")
        if symbol not in test_symbols or not gene.get("ok"):
            continue
        rec = cons_docs.get(acc) or {}
        cons = rec.get("cons") or []
        construct = [int(x) for x in gene.get("construct") or []]
        pos_set = {int(x) for x in gene.get("positive_positions") or []}
        if not construct or not cons:
            continue
        n_genes += 1
        n_homologs += int(rec.get("n_homologs") or 0)
        for pos in construct:
            idx = pos - 1
            if idx < 0 or idx >= len(cons) or cons[idx] is None:
                n_missing += 1
                continue
            y.append(1 if pos in pos_set else 0)
            p.append(float(cons[idx]))
    metrics_pt = auroc_auprc(y, p)
    ci = bootstrap_ci(y, p, n_boot=200, seed=20261121)
    payload = {
        "retrieved_at": utc_now(),
        "model_version": "l2-small-0.4",
        "rule": "higher site conservation (panel-cluster Shannon occupancy) → more likely ligand-contact residue",
        "split": "frozen l2-small-0.4 test proteins",
        "method": conservation_method(),
        "n_sequences": len(seqs),
        "n_seq_fail": n_seq_fail,
        "n_test_genes_used": n_genes,
        "mean_homologs_on_used": (n_homologs / n_genes) if n_genes else 0,
        "n_missing_cons": n_missing,
        "metrics": metrics_pt,
        "bootstrap": {"auroc_ci": ci.get("auroc_ci"), "auprc_ci": ci.get("auprc_ci"), "n_boot": ci.get("n_boot")},
        "note": "Unsupervised B0 complement to pocketness/cleft. Conservation is recomputed from frozen AF sequences; official B2_gbdt numbers are not replaced.",
    }
    _write(RESULTS / "l2_b0_conservation.json", payload)
    return payload


def metal_stratum() -> dict[str, Any]:
    metrics = _load(RESULTS / "models" / "l2" / "metrics.json")
    test_symbols = set(((metrics.get("split") or {}).get("test_symbols")) or [])
    labels = _load(RESULTS / "l2_labels.json")
    y: list[int] = []
    n_genes = 0
    n_with_metal = 0
    n_cif_missing = 0
    n_cif_used = 0
    gene_rows = []
    for gene in labels.get("genes") or []:
        symbol = gene.get("symbol")
        if symbol not in test_symbols or not gene.get("ok"):
            continue
        accession = gene.get("uniprot")
        construct = {int(x) for x in gene.get("construct") or []}
        druglike = {int(x) for x in gene.get("positive_positions") or []}
        metal: set[int] = set()
        used = []
        for pdb_id in gene.get("pdb_ids") or ([gene.get("pdb_id")] if gene.get("pdb_id") else []):
            if not pdb_id:
                continue
            path = _cif_path(str(pdb_id).lower())
            if path is None:
                n_cif_missing += 1
                continue
            pockets = experimental_pockets(
                path,
                mutation_uniprot=None,
                uniprot_acc=accession,
                max_residues=None,
                druglike=False,
            )
            n_cif_used += 1
            used.append(str(pdb_id).lower())
            for pocket in pockets.get("pockets") or []:
                kind = classify_comp(str(pocket.get("comp_id") or ""), n_heavy=int(pocket.get("n_ligand_atoms") or 0))
                if kind != "metal":
                    continue
                for row in pocket.get("residues") or []:
                    pos = row.get("uniprot_pos")
                    if pos is None:
                        continue
                    metal.add(int(pos))
        n_genes += 1
        if metal:
            n_with_metal += 1
        overlap = sorted(metal & druglike)
        gene_rows.append(
            {
                "symbol": symbol,
                "uniprot": accession,
                "n_construct": len(construct),
                "n_druglike": len(druglike),
                "n_metal": len(metal),
                "n_overlap_druglike": len(overlap),
                "pdb_ids_used": used,
            }
        )
        for pos in sorted(construct):
            y.append(1 if pos in metal else 0)
    n_pos = int(sum(y))
    payload = {
        "retrieved_at": utc_now(),
        "model_version": "l2-small-0.4",
        "split": "frozen test proteins, local mmCIF only",
        "n_test_genes": n_genes,
        "n_genes_with_metal_contacts": n_with_metal,
        "n_cif_used": n_cif_used,
        "n_cif_missing": n_cif_missing,
        "n_construct_residues": len(y),
        "n_metal_residues": n_pos,
        "genes": gene_rows,
        "note": "Metal contacts are a separate stratum. Main L2 labels still exclude metals. No Landfall test AUROC is replaced.",
    }
    _write(RESULTS / "l2_metal_stratum.json", payload)
    return payload


def run() -> dict[str, Any]:
    ensure_dirs()
    b0 = conservation_b0()
    metal = metal_stratum()
    summary = {
        "retrieved_at": utc_now(),
        "b0_conservation": b0.get("metrics"),
        "metal": {
            "n_genes_with_metal_contacts": metal.get("n_genes_with_metal_contacts"),
            "n_metal_residues": metal.get("n_metal_residues"),
            "n_cif_used": metal.get("n_cif_used"),
            "n_cif_missing": metal.get("n_cif_missing"),
        },
    }
    for index_path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        if not index_path.exists():
            continue
        index = _load(index_path)
        l2 = dict(index.get("l2") or {})
        l2["b0_conservation_auroc"] = (b0.get("metrics") or {}).get("auroc")
        l2["b0_conservation_auprc"] = (b0.get("metrics") or {}).get("auprc")
        l2["metal_n_residues"] = metal.get("n_metal_residues")
        l2["metal_n_genes"] = metal.get("n_genes_with_metal_contacts")
        index["l2"] = l2
        _write(index_path, index)
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
