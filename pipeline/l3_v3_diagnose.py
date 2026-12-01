"""L3 v3 diagnosis: where label conflicts come from. Frozen 55 test proteins not scored."""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_v3_labels import (  # noqa: E402
    LOG10_20,
    LOG10_5,
    clean_subset_mask,
    delta_pchembl,
    is_threshold_edge,
    summarize_pair_conflicts,
    training_keep_A,
    volume_scores,
)
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from pipeline.l3_v2_data import frozen_test_accessions, load_train_rows  # noqa: E402
from pipeline.l3_v3_chembl import attach_local_denoise, load_local_measurements, sqlite_path_from_extract  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402


def _fmt(doc: dict[str, Any]) -> str:
    p = doc["pairs"]
    c = doc["chembl"]
    cl = doc["clean_subset"]
    a = doc["candidate_A_preview"]
    lines = [
        "L3 v3 diagnosis (train proteins only; frozen 55 not scored)",
        f"retrieved_at: {doc['retrieved_at']}",
        "Research/teaching use only. Numbers from pairs.json plus local ChEMBL SQLite.",
        "",
        "== 1. what v2 40.7% actually is ==",
        f"n={p['n']} n_pos={p['n_pos']} prevalence={None if not p['n'] else p['n_pos']/p['n']}",
        f"mutation_groups={p['n_mutation_groups']} with_ge2={p['n_mutation_ge2']} y_mixed={p['n_mutation_y_mixed']} frac_mixed={p['frac_mutation_mixed_of_ge2']}",
        f"of mixed mutations, internally consistent per (mut,mol)={p['n_mutation_mixed_mol_internally_consistent']}",
        "Those mixed-y mutations are compound-specific SAR, not the same pair disagreeing with itself.",
        f"same (mut,mol) with >=2 rows={p['n_mut_mol_ge2_rows']} of which y-mixed={p['n_mut_mol_y_mixed']}",
        "",
        "== 2. threshold edge (5–20×) ==",
        f"n_edge_5_to_20x={p['n_edge_5_to_20x']} frac={p['frac_edge_5_to_20x']}",
        f"n_clear_neg_lt5x={p['n_clear_neg_lt5x']} n_clear_pos_ge20x={p['n_clear_pos_ge20x']}",
        f"mut-mol mixed with any edge row={p['n_mut_mol_mixed_with_any_edge']} all-edge={p['n_mut_mol_mixed_all_edge']}",
        "Edge = log10(fold) in [log10(5), log10(20)] around the y=1 cut at 10× (Δp=1).",
        "",
        "== 3. assay type / Ki vs IC50 / docs / salts from pairs.json ==",
        f"same (mut,mol,type) >=2 rows={p['n_assay_ge2_rows']} y-mixed within type={p['n_assay_y_mixed']}",
        f"(mut,mol) with multiple standard_types={p['n_mut_mol_multi_standard_type']}",
        f"(mut,mol) with both Ki and IC50={p['n_mut_mol_ki_and_ic50']} of which y disagree={p['n_mut_mol_ki_ic50_disagree']}",
        f"(mut,mol) with multiple doc_id in pairs={p['n_mut_mol_multi_doc']}",
        f"same scaffold (InChIKey-14) with >=2 molregno on a mutation={p['n_scaffold_multi_molregno']} y-mixed={p['n_scaffold_multi_mol_y_mixed']}",
        f"target_types={json.dumps(p['target_types'], ensure_ascii=False)}",
        "",
        "== 4. local ChEMBL extras (no download) ==",
        f"status={c.get('status')}",
        f"stats={json.dumps(c.get('stats') or {}, ensure_ascii=False, default=str)}",
        "",
        "== 5. clean subset after dropping unreliable records ==",
        f"definition={cl.get('definition')}",
        f"n_keep={cl.get('n_keep')} n_drop={cl.get('n_drop')} frac_keep={cl.get('frac_keep')}",
        f"n_pos_keep={cl.get('n_pos_keep')} n_neg_keep={cl.get('n_neg_keep')}",
        f"drop_reasons={json.dumps(cl.get('drop_reasons') or {}, ensure_ascii=False)}",
        f"volume_auprc_full={doc['volume_full'].get('auprc')} volume_auprc_clean={doc['volume_clean'].get('auprc')}",
        "",
        "== 6. candidate A preview (train-drop only; eval stays full) ==",
        f"n_keep_train={a.get('n_keep')} n_drop={a.get('n_drop')} assay_straddle_groups={a.get('n_assay_straddle_groups')}",
        f"n_drop_assay_straddle={a.get('n_drop_assay_straddle')} n_drop_cross_type={a.get('n_drop_cross_type')}",
        f"n_relabel_vs_original={a.get('n_relabel_vs_original')} n_mut_mol_cross_type={a.get('n_mut_mol_cross_type')}",
        "",
        "== 7. can the conflict be repaired? ==",
        doc.get("verdict") or "",
        "",
    ]
    return "\n".join(lines) + "\n"


def _verdict(pairs: dict[str, Any], chembl: dict[str, Any], clean: dict[str, Any]) -> str:
    mixed_mut = pairs.get("n_mutation_y_mixed") or 0
    consistent = pairs.get("n_mutation_mixed_mol_internally_consistent") or 0
    mol_mixed = pairs.get("n_mut_mol_y_mixed") or 0
    edge = pairs.get("n_edge_5_to_20x") or 0
    n = pairs.get("n") or 1
    stats = (chembl or {}).get("stats") or {}
    ic50_straddle = stats.get("n_ic50_per_doc_straddle_10x")
    ki_dis = pairs.get("n_mut_mol_ki_ic50_disagree") or 0
    parts = [
        f"Main 40.7% mixed-y is across compounds: {consistent}/{mixed_mut} mixed mutations are internally consistent per compound, so mutation-only models cannot separate those rows.",
        f"True same-(mut,mol) label clashes in pairs.json: {mol_mixed} groups.",
        f"Threshold edge (5–20×) covers {edge}/{n} rows ({edge/n:.3f}); many binary errors sit on the cut, not on unit mistakes.",
    ]
    if ic50_straddle is not None:
        parts.append(
            f"IC50 groups whose per-document fold-changes still straddle 10× after local pairing: {ic50_straddle}; "
            f"geom-mean still in 5–20×: {stats.get('n_ic50_geom_mean_still_edge_5_20x')}."
        )
    parts.append(
        f"Ki vs IC50 disagreements: {ki_dis}. "
        f"Mixed cell/BAO/units: cell={stats.get('n_rows_multi_cell_type')} bao={stats.get('n_rows_multi_bao_format')} units={stats.get('n_rows_mixed_standard_units')}."
    )
    parts.append(
        f"Clean subset n={clean.get('n_keep')} (pos={clean.get('n_pos_keep')}). "
        "Label cleaning can remove edge/clash rows from training; it cannot invent compound-specific SAR. "
        "Gate remains on the original full train labels."
    )
    return " ".join(parts)


def main() -> int:
    ensure_dirs()
    test = frozen_test_accessions()
    rows = load_train_rows()
    if any(str(r.get("accession")) in test for r in rows):
        raise SystemExit("L3 v3 diagnosis leaked a frozen test accession")
    pairs = summarize_pair_conflicts(rows)
    sqlite_path = sqlite_path_from_extract()
    chembl_block: dict[str, Any]
    per_doc_straddle = None
    high_spread = None
    if sqlite_path is None:
        chembl_block = {"status": "missing_sqlite", "stats": {}}
    else:
        print(json.dumps({"stage": "chembl", "sqlite": str(sqlite_path)}, ensure_ascii=False), flush=True)
        extra = load_local_measurements(rows, sqlite_path)
        attached = attach_local_denoise(rows, extra)
        chembl_block = {"status": "ok", "sqlite_path": str(sqlite_path), "stats": attached["stats"]}
        per_doc_straddle = attached["per_doc_straddle"]
        high_spread = attached["high_spread"]
        (RESULTS / "l3_v3_chembl_attach.json").write_text(
            json.dumps(
                {
                    "status": "ok",
                    "n": len(rows),
                    "stats": attached["stats"],
                    "n_per_doc_straddle": int(sum(1 for x in per_doc_straddle if x)),
                    "n_high_spread": int(sum(1 for x in high_spread if x)),
                },
                indent=2,
                ensure_ascii=False,
                default=str,
            )
            + "\n",
            encoding="utf-8",
        )
        cache = {
            "median_delta_per_doc": attached["median_delta_per_doc"],
            "spread_val": attached["spread_val"],
            "per_doc_straddle": per_doc_straddle,
            "high_spread": high_spread,
        }
        (RESULTS / "l3_v3_row_denoise.json").write_text(json.dumps(cache, ensure_ascii=False) + "\n", encoding="utf-8")

    clean = clean_subset_mask(rows, per_doc_straddle=per_doc_straddle, high_spread=high_spread)
    y = [int(r["y"]) for r in rows]
    vol = volume_scores(rows)
    keep = clean["keep"]
    y_clean = [y[i] for i, k in enumerate(keep) if k]
    v_clean = [vol[i] for i, k in enumerate(keep) if k]
    volume_full = auroc_auprc(y, vol)
    volume_clean = auroc_auprc(y_clean, v_clean)
    preview_a = training_keep_A(rows)
    preview_a_out = {k: preview_a[k] for k in preview_a if k not in {"keep", "y_train"}}
    verdict = _verdict(pairs, chembl_block, clean)
    payload = {
        "retrieved_at": utc_now(),
        "official_test_used": False,
        "n_frozen_test_held_out": len(test),
        "edge_definition": {"lo_fold": 5, "hi_fold": 20, "lo_delta_p": LOG10_5, "hi_delta_p": LOG10_20, "label_cut": 1.0},
        "pairs": pairs,
        "chembl": chembl_block,
        "clean_subset": {k: clean[k] for k in clean if k != "keep"},
        "volume_full": volume_full,
        "volume_clean": volume_clean,
        "candidate_A_preview": preview_a_out,
        "verdict": verdict,
        "note": "Train accessions only. Frozen L3 test not scored. No BindingDB. No network download.",
    }
    (RESULTS / "l3_v3_diagnosis.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8"
    )
    (RESULTS / "l3_v3_diagnosis.txt").write_text(_fmt(payload), encoding="utf-8")
    print(json.dumps({"status": "ok", "n": len(rows), "n_clean": clean["n_keep"], "chembl": chembl_block.get("status")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
