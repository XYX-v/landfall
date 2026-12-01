"""Score frozen l1-evo-0.1 on ClinVar 1-star missense in held-out test-cluster genes.

This is not the official ≥2-star test and does not replace l1-small-0.3.
Labels are noisier than the ≥2-star official test.
"""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.clinvar_l1 import iter_panel_clinvar, map_rows  # noqa: E402
from landfall.conservation import per_site_conservation, site_scores  # noqa: E402
from landfall.evo import site_esm  # noqa: E402
from landfall.gtf_transcripts import build_transcripts  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace, sequence_from_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.extract_af_panel import panel_config  # noqa: E402
from pipeline.l1_evo_gate import FEATURE_BOTH  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l1 import (  # noqa: E402
    attach_features,
    join_am,
    load_constraint,
    load_pockets_by_uniprot,
    matrix,
)

VERSION = "l1-evo-0.1"


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _cache_json(folder: Path, acc: str):
    path = folder / f"{acc}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _missing(accs: list[str], folder: Path) -> list[str]:
    return [a for a in accs if a and not (folder / f"{a}.json").exists()]


def _fill_caches(accs: list[str]) -> dict:
    msa_miss = _missing(accs, CACHE / "swiss_msa")
    esm_miss = _missing(accs, CACHE / "esm")
    filled = {"msa_missing": msa_miss, "esm_missing": esm_miss, "msa_ran": False, "esm_ran": False}
    if msa_miss:
        from pipeline.build_swiss_msa import main as build_msa

        print(json.dumps({"fill_msa": msa_miss}, ensure_ascii=False), flush=True)
        build_msa()
        filled["msa_ran"] = True
    if esm_miss:
        from pipeline.build_esm_llr import main as build_esm

        print(json.dumps({"fill_esm": esm_miss}, ensure_ascii=False), flush=True)
        build_esm()
        filled["esm_ran"] = True
    return filled


def _overlay(rows: list[dict], uniprot_of: dict[str, str]) -> list[dict]:
    out = []
    for row in rows:
        copy = dict(row)
        acc = copy.get("uniprot") or uniprot_of.get(copy["symbol"], "")
        copy["uniprot"] = acc
        copy.update(site_scores(_cache_json(CACHE / "swiss_msa", acc), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        copy.update(site_esm(_cache_json(CACHE / "esm", acc), int(copy["protein_pos"]), copy["aa_ref"], copy["aa_alt"]))
        out.append(copy)
    return out


def main() -> int:
    ensure_dirs()
    panel = panel_config()
    metrics = _load(RESULTS / "models" / "l1" / "metrics.json")
    test_symbols = list((metrics.get("split") or {}).get("test_symbols") or [])
    rows_all = _load(RESULTS / "models" / "l1" / "rows.json")
    seen = {str(r.get("clinvar_id")) for r in rows_all}
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"] if g["symbol"] in set(test_symbols)}
    fill = _fill_caches(list(uniprot_of.values()))
    transcripts = build_transcripts(
        Path(panel["gencode_gtf"]) if Path(panel["gencode_gtf"]).is_absolute() else ROOT / panel["gencode_gtf"],
        Path(panel["cds_fasta"]) if Path(panel["cds_fasta"]).is_absolute() else ROOT / panel["cds_fasta"],
        test_symbols,
    )
    traces = {}
    seqs = {}
    cluster_of = {}
    for symbol, acc in uniprot_of.items():
        path = _af_path(acc)
        if path is None:
            continue
        tr = add_geometry(read_ca_trace(path))
        traces[symbol] = tr
        seqs[symbol] = sequence_from_trace(tr)
        cluster_of[symbol] = next((str(r.get("cluster")) for r in rows_all if r.get("symbol") == symbol), symbol)
    cons = per_site_conservation(seqs, cluster_of, max_homologs=8)
    vcf = Path(panel["clinvar_vcf"]) if Path(panel["clinvar_vcf"]).is_absolute() else ROOT / panel["clinvar_vcf"]
    raw = iter_panel_clinvar(vcf, test_symbols, min_stars=1)
    star1 = [r for r in raw if int(r.get("stars") or 0) == 1 and str(r.get("clinvar_id")) not in seen]
    mapped, stats = map_rows(star1, transcripts, seqs)
    constraint = load_constraint(
        ROOT / panel["constraint_tsv"] if not Path(panel["constraint_tsv"]).is_absolute() else Path(panel["constraint_tsv"]),
        test_symbols,
    )
    n_am = join_am(ROOT / panel["am_hg38"] if not Path(panel["am_hg38"]).is_absolute() else Path(panel["am_hg38"]), mapped)
    pockets = load_pockets_by_uniprot()
    feats = _overlay(attach_features(mapped, traces, constraint, pockets, uniprot_of, cons), uniprot_of)
    model_path = RESULTS / "models" / VERSION / "gbdt.pkl"
    gbdt = pickle.load(model_path.open("rb"))
    pred = gbdt.predict_proba(matrix(feats, FEATURE_BOTH))[:, 1] if feats else []
    y = [int(r["y"]) for r in feats]
    gbdt_m = auroc_auprc(y, [float(p) for p in pred])
    am_scores = [r.get("am_pathogenicity") for r in feats]
    am_m = auroc_auprc(y, am_scores)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "model_version": VERSION,
        "official_test_used": False,
        "label_note": "ClinVar 1-star missense on frozen test-cluster genes. Noisier than the ≥2-star official test.",
        "n_test_symbols": len(test_symbols),
        "n_raw_star1": len(star1),
        "mapping": stats,
        "n_scored": len(feats),
        "n_am_joined": n_am,
        "feature_cols": FEATURE_BOTH,
        "cache_fill": fill,
        "gbdt": gbdt_m,
        "alphamissense": am_m,
        "note": "Frozen l1-evo-0.1 scored once on this external slice. Not the official ≥2-star test. AlphaMissense is an external baseline, not a feature. ESM pretraining may include homologs of test proteins.",
    }
    dest = RESULTS / "l1_evo_star1_external.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("n_scored", "gbdt", "alphamissense", "mapping")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
