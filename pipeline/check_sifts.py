"""Sample ≥1000 SIFTS-mapped residues and compare PDB vs UniProt amino acids."""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.mmcif import read_atoms  # noqa: E402
from landfall.sifts_check import compare_residue, mapped_residues, sequences_from_uniprot  # noqa: E402
from pipeline.fetch_genes import cache_load  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, DEMO, RAW, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402

SEED = 20261118
N_SAMPLE = 1000
TARGET = 0.99


def _genes() -> list[dict[str, str]]:
    return json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))["demo_genes"]


def _uniprot_sequences(accession: str) -> dict[str, str]:
    cached = cache_load(CACHE / "uniprot" / f"{accession}.json")
    if not cached:
        return {}
    payload, _ = cached
    return sequences_from_uniprot(payload, accession)


def _pdb_id_from_path(path: Path) -> str:
    stem = path.stem.lower()
    return stem.replace("_updated", "")


def collect_pool(accessions: set[str]) -> list[Any]:
    rows = []
    for path in sorted((RAW / "pdb").glob("*.cif")):
        atoms = read_atoms(path)
        rows.extend(mapped_residues(_pdb_id_from_path(path), atoms, accessions=accessions))
    return rows


def attach_summary(summary: dict[str, Any]) -> None:
    public = {k: summary[k] for k in summary if k != "sample"}
    public["mismatch_examples"] = [row for row in summary.get("sample", []) if not row.get("match") and not row.get("unevaluable")][:12]
    for folder in (DEMO, WEB_DEMO):
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "sifts_check.json").write_text(json.dumps(public, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        index_path = folder / "index.json"
        if index_path.exists():
            index = json.loads(index_path.read_text(encoding="utf-8"))
            index["sifts_check"] = {
                "n_compared": summary.get("n_compared"),
                "n_concordant": summary.get("n_concordant"),
                "concordance": summary.get("concordance"),
                "target": summary.get("target"),
                "pass": summary.get("pass"),
            }
            index_path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main() -> int:
    ensure_dirs()
    genes = _genes()
    accessions = {g["uniprot"] for g in genes}
    sequences: dict[str, str] = {}
    for acc in accessions:
        sequences.update(_uniprot_sequences(acc))
    pool = collect_pool(accessions)
    rng = random.Random(SEED)
    if len(pool) <= N_SAMPLE:
        chosen = list(pool)
    else:
        chosen = rng.sample(pool, N_SAMPLE)
    sample = [compare_residue(row, sequences) for row in chosen]
    compared = [row for row in sample if not row.get("unevaluable")]
    concordant = [row for row in compared if row.get("match")]
    n_compared = len(compared)
    n_ok = len(concordant)
    rate = (n_ok / n_compared) if n_compared else None
    reason_counts: dict[str, int] = {}
    mismatches = []
    for row in compared:
        if row.get("match"):
            continue
        mismatches.append(row)
        for reason in row.get("reasons") or []:
            reason_counts[reason] = reason_counts.get(reason, 0) + 1
    structures = sorted({row.pdb_id for row in pool})
    summary = {
        "retrieved_at": utc_now(),
        "seed": SEED,
        "n_requested": N_SAMPLE,
        "n_pool": len(pool),
        "n_sampled": len(sample),
        "n_compared": n_compared,
        "n_unevaluable": len(sample) - n_compared,
        "n_concordant": n_ok,
        "concordance": None if rate is None else round(rate, 6),
        "target": TARGET,
        "pass": bool(rate is not None and rate >= TARGET and n_compared >= N_SAMPLE),
        "rule": "Random SIFTS-mapped residues from demo-gene experimental mmCIF. Concordant if PDB parent amino acid equals UniProt sequence at SIFTS position. Modified residues (e.g. MSE) count as match when the parent amino acid agrees. Mismatches are labelled, not dropped.",
        "accessions": sorted(accessions),
        "structures": structures,
        "n_mismatches": len(mismatches),
        "mismatch_reasons": dict(sorted(reason_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
        "sample": sample,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "sifts_residue_check.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    attach_summary(summary)
    print(
        json.dumps(
            {
                "n_pool": len(pool),
                "n_compared": n_compared,
                "n_concordant": n_ok,
                "concordance": summary["concordance"],
                "pass": summary["pass"],
                "n_mismatches": len(mismatches),
                "mismatch_reasons": summary["mismatch_reasons"],
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
