"""GTEx v8 transcript TPM → per-isoform tissue medians. Numbers come from the GCT, not guesses."""

from __future__ import annotations

import statistics
from pathlib import Path
from typing import Any, Iterable


def strip_version(ensembl_id: str | None) -> str:
    if not ensembl_id:
        return ""
    return ensembl_id.split(".")[0].strip()


def parse_sample_tissues(path: Path) -> dict[str, str]:
    """SAMPID → SMTSD. Skip rows with an empty detailed tissue."""
    out: dict[str, str] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        try:
            i_id = header.index("SAMPID")
            i_tissue = header.index("SMTSD")
        except ValueError as exc:
            raise ValueError(f"sample attributes missing SAMPID/SMTSD: {header[:12]}") from exc
        for line in handle:
            row = line.rstrip("\n").split("\t")
            if len(row) <= max(i_id, i_tissue):
                continue
            sampid = row[i_id].strip()
            tissue = row[i_tissue].strip()
            if sampid and tissue:
                out[sampid] = tissue
    return out


def sample_tissue_index(header_samples: list[str], sampid_to_tissue: dict[str, str]) -> list[str | None]:
    return [sampid_to_tissue.get(sample) for sample in header_samples]


def median_tpm(values: list[float]) -> float:
    if not values:
        raise ValueError("empty TPM list")
    return float(statistics.median(values))


def tissues_from_row(values: list[str], sample_tissues: list[str | None]) -> tuple[list[dict[str, Any]], int]:
    buckets: dict[str, list[float]] = {}
    n_mapped = 0
    n = min(len(values), len(sample_tissues))
    for i in range(n):
        tissue = sample_tissues[i]
        if not tissue:
            continue
        raw = values[i]
        if raw in {"", "NA", "NaN", "nan"}:
            continue
        try:
            tpm = float(raw)
        except ValueError:
            continue
        buckets.setdefault(tissue, []).append(tpm)
        n_mapped += 1
    tissues = [
        {
            "tissue": tissue,
            "median_tpm": median_tpm(vals),
            "n_samples": len(vals),
        }
        for tissue, vals in buckets.items()
        if vals
    ]
    tissues.sort(key=lambda row: (-row["median_tpm"], row["tissue"]))
    return tissues, n_mapped


def compact_transcript(
    *,
    gtex_id: str,
    gene_id: str,
    tissues: list[dict[str, Any]],
    n_samples: int,
) -> dict[str, Any]:
    return {
        "transcript_id": strip_version(gtex_id),
        "gtex_id": gtex_id,
        "gene_id": gene_id,
        "found": True,
        "n_samples": n_samples,
        "n_tissues": len(tissues),
        "tissues": tissues,
    }


def missing_transcript(transcript_id: str) -> dict[str, Any]:
    return {
        "transcript_id": strip_version(transcript_id),
        "gtex_id": None,
        "gene_id": None,
        "found": False,
        "n_samples": 0,
        "n_tissues": 0,
        "tissues": [],
    }


def merge_gene_isoforms(
    ensembl_ids: Iterable[str],
    gct_hits: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    seen: set[str] = set()
    out: list[dict[str, Any]] = []
    for raw_id in ensembl_ids:
        key = strip_version(raw_id)
        if not key or key in seen:
            continue
        seen.add(key)
        out.append(gct_hits.get(key) or missing_transcript(key))
    extra = [gct_hits[key] for key in sorted(gct_hits) if key not in seen]
    extra.sort(key=lambda row: -(row.get("tissues") or [{}])[0].get("median_tpm", 0) if row.get("tissues") else 0)
    out.extend(extra)
    return out
