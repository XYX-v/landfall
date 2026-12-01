"""Parse AlphaMissense hg38 TSV rows. Scores come from the file; never invented."""

from __future__ import annotations

import re
from typing import Any, Iterable

PROTEIN_VARIANT = re.compile(r"^([A-Z])(\d+)([A-Z*])$")
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def parse_protein_variant(text: str) -> tuple[str, int, str] | None:
    m = PROTEIN_VARIANT.match((text or "").strip())
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def parse_row(line: str, fields: tuple[str, ...] | None = None) -> dict[str, Any] | None:
    if not line or line.startswith("#"):
        return None
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 10:
        return None
    header = fields or (
        "chrom",
        "pos",
        "ref",
        "alt",
        "genome",
        "uniprot_id",
        "transcript_id",
        "protein_variant",
        "am_pathogenicity",
        "am_class",
    )
    raw = {header[i]: cols[i] if i < len(cols) else "" for i in range(min(len(header), 10))}
    parsed = parse_protein_variant(raw.get("protein_variant") or "")
    try:
        pos = int(raw.get("pos") or "")
        score = float(raw.get("am_pathogenicity") or "")
    except ValueError:
        return None
    if parsed is None:
        return None
    aa_ref, protein_pos, aa_alt = parsed
    chrom = str(raw.get("chrom") or "").removeprefix("chr")
    return {
        "chrom": chrom,
        "pos": pos,
        "ref": (raw.get("ref") or "").upper(),
        "alt": (raw.get("alt") or "").upper(),
        "genome": raw.get("genome") or None,
        "uniprot_id": raw.get("uniprot_id") or None,
        "transcript_id": raw.get("transcript_id") or None,
        "protein_variant": raw.get("protein_variant"),
        "protein_pos": protein_pos,
        "aa_ref": aa_ref,
        "aa_alt": aa_alt,
        "am_pathogenicity": score,
        "am_class": raw.get("am_class") or None,
    }


def pick_variant(
    rows: Iterable[dict[str, Any]],
    *,
    protein_variant: str | None = None,
    chrom: str | None = None,
    pos: int | None = None,
    ref: str | None = None,
    alt: str | None = None,
) -> dict[str, Any] | None:
    wanted_aa = (protein_variant or "").upper()
    want_chrom = str(chrom).removeprefix("chr") if chrom else None
    genomic_hits = []
    aa_hits = []
    for row in rows:
        if want_chrom and pos is not None and ref and alt:
            if (
                str(row.get("chrom")) == want_chrom
                and int(row.get("pos") or 0) == int(pos)
                and str(row.get("ref")) == ref.upper()
                and str(row.get("alt")) == alt.upper()
            ):
                genomic_hits.append(row)
        if wanted_aa and str(row.get("protein_variant") or "").upper() == wanted_aa:
            aa_hits.append(row)
    if genomic_hits:
        return genomic_hits[0]
    if aa_hits:
        return aa_hits[0]
    return None


def compact_strip(rows: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """One point per protein position: the highest AM score at that residue."""
    by_pos: dict[int, dict[str, Any]] = {}
    for row in rows:
        pos = row.get("protein_pos")
        if not isinstance(pos, int) or pos <= 0:
            continue
        prev = by_pos.get(pos)
        score = row.get("am_pathogenicity")
        if prev is None:
            by_pos[pos] = {
                "protein_pos": pos,
                "am_pathogenicity": score,
                "am_class": row.get("am_class"),
                "protein_variant": row.get("protein_variant"),
                "n_snv": 1,
            }
            continue
        prev["n_snv"] = int(prev.get("n_snv") or 0) + 1
        if score is not None and score > (prev.get("am_pathogenicity") or -1):
            prev["am_pathogenicity"] = score
            prev["am_class"] = row.get("am_class")
            prev["protein_variant"] = row.get("protein_variant")
    out = list(by_pos.values())
    out.sort(key=lambda r: r["protein_pos"])
    return out


def parse_aa_row(line: str) -> dict[str, Any] | None:
    if not line or line.startswith("#") or line.startswith("uniprot_id"):
        return None
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 4:
        return None
    parsed = parse_protein_variant(cols[1])
    if parsed is None:
        return None
    aa_ref, protein_pos, aa_alt = parsed
    try:
        score = float(cols[2])
    except ValueError:
        return None
    return {
        "uniprot_id": cols[0],
        "protein_variant": cols[1],
        "protein_pos": protein_pos,
        "aa_ref": aa_ref,
        "aa_alt": aa_alt,
        "am_pathogenicity": score,
        "am_class": cols[3] or None,
    }


def compact_saturation(rows: Iterable[dict[str, Any]], *, amino_acids: str = AMINO_ACIDS) -> dict[str, Any]:
    """Dense 20 x L map. Missing cells stay null, never 0."""
    index = {aa: i for i, aa in enumerate(amino_acids)}
    length = 0
    wt: dict[int, str] = {}
    for row in rows:
        pos = row.get("protein_pos")
        if not isinstance(pos, int) or pos <= 0:
            continue
        length = max(length, pos)
        if pos not in wt and row.get("aa_ref"):
            wt[pos] = str(row["aa_ref"])
    scores: list[list[float | None]] = [[None] * len(amino_acids) for _ in range(length)]
    classes: list[list[str | None]] = [[None] * len(amino_acids) for _ in range(length)]
    n_cells = 0
    for row in rows:
        pos = row.get("protein_pos")
        alt = row.get("aa_alt")
        if not isinstance(pos, int) or alt not in index:
            continue
        col = index[alt]
        scores[pos - 1][col] = row.get("am_pathogenicity")
        classes[pos - 1][col] = row.get("am_class")
        n_cells += 1
    return {
        "amino_acids": amino_acids,
        "length": length,
        "n_cells": n_cells,
        "wt": "".join(wt.get(i, "X") for i in range(1, length + 1)),
        "scores": scores,
        "classes": classes,
    }
