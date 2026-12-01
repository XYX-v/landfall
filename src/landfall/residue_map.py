"""UniProt residue → AlphaFold / PDB author-label mapping. No network."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any


@dataclass(frozen=True)
class PdbResidue:
    pdb_id: str
    chain_id: str
    entity_id: int | None
    unp_start: int
    unp_end: int
    pdb_start: int
    pdb_end: int
    auth_start: int | None
    auth_end: int | None


@dataclass(frozen=True)
class ResidueHit:
    uniprot_pos: int
    alphafold_resnum: int | None
    alphafold_id: str | None
    pdb_id: str | None
    chain_id: str | None
    auth_seq_id: int | None
    label_seq_id: int | None
    note: str | None = None


def covers(span: PdbResidue, uniprot_pos: int) -> bool:
    return span.unp_start <= uniprot_pos <= span.unp_end


def pick_span(spans: list[PdbResidue], uniprot_pos: int) -> PdbResidue | None:
    covering = [s for s in spans if covers(s, uniprot_pos)]
    if not covering:
        return None
    covering.sort(
        key=lambda s: (
            0 if (s.chain_id or "").upper() == "A" else 1,
            0 if s.auth_start is not None else 1,
            -(s.unp_end - s.unp_start),
            s.pdb_id,
        )
    )
    return covering[0]


def pdb_coords(span: PdbResidue, uniprot_pos: int) -> tuple[int, int | None]:
    offset = uniprot_pos - span.unp_start
    label = span.pdb_start + offset
    auth = None if span.auth_start is None else span.auth_start + offset
    return label, auth


def map_residue(
    uniprot_pos: int,
    *,
    alphafold_id: str | None,
    uniprot_length: int | None,
    spans: list[PdbResidue],
) -> ResidueHit:
    af_res = None
    if alphafold_id and uniprot_length and 1 <= uniprot_pos <= uniprot_length:
        af_res = uniprot_pos
    span = pick_span(spans, uniprot_pos)
    if span is None:
        return ResidueHit(
            uniprot_pos=uniprot_pos,
            alphafold_resnum=af_res,
            alphafold_id=alphafold_id,
            pdb_id=None,
            chain_id=None,
            auth_seq_id=None,
            label_seq_id=None,
            note="no experimental structure covers this UniProt position",
        )
    label, auth = pdb_coords(span, uniprot_pos)
    return ResidueHit(
        uniprot_pos=uniprot_pos,
        alphafold_resnum=af_res,
        alphafold_id=alphafold_id,
        pdb_id=span.pdb_id,
        chain_id=span.chain_id,
        auth_seq_id=auth,
        label_seq_id=label,
        note=None,
    )


def format_lock(hit: ResidueHit) -> str:
    parts: list[str] = []
    if hit.alphafold_id and hit.alphafold_resnum:
        parts.append(f"{hit.alphafold_id} res {hit.alphafold_resnum}")
    if hit.pdb_id and hit.chain_id:
        auth = f" auth {hit.auth_seq_id}" if hit.auth_seq_id is not None else ""
        label = f" label {hit.label_seq_id}" if hit.label_seq_id is not None else ""
        parts.append(f"{hit.pdb_id} {hit.chain_id}{auth}{label}")
    if not parts:
        return hit.note or "unmapped"
    return " · ".join(parts)


def hit_as_dict(hit: ResidueHit) -> dict[str, Any]:
    return asdict(hit)


def spans_from_pdbe_uniprot_mapping(payload: dict[str, Any], accession: str) -> list[PdbResidue]:
    """Parse PDBe /api/mappings/uniprot/{acc} JSON. Missing fields stay None."""
    root = payload.get(accession) or payload.get(accession.upper()) or {}
    pdb_block = root.get("PDB") or {}
    spans: list[PdbResidue] = []
    for pdb_id, entry in pdb_block.items():
        mappings: list[Any]
        if isinstance(entry, list):
            mappings = entry
        elif isinstance(entry, dict):
            mappings = entry.get("mappings") or []
        else:
            continue
        if not mappings:
            continue
        for item in mappings:
            start = item.get("start") or {}
            end = item.get("end") or {}
            unp_start = item.get("unp_start")
            unp_end = item.get("unp_end")
            if unp_start is None or unp_end is None:
                continue
            pdb_start = start.get("residue_number")
            pdb_end = end.get("residue_number")
            if pdb_start is None:
                pdb_start = unp_start
            if pdb_end is None:
                pdb_end = unp_end
            spans.append(
                PdbResidue(
                    pdb_id=str(pdb_id).lower(),
                    chain_id=str(item.get("chain_id") or item.get("struct_asym_id") or ""),
                    entity_id=item.get("entity_id"),
                    unp_start=int(unp_start),
                    unp_end=int(unp_end),
                    pdb_start=int(pdb_start),
                    pdb_end=int(pdb_end),
                    auth_start=start.get("author_residue_number"),
                    auth_end=end.get("author_residue_number"),
                )
            )
    return spans
