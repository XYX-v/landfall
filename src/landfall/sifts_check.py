"""Compare SIFTS-mapped PDB residues to UniProt amino acids. No network."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

from landfall.genetic_code import PDB_COMP_TO_1, STANDARD_PDB_COMP
from landfall.mmcif import Atom


@dataclass(frozen=True)
class MappedResidue:
    pdb_id: str
    chain: str
    auth_seq: int | None
    label_seq: int | None
    comp: str
    sifts_acc: str
    sifts_num: int
    pdb_aa: str | None
    modified: bool


def apply_alternative_sequence(canonical: str, features: list[dict[str, Any]]) -> str:
    seq = canonical
    ordered = sorted(
        features,
        key=lambda feat: int(((feat.get("location") or {}).get("start") or {}).get("value") or 0),
        reverse=True,
    )
    for feat in ordered:
        loc = feat.get("location") or {}
        start = int((loc.get("start") or {}).get("value") or 0)
        end = int((loc.get("end") or {}).get("value") or 0)
        if start < 1 or end < start:
            continue
        alt_block = feat.get("alternativeSequence") or {}
        alts = alt_block.get("alternativeSequences") or []
        replacement = alts[0] if alts else ""
        seq = seq[: start - 1] + replacement + seq[end:]
    return seq


def sequences_from_uniprot(payload: dict[str, Any], accession: str) -> dict[str, str]:
    canonical = ((payload.get("sequence") or {}).get("value") or "").upper()
    out: dict[str, str] = {accession: canonical}
    by_id = {
        feat.get("featureId"): feat
        for feat in payload.get("features") or []
        if feat.get("type") == "Alternative sequence" and feat.get("featureId")
    }
    for comment in payload.get("comments") or []:
        if comment.get("commentType") != "ALTERNATIVE PRODUCTS":
            continue
        for iso in comment.get("isoforms") or []:
            ids = [i for i in (iso.get("isoformIds") or []) if isinstance(i, str)]
            seq_ids = iso.get("sequenceIds") or []
            feats = [by_id[sid] for sid in seq_ids if sid in by_id]
            seq = apply_alternative_sequence(canonical, feats) if feats else canonical
            for iid in ids:
                if canonical_uniprot(iid) == accession:
                    out[iid] = seq
    return out


def canonical_uniprot(acc: str) -> str:
    acc = acc.strip()
    if "-" in acc:
        head, tail = acc.split("-", 1)
        if tail.isdigit():
            return head
    return acc


def pdb_parent_aa(comp: str) -> tuple[str | None, bool]:
    name = (comp or "").upper()
    aa = PDB_COMP_TO_1.get(name)
    return aa, bool(aa) and name not in STANDARD_PDB_COMP


def mapped_residues(pdb_id: str, atoms: list[Atom], *, accessions: set[str]) -> list[MappedResidue]:
    """One row per (chain, SIFTS UniProt position) with a CA atom when present."""
    want = {canonical_uniprot(a) for a in accessions}
    best: dict[tuple[str, str, int], Atom] = {}
    for atom in atoms:
        if not atom.sifts_acc or atom.sifts_num is None:
            continue
        if atom.sifts_db and atom.sifts_db.upper() not in {"UNP", "UNIPROT"}:
            continue
        if canonical_uniprot(atom.sifts_acc) not in want:
            continue
        key = (atom.asym, atom.sifts_acc, atom.sifts_num)
        prev = best.get(key)
        if prev is None or (atom.atom_id == "CA" and prev.atom_id != "CA"):
            best[key] = atom
    rows: list[MappedResidue] = []
    for (chain, acc, num), atom in sorted(best.items(), key=lambda kv: (kv[0][0], kv[0][2], kv[0][1])):
        aa, modified = pdb_parent_aa(atom.comp)
        rows.append(
            MappedResidue(
                pdb_id=pdb_id.lower().replace("_updated", ""),
                chain=chain,
                auth_seq=atom.auth_seq,
                label_seq=atom.label_seq,
                comp=atom.comp,
                sifts_acc=acc,
                sifts_num=num,
                pdb_aa=aa,
                modified=modified,
            )
        )
    return rows


def compare_residue(row: MappedResidue, sequences: dict[str, str]) -> dict[str, Any]:
    seq = sequences.get(row.sifts_acc) or sequences.get(canonical_uniprot(row.sifts_acc))
    reasons: list[str] = []
    uniprot_aa = None
    if not seq:
        reasons.append("uniprot_sequence_missing")
    elif row.sifts_num < 1 or row.sifts_num > len(seq):
        reasons.append("uniprot_out_of_range")
    else:
        uniprot_aa = seq[row.sifts_num - 1]
    if row.pdb_aa is None:
        reasons.append("unknown_pdb_comp")
    match = bool(row.pdb_aa and uniprot_aa and row.pdb_aa == uniprot_aa)
    if match and row.modified:
        reasons.append("modified_residue_same_parent")
    if row.pdb_aa and uniprot_aa and row.pdb_aa != uniprot_aa:
        reasons.append("aa_mismatch")
        if row.sifts_acc != canonical_uniprot(row.sifts_acc):
            reasons.append("isoform_accession")
        if row.modified:
            reasons.append("modified_residue")
    unevaluable = "uniprot_sequence_missing" in reasons or "unknown_pdb_comp" in reasons
    return {
        "pdb_id": row.pdb_id,
        "chain": row.chain,
        "auth_seq": row.auth_seq,
        "label_seq": row.label_seq,
        "comp": row.comp,
        "sifts_acc": row.sifts_acc,
        "sifts_num": row.sifts_num,
        "pdb_aa": row.pdb_aa,
        "uniprot_aa": uniprot_aa,
        "modified": row.modified,
        "match": match,
        "unevaluable": unevaluable,
        "reasons": reasons,
    }
