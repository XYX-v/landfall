"""Ligand / artifact classification for L2 labels. BioLiP-like, no invented chemistry."""

from __future__ import annotations

# Crystallisation / buffer / solvent. Never binding-site positives.
IGNORE_COMP = {
    "HOH", "DOD", "WAT", "OH", "NH2", "NH3", "NH4", "ACE",
    "SO4", "SO3", "PO4", "NO3", "CO3", "BCT", "PO3",
    "GOL", "EDO", "PEG", "PGE", "PG4", "PG5", "PG6", "1PE", "2PE", "P6G", "15P",
    "PE3", "PE4", "PE5", "PE6", "PE7", "PE8", "12P", "33P", "7PE", "XPE",
    "DMS", "DMSO", "ACT", "ACY", "FMT", "CIT", "TAR", "TLA", "MLT", "MLA",
    "CL", "NA", "MG", "K", "BR", "IOD", "IOD", "I", "F", "LI", "RB", "CS", "SR",
    "EOH", "IPA", "BME", "DTT", "MPD", "MES", "TRS", "EPE", "HEP", "BME",
    "CAC", "HEZ", "BOG", "LMT", "D10", "C8E", "CXE", "D12", "SDS", "LDAO",
    "IMD", "EPE", "POP", "P4C", "B3P", "P33", "C15", "OCT", "D1D",
    "UNL", "UNX", "UNK",
}

# Glycans / monosaccharides. Often crystal contacts, not small-molecule pockets.
SUGAR_COMP = {
    "NAG", "NDG", "BMA", "MAN", "GAL", "GLA", "GLC", "BGC", "FUC", "FUL",
    "SIA", "NGA", "XYL", "XYS", "MAL", "SUC", "FRU", "FUC", "A2G", "RAM",
    "RIB", "BDF", "GCU", "IDR", "ADA", "GCS", "NAG", "MMA", "AFL", "FCB",
}

METAL_COMP = {
    "ZN", "MN", "FE", "CU", "CO", "NI", "CD", "HG", "PT", "AU", "AG", "AL",
    "CA", "MG", "NA", "K", "MO", "W", "YB", "GD", "TB", "SM", "EU", "HO",
    "FE2", "FE3", "FES", "SF4", "F3S", "MOS", "CU1", "CU2", "NI1", "ZN2",
}

# Organic cofactors kept as a separate kind; product labels include them (ATP site etc.).
ORGANIC_COFACTOR = {
    "NAD", "NAP", "NDP", "NAI", "NAD", "FAD", "FMN", "FES", "SF4",
    "HEM", "HEC", "HEA", "HEB", "HEO",
    "ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "APC",
    "GTP", "GDP", "GMP", "GNP", "GCP", "GSP",
    "CTP", "CDP", "CMP", "UTP", "UDP", "UMP", "TTP", "TDP", "TMP",
    "SAM", "SAH", "COA", "ACO", "PLP", "TPP", "PQQ", "FAD", "FMN",
    "NPD", "ADX", "UDP", "UMP",
}

MIN_HEAVY_DRUGLIKE = 8


def _is_hydrogen(atom_id: str, element: str | None = None) -> bool:
    el = (element or "").strip().upper()
    if el in {"H", "D", "T"}:
        return True
    if el:
        return False
    name = (atom_id or "").strip().upper()
    return bool(name) and name[0] == "H"


def n_heavy_atoms(atoms: list, *, atom_id_attr: str = "atom_id", element_attr: str = "element") -> int:
    n = 0
    for atom in atoms:
        if isinstance(atom, dict):
            aid = str(atom.get(atom_id_attr) or "")
            el = atom.get(element_attr)
        else:
            aid = str(getattr(atom, atom_id_attr, "") or "")
            el = getattr(atom, element_attr, None) if hasattr(atom, element_attr) else None
        if _is_hydrogen(aid, el if isinstance(el, str) else None):
            continue
        n += 1
    return n


def classify_comp(comp: str, *, n_heavy: int | None = None) -> str:
    """Return ignore | sugar | metal | cofactor | ligand."""
    key = (comp or "").strip().upper()
    if not key or key in IGNORE_COMP:
        return "ignore"
    if key in SUGAR_COMP:
        return "sugar"
    if key in METAL_COMP:
        return "metal"
    if key in ORGANIC_COFACTOR:
        return "cofactor"
    if n_heavy is not None and n_heavy < MIN_HEAVY_DRUGLIKE:
        return "ignore"
    return "ligand"


def product_positive(kind: str) -> bool:
    """Residues contacting these kinds are L2 product positives."""
    return kind in {"ligand", "cofactor"}
