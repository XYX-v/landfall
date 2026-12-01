"""L3 v2 features. Missing stays None (never filled with 0). No fpocket/P2Rank."""

from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable

from landfall.l3_chembl import MUT_FEATURES, PHYSCHEM
from landfall.ligands import classify_comp, n_heavy_atoms

POCKET_RADIUS = 5.0
HOTSPOT_MIN_N = 8
POSFRAC_BINS = 10

STRUCT_DIST_FEATURES = [
    "lig_min_dist",
    "lig_dist_missing",
    "in_pocket",
    "pocket_missing",
    "lig_source_cocrystal",
    "lig_source_af",
]
RDKIT_FEATURES = [
    "rdkit_mw",
    "rdkit_logp",
    "rdkit_hbd",
    "rdkit_hba",
    "rdkit_missing",
]
INTERACT_FEATURES = [
    "vol_x_alogp",
    "vol_x_mw",
    "hydro_x_alogp",
    "charge_x_hba",
    "vol_x_hbd",
    "blosum_x_qed",
]
RANK_FEATURES = [
    "delta_volume_z",
    "blosum62_z",
    "delta_hydro_z",
    "delta_charge_z",
]
HOTSPOT_FEATURES = [
    "hotspot_aa_rate",
    "hotspot_aa_missing",
    "hotspot_posfrac_rate",
    "hotspot_posfrac_missing",
]
SMALL_MUT = ["blosum62", "delta_hydro", "delta_volume", "delta_charge"]
BANNED_SUBSTRINGS = ("fpocket", "p2rank", "pchembl", "am_pathogenicity")


def _finite(value: Any) -> float | None:
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def empty_struct_dist() -> dict[str, float | None]:
    return {
        "lig_min_dist": None,
        "lig_dist_missing": 1.0,
        "in_pocket": None,
        "pocket_missing": 1.0,
        "lig_source_cocrystal": 0.0,
        "lig_source_af": 0.0,
    }


def _acc_ok(raw: str | None, want: str) -> bool:
    if not raw or raw in {".", "?"}:
        return False
    return raw == want or str(raw).startswith(f"{want}-")


def _is_h(atom: Any) -> bool:
    el = (getattr(atom, "element", None) or "").strip().upper()
    if el in {"H", "D", "T"}:
        return True
    name = str(getattr(atom, "atom_id", "") or "").strip().upper()
    return (not el) and bool(name) and name[0] == "H"


def min_ligand_atom_distance(
    atoms: Iterable[Any],
    accession: str,
    positions: Iterable[int],
    *,
    radius: float = POCKET_RADIUS,
) -> dict[int, dict[str, float | None]]:
    """Nearest drug-like/cofactor HETATM to each UniProt position. Missing stays None."""
    wanted = {int(p) for p in positions}
    polymer: dict[int, list[Any]] = defaultdict(list)
    het_groups: dict[tuple[str, str], list[Any]] = defaultdict(list)
    for atom in atoms:
        group = getattr(atom, "group", None)
        if group == "ATOM":
            pos = getattr(atom, "sifts_num", None)
            if pos is None or int(pos) not in wanted:
                continue
            if not _acc_ok(getattr(atom, "sifts_acc", None), accession):
                continue
            if _is_h(atom):
                continue
            polymer[int(pos)].append(atom)
        elif group == "HETATM":
            if _is_h(atom):
                continue
            het_groups[(str(getattr(atom, "comp", "") or ""), str(getattr(atom, "asym", "") or ""))].append(atom)
    ligand_atoms: list[Any] = []
    for (_comp, _asym), group_atoms in het_groups.items():
        kind = classify_comp(_comp, n_heavy=n_heavy_atoms(group_atoms))
        if kind not in {"ligand", "cofactor"}:
            continue
        ligand_atoms.extend(group_atoms)
    out: dict[int, dict[str, float | None]] = {}
    for pos in wanted:
        rec = empty_struct_dist()
        site = polymer.get(pos) or []
        if site and ligand_atoms:
            best = None
            for mut in site:
                mx, my, mz = float(mut.x), float(mut.y), float(mut.z)
                for lig in ligand_atoms:
                    d = math.sqrt((mx - lig.x) ** 2 + (my - lig.y) ** 2 + (mz - lig.z) ** 2)
                    if best is None or d < best:
                        best = d
            rec["lig_min_dist"] = None if best is None else float(best)
            rec["lig_dist_missing"] = 0.0 if best is not None else 1.0
            rec["in_pocket"] = None if best is None else (1.0 if best <= radius else 0.0)
            rec["pocket_missing"] = 0.0 if best is not None else 1.0
            rec["lig_source_cocrystal"] = 1.0 if best is not None else 0.0
            rec["lig_source_af"] = 0.0
        out[pos] = rec
    return out


def af_ligand_distance(
    ca_xyz: dict[int, tuple[float, float, float]],
    pos: int,
    *,
    ligand_centers: list[dict[str, Any]] | None = None,
    ligand_positions: Iterable[int] | None = None,
    radius: float = POCKET_RADIUS,
) -> dict[str, float | None]:
    rec = empty_struct_dist()
    xyz = ca_xyz.get(int(pos))
    if xyz is None:
        return rec
    mx, my, mz = xyz
    best = None
    source_af = False
    in_pocket = None
    for center in ligand_centers or []:
        cx, cy, cz = center.get("x"), center.get("y"), center.get("z")
        if cx is None or cy is None or cz is None:
            continue
        d = math.sqrt((mx - float(cx)) ** 2 + (my - float(cy)) ** 2 + (mz - float(cz)) ** 2)
        if best is None or d < best:
            best = d
            source_af = True
    contact = {int(p) for p in (ligand_positions or [])}
    if in_pocket is None and contact:
        in_pocket = 1.0 if int(pos) in contact else 0.0
    if best is None and contact:
        for other in contact:
            oxyz = ca_xyz.get(int(other))
            if oxyz is None:
                continue
            d = math.sqrt((mx - oxyz[0]) ** 2 + (my - oxyz[1]) ** 2 + (mz - oxyz[2]) ** 2)
            if best is None or d < best:
                best = d
                source_af = True
        if in_pocket is None and best is not None:
            in_pocket = 1.0 if best <= radius else 0.0
    if best is None and in_pocket is None:
        return rec
    rec["lig_min_dist"] = None if best is None else float(best)
    rec["lig_dist_missing"] = 0.0 if best is not None else 1.0
    rec["in_pocket"] = in_pocket if in_pocket is not None else (None if best is None else (1.0 if best <= radius else 0.0))
    rec["pocket_missing"] = 0.0 if rec["in_pocket"] is not None else 1.0
    rec["lig_source_cocrystal"] = 0.0
    rec["lig_source_af"] = 1.0 if source_af else 0.0
    return rec


def prefer_struct(cocrystal: dict[str, float | None] | None, af: dict[str, float | None] | None) -> dict[str, float | None]:
    crystal = cocrystal or empty_struct_dist()
    fallback = af or empty_struct_dist()
    if crystal.get("lig_dist_missing") == 0.0:
        return dict(crystal)
    if crystal.get("pocket_missing") == 0.0 and fallback.get("lig_dist_missing") != 0.0:
        out = dict(fallback)
        out["in_pocket"] = crystal.get("in_pocket")
        out["pocket_missing"] = crystal.get("pocket_missing")
        return out
    if fallback.get("lig_dist_missing") == 0.0 or fallback.get("pocket_missing") == 0.0:
        return dict(fallback)
    return dict(crystal)


def rdkit_descriptors(smiles: str | None) -> dict[str, float | None]:
    empty = {k: None for k in RDKIT_FEATURES}
    empty["rdkit_missing"] = 1.0
    text = (smiles or "").strip()
    if not text:
        return empty
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, Lipinski
    except ImportError:
        return empty
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        return empty
    return {
        "rdkit_mw": float(Descriptors.MolWt(mol)),
        "rdkit_logp": float(Descriptors.MolLogP(mol)),
        "rdkit_hbd": float(Lipinski.NumHDonors(mol)),
        "rdkit_hba": float(Lipinski.NumHAcceptors(mol)),
        "rdkit_missing": 0.0,
    }


def _mul(a: Any, b: Any) -> float | None:
    fa, fb = _finite(a), _finite(b)
    if fa is None or fb is None:
        return None
    return fa * fb


def interaction_features(row: dict[str, Any]) -> dict[str, float | None]:
    vol = None if _finite(row.get("delta_volume")) is None else abs(float(row["delta_volume"]))
    mw = row.get("rdkit_mw")
    if mw is None:
        mw = row.get("mw_freebase")
    alogp = row.get("rdkit_logp")
    if alogp is None:
        alogp = row.get("alogp")
    hbd = row.get("rdkit_hbd")
    if hbd is None:
        hbd = row.get("hbd")
    hba = row.get("rdkit_hba")
    if hba is None:
        hba = row.get("hba")
    return {
        "vol_x_alogp": _mul(vol, alogp),
        "vol_x_mw": _mul(vol, mw),
        "hydro_x_alogp": _mul(row.get("delta_hydro"), alogp),
        "charge_x_hba": _mul(row.get("delta_charge"), hba),
        "vol_x_hbd": _mul(vol, hbd),
        "blosum_x_qed": _mul(row.get("blosum62"), row.get("qed_weighted")),
    }


def _zscores(values: list[float | None]) -> list[float | None]:
    finite = [v for v in values if v is not None]
    if len(finite) < 2:
        return [None for _ in values]
    mean = sum(finite) / len(finite)
    var = sum((v - mean) ** 2 for v in finite) / (len(finite) - 1)
    sd = math.sqrt(var)
    if sd == 0.0:
        return [None for _ in values]
    return [None if v is None else (v - mean) / sd for v in values]


def attach_protein_ranks(rows: list[dict[str, Any]], *, group_key: str = "accession") -> None:
    by_group: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_group[str(row.get(group_key) or "")].append(i)
    for key in RANK_FEATURES:
        src = key[: -len("_z")]
        for _g, idxs in by_group.items():
            zs = _zscores([_finite(rows[i].get(src)) for i in idxs])
            for i, z in zip(idxs, zs):
                rows[i][key] = z


def posfrac_bin(value: Any, n_bins: int = POSFRAC_BINS) -> int | None:
    frac = _finite(value)
    if frac is None:
        return None
    idx = int(math.floor(frac * n_bins))
    if idx < 0:
        idx = 0
    if idx >= n_bins:
        idx = n_bins - 1
    return idx


def hotspot_tables(train_rows: Iterable[dict[str, Any]], *, min_n: int = HOTSPOT_MIN_N) -> dict[str, dict[Any, float]]:
    aa_ys: dict[tuple[str, str], list[int]] = defaultdict(list)
    frac_ys: dict[int, list[int]] = defaultdict(list)
    for row in train_rows:
        y = row.get("y")
        if y is None:
            continue
        wt, mut = row.get("first_wt"), row.get("first_mut")
        if isinstance(wt, str) and isinstance(mut, str) and wt and mut:
            aa_ys[(wt, mut)].append(int(y))
        b = posfrac_bin(row.get("pos_frac"))
        if b is not None:
            frac_ys[b].append(int(y))
    return {
        "aa": {k: sum(v) / len(v) for k, v in aa_ys.items() if len(v) >= min_n},
        "frac": {k: sum(v) / len(v) for k, v in frac_ys.items() if len(v) >= min_n},
    }


def apply_hotspot(rows: list[dict[str, Any]], tables: dict[str, dict[Any, float]]) -> None:
    aa_tab = tables.get("aa") or {}
    frac_tab = tables.get("frac") or {}
    for row in rows:
        wt, mut = row.get("first_wt"), row.get("first_mut")
        rate = aa_tab.get((wt, mut)) if isinstance(wt, str) and isinstance(mut, str) else None
        row["hotspot_aa_rate"] = None if rate is None else float(rate)
        row["hotspot_aa_missing"] = 1.0 if rate is None else 0.0
        b = posfrac_bin(row.get("pos_frac"))
        frac_rate = None if b is None else frac_tab.get(b)
        row["hotspot_posfrac_rate"] = None if frac_rate is None else float(frac_rate)
        row["hotspot_posfrac_missing"] = 1.0 if frac_rate is None else 0.0


def attach_compound_side(rows: list[dict[str, Any]]) -> bool:
    used_rdkit = False
    for row in rows:
        rec = rdkit_descriptors(row.get("canonical_smiles"))
        if rec["rdkit_missing"] == 0.0:
            used_rdkit = True
        row.update(rec)
        row.update(interaction_features(row))
    return used_rdkit


def attach_struct_lookup(rows: list[dict[str, Any]], by_acc_pos: dict[str, dict[int, dict[str, float | None]]]) -> None:
    for row in rows:
        acc = str(row.get("accession") or "")
        pos = row.get("first_pos")
        rec = empty_struct_dist()
        if pos is not None:
            rec = dict((by_acc_pos.get(acc) or {}).get(int(pos)) or empty_struct_dist())
        for key in STRUCT_DIST_FEATURES:
            row[key] = rec.get(key)


def cols_for(*, struct: bool = False, rdkit: bool = False, interact: bool = False, rank: bool = False, hotspot: bool = False) -> list[str]:
    cols = list(SMALL_MUT)
    cols.append("n_subs")
    if struct:
        cols.extend(STRUCT_DIST_FEATURES)
    cols.extend(PHYSCHEM)
    if rdkit:
        cols.extend(RDKIT_FEATURES)
    if interact:
        cols.extend(INTERACT_FEATURES)
    if rank:
        cols.extend(RANK_FEATURES)
    if hotspot:
        cols.extend(HOTSPOT_FEATURES)
    return cols


def assert_no_banned(cols: Iterable[str]) -> None:
    for col in cols:
        low = col.lower()
        for bad in BANNED_SUBSTRINGS:
            if bad in low:
                raise ValueError(f"banned feature {col}")


def af_cif_path(accession: str, *, slices: Path, raw: Path) -> Path | None:
    candidates = [
        slices / "af_models" / f"AF-{accession}-F1-model_v6.cif.gz",
        slices / "af_models" / f"AF-{accession}-F1-model_v4.cif.gz",
        raw / "alphafold" / f"AF-{accession}-F1-model_v6.cif",
        raw / "alphafold" / f"AF-{accession}-F1-model_v4.cif",
    ]
    for path in candidates:
        if path.exists() and path.stat().st_size > 0:
            return path
    return None


def local_cif_path(pdb_id: str, raw_pdb: Path) -> Path | None:
    key = str(pdb_id).lower()
    updated = raw_pdb / f"{key}_updated.cif"
    plain = raw_pdb / f"{key}.cif"
    if updated.exists() and updated.stat().st_size > 0:
        return updated
    if plain.exists() and plain.stat().st_size > 0:
        return plain
    return None


def feature_table() -> list[str]:
    return list(MUT_FEATURES)
