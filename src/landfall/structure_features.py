"""Structure and sequence features for L1/L2. Numbers come from parsed coordinates, not guesses."""

from __future__ import annotations

import gzip
import math
from pathlib import Path
from typing import Any, Iterable

from landfall.genetic_code import PDB_COMP_TO_1
from landfall.mmcif import iter_loops

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_INDEX = {a: i for i, a in enumerate(AA)}

# BLOSUM62, order = AA. Source: Henikoff & Henikoff 1992; standard integer matrix.
_BLOSUM62_ROWS = [
    [4, 0, -2, -1, -2, 0, -2, -1, -1, -1, -1, -2, -1, -1, -1, 1, 0, 0, -3, -2],
    [0, 9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2],
    [-2, -3, 6, 2, -3, -1, -1, -3, -1, -4, -3, 1, -1, 0, -2, 0, -1, -3, -4, -3],
    [-1, -4, 2, 5, -3, -2, 0, -3, 1, -3, -2, 0, -1, 2, 0, 0, -1, -2, -3, -2],
    [-2, -2, -3, -3, 6, -3, -1, 0, -3, 0, 0, -3, -4, -3, -3, -2, -2, -1, 1, 3],
    [0, -3, -1, -2, -3, 6, -2, -4, -2, -4, -3, 0, -2, -2, -2, 0, -2, -3, -2, -3],
    [-2, -3, -1, 0, -1, -2, 8, -3, -1, -3, -2, 1, -2, 0, 0, -1, -2, -3, -2, 2],
    [-1, -1, -3, -3, 0, -4, -3, 4, -3, 2, 1, -3, -3, -3, -3, -2, -1, 3, -3, -1],
    [-1, -3, -1, 1, -3, -2, -1, -3, 5, -2, -1, 0, -1, 1, 2, 0, -1, -2, -3, -2],
    [-1, -1, -4, -3, 0, -4, -3, 2, -2, 4, 2, -3, -3, -2, -2, -2, -1, 1, -2, -1],
    [-1, -1, -3, -2, 0, -3, -2, 1, -1, 2, 5, -2, -2, 0, -1, -1, -1, 1, -1, -1],
    [-2, -3, 1, 0, -3, 0, 1, -3, 0, -3, -2, 6, -2, 0, 0, 1, 0, -3, -4, -2],
    [-1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2, 7, -1, -2, -1, -1, -2, -4, -3],
    [-1, -3, 0, 2, -3, -2, 0, -3, 1, -2, 0, 0, -1, 5, 1, 0, -1, -2, -2, -1],
    [-1, -3, -2, 0, -3, -2, 0, -3, 2, -2, -1, 0, -2, 1, 5, -1, -1, -3, -3, -2],
    [1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2],
    [0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1, 0, -1, -1, -1, 1, 5, 0, -2, -2],
    [0, -1, -3, -2, -1, -3, -3, 3, -2, 1, 1, -3, -2, -2, -3, -2, 0, 4, -3, -1],
    [-3, -2, -4, -3, 1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11, 2],
    [-2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7],
]
BLOSUM62 = {(AA[i], AA[j]): _BLOSUM62_ROWS[i][j] for i in range(20) for j in range(20)}

# Kyte–Doolittle hydrophobicity, residue volume (Å^3), charge.
HYDRO = {
    "A": 1.8, "C": 2.5, "D": -3.5, "E": -3.5, "F": 2.8, "G": -0.4, "H": -3.2, "I": 4.5,
    "K": -3.9, "L": 3.8, "M": 1.9, "N": -3.5, "P": -1.6, "Q": -3.5, "R": -4.5, "S": -0.8,
    "T": -0.7, "V": 4.2, "W": -0.9, "Y": -1.3,
}
VOLUME = {
    "A": 88.6, "C": 108.5, "D": 111.1, "E": 138.4, "F": 189.9, "G": 60.1, "H": 153.2, "I": 166.7,
    "K": 168.6, "L": 166.7, "M": 162.9, "N": 114.1, "P": 112.7, "Q": 143.8, "R": 173.4, "S": 89.0,
    "T": 116.1, "V": 140.0, "W": 227.8, "Y": 193.6,
}
CHARGE = {a: 0.0 for a in AA}
CHARGE.update({"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.5})
POLAR = set("NQSTYHKRDE")
N_RBF = 8
RBF_DMAX = 12.0
MAX_GEOMETRY_LEN = 4000


def one_hot_aa(aa: str) -> list[float]:
    vec = [0.0] * 20
    idx = AA_INDEX.get((aa or "X").upper())
    if idx is not None:
        vec[idx] = 1.0
    return vec


def substitution_features(wt: str, mut: str) -> dict[str, float]:
    wt = (wt or "X").upper()
    mut = (mut or "X").upper()
    return {
        "blosum62": float(BLOSUM62.get((wt, mut), -4)),
        "delta_hydro": HYDRO.get(mut, 0.0) - HYDRO.get(wt, 0.0),
        "delta_volume": VOLUME.get(mut, 0.0) - VOLUME.get(wt, 0.0),
        "delta_charge": CHARGE.get(mut, 0.0) - CHARGE.get(wt, 0.0),
    }


def _open_text(path: Path):
    name = path.name.lower()
    if name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def read_ca_trace(path: Path, *, keep_heavy: bool = False) -> list[dict[str, Any]]:
    """CA atoms with pLDDT from B_iso when present (AlphaFold). Also keeps N/C/CB if present."""
    text = _open_text(path).read()
    by_key: dict[tuple[str, int], dict[str, Any]] = {}
    for tags, rows in iter_loops(text):
        if not any(t.endswith(".group_PDB") for t in tags):
            continue
        idx = {t.split(".", 1)[-1]: n for n, t in enumerate(tags)}
        if "Cartn_x" not in idx:
            continue
        for row in rows:
            if len(row) < len(tags):
                continue
            if row[idx["group_PDB"]] != "ATOM":
                continue
            atom_id = row[idx["label_atom_id"]].strip()
            elem = row[idx["type_symbol"]].strip() if "type_symbol" in idx else ""
            if keep_heavy:
                if (elem or "").upper() == "H":
                    continue
                if not elem and atom_id[:1].upper() == "H":
                    continue
            elif atom_id not in {"CA", "N", "C", "CB"}:
                continue
            model = row[idx["pdbx_PDB_model_num"]] if "pdbx_PDB_model_num" in idx else "1"
            if model not in {"1", ".", "?"}:
                continue
            try:
                x, y, z = float(row[idx["Cartn_x"]]), float(row[idx["Cartn_y"]]), float(row[idx["Cartn_z"]])
            except ValueError:
                continue
            seq = None
            if "label_seq_id" in idx:
                try:
                    seq = int(row[idx["label_seq_id"]])
                except ValueError:
                    seq = None
            if seq is None:
                continue
            b_iso = None
            if "B_iso_or_equiv" in idx:
                try:
                    b_iso = float(row[idx["B_iso_or_equiv"]])
                except ValueError:
                    b_iso = None
            chain = row[idx["label_asym_id"]] if "label_asym_id" in idx else "A"
            rec = by_key.setdefault(
                (chain, seq),
                {
                    "pos": seq,
                    "aa": PDB_COMP_TO_1.get(row[idx["label_comp_id"]], "X"),
                    "comp": row[idx["label_comp_id"]],
                    "chain": chain,
                    "plddt": b_iso,
                },
            )
            rec[atom_id.lower()] = (x, y, z)
            if keep_heavy:
                rec.setdefault("heavy", []).append({"atom_id": atom_id, "element": elem or None, "x": x, "y": y, "z": z})
            if atom_id == "CA":
                rec["x"], rec["y"], rec["z"] = x, y, z
                if b_iso is not None:
                    rec["plddt"] = b_iso
    traces = [t for t in by_key.values() if "x" in t]
    traces.sort(key=lambda t: (t.get("chain") or "", t["pos"]))
    for atom in traces:
        ca = (atom["x"], atom["y"], atom["z"])
        cb = atom.get("cb")
        if cb is None:
            atom["cb_dx"] = atom["cb_dy"] = atom["cb_dz"] = 0.0
            continue
        dx, dy, dz = cb[0] - ca[0], cb[1] - ca[1], cb[2] - ca[2]
        n = math.sqrt(dx * dx + dy * dy + dz * dz) or 1.0
        atom["cb_dx"], atom["cb_dy"], atom["cb_dz"] = dx / n, dy / n, dz / n
    return traces


def sequence_from_trace(trace: list[dict[str, Any]]) -> str:
    if not trace:
        return ""
    length = max(int(t["pos"]) for t in trace)
    chars = ["X"] * length
    for t in trace:
        pos = int(t["pos"])
        if 1 <= pos <= length:
            chars[pos - 1] = t["aa"]
    return "".join(chars)


def _dist(a: dict[str, Any], b: dict[str, Any]) -> float:
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)


def add_geometry(trace: list[dict[str, Any]], *, radius: float = 8.0) -> list[dict[str, Any]]:
    by_pos = {int(t["pos"]): t for t in trace}
    positions = sorted(by_pos)
    for pos in positions:
        atom = by_pos[pos]
        n = 0
        for other in positions:
            if other == pos:
                continue
            if _dist(atom, by_pos[other]) <= radius:
                n += 1
        atom["n_ca_8a"] = n
        atom["burial"] = n / 24.0 if n else 0.0
        d2 = None
        if pos + 2 in by_pos:
            d2 = _dist(atom, by_pos[pos + 2])
        if d2 is not None and 5.0 <= d2 <= 6.2:
            ss = "H"
        elif atom["burial"] >= 0.55:
            ss = "E"
        else:
            ss = "C"
        atom["ss"] = ss
        atom["ss_H"] = 1.0 if ss == "H" else 0.0
        atom["ss_E"] = 1.0 if ss == "E" else 0.0
        atom["ss_C"] = 1.0 if ss == "C" else 0.0
    return add_cleft_features(trace)


def add_cleft_features(trace: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Cleft / exposure geometry from CA coordinates. No ligand coordinates."""
    if not trace:
        return trace
    cx = sum(a["x"] for a in trace) / len(trace)
    cy = sum(a["y"] for a in trace) / len(trace)
    cz = sum(a["z"] for a in trace) / len(trace)
    for atom in trace:
        dx, dy, dz = atom["x"] - cx, atom["y"] - cy, atom["z"] - cz
        dist_c = math.sqrt(dx * dx + dy * dy + dz * dz)
        n6 = n10 = n14 = n_in = n_nb = 0
        for other in trace:
            if other is atom:
                continue
            d = _dist(atom, other)
            if d <= 6.0:
                n6 += 1
            if d <= 10.0:
                n10 += 1
            if d <= 14.0:
                n14 += 1
            if 0.0 < d <= 10.0:
                n_nb += 1
                ox, oy, oz = other["x"] - atom["x"], other["y"] - atom["y"], other["z"] - atom["z"]
                if ox * dx + oy * dy + oz * dz < 0:
                    n_in += 1
        aa = (atom.get("aa") or "X").upper()
        exposure = 1.0 - min(n10 / 30.0, 1.0)
        atom["dist_centroid"] = dist_c
        atom["n_ca_6"] = n6
        atom["n_ca_10"] = n10
        atom["n_ca_14"] = n14
        atom["exposure"] = exposure
        atom["convexity"] = (n_in / n_nb) if n_nb else 0.5
        atom["hydro"] = HYDRO.get(aa, 0.0)
        atom["charge"] = CHARGE.get(aa, 0.0)
        atom["cleft"] = float(n10) / 20.0 * exposure
        atom["aa_idx"] = float(AA_INDEX.get(aa, -1))
        atom["sasa_proxy"] = exposure
        atom["plddt_low"] = 1.0 if (atom.get("plddt") is not None and float(atom["plddt"]) < 70.0) else 0.0
    zscore_atoms(
        trace,
        [
            "plddt",
            "burial",
            "exposure",
            "cleft",
            "dist_centroid",
            "n_ca_6",
            "n_ca_10",
            "n_ca_14",
            "hydro",
            "convexity",
        ],
    )
    return add_context_features(trace)


def add_context_features(trace: list[dict[str, Any]], *, window: int = 3, radius: float = 10.0) -> list[dict[str, Any]]:
    """Sequence window ±k and 3D neighbourhood charge/polarity. Ligand-free."""
    by_pos = {int(t["pos"]): t for t in trace}
    for atom in trace:
        pos = int(atom["pos"])
        ss = atom.get("ss")
        prev_ss = by_pos.get(pos - 1, {}).get("ss")
        next_ss = by_pos.get(pos + 1, {}).get("ss")
        atom["ss_boundary"] = 1.0 if (prev_ss and prev_ss != ss) or (next_ss and next_ss != ss) else 0.0
        plddts, burials, hydros = [], [], []
        for off in range(-window, window + 1):
            other = by_pos.get(pos + off)
            if other is None:
                continue
            if other.get("plddt") is not None:
                plddts.append(float(other["plddt"]))
            if other.get("burial") is not None:
                burials.append(float(other["burial"]))
            if other.get("hydro") is not None:
                hydros.append(float(other["hydro"]))
        atom["win_plddt"] = (sum(plddts) / len(plddts)) if plddts else atom.get("plddt")
        atom["win_burial"] = (sum(burials) / len(burials)) if burials else atom.get("burial")
        atom["win_hydro"] = (sum(hydros) / len(hydros)) if hydros else atom.get("hydro")
        clefts = []
        for off in range(-window, window + 1):
            other = by_pos.get(pos + off)
            if other is not None and other.get("cleft") is not None:
                clefts.append(float(other["cleft"]))
        atom["win_cleft"] = (sum(clefts) / len(clefts)) if clefts else atom.get("cleft")
        n_nb = 0
        charge_sum = 0.0
        n_polar = 0
        for other in trace:
            if other is atom:
                continue
            if _dist(atom, other) > radius:
                continue
            n_nb += 1
            aa = (other.get("aa") or "X").upper()
            charge_sum += CHARGE.get(aa, 0.0)
            if aa in POLAR:
                n_polar += 1
        atom["nb_n"] = float(n_nb)
        atom["nb_charge"] = charge_sum
        atom["nb_polar"] = (n_polar / n_nb) if n_nb else 0.0
        if atom.get("cons") is None:
            atom["cons"] = None
            atom["cons_missing"] = 1.0
        else:
            atom["cons_missing"] = 0.0
    zscore_atoms(trace, ["win_plddt", "win_burial", "win_hydro", "win_cleft", "nb_charge", "nb_polar"])
    return trace


def attach_conservation(trace: list[dict[str, Any]], cons: list[float | None] | None, wt_freq: list[float | None] | None) -> list[dict[str, Any]]:
    for atom in trace:
        idx = int(atom["pos"]) - 1
        c = cons[idx] if cons and 0 <= idx < len(cons) else None
        f = wt_freq[idx] if wt_freq and 0 <= idx < len(wt_freq) else None
        atom["cons"] = c
        atom["wt_freq"] = f
        atom["cons_missing"] = 1.0 if c is None else 0.0
    zscore_atoms(trace, ["cons", "wt_freq"])
    return trace


def zscore_atoms(trace: list[dict[str, Any]], keys: list[str]) -> list[dict[str, Any]]:
    """Per-protein z-scores so models cannot latch onto a protein's global pLDDT/size."""
    if not trace:
        return trace
    for key in keys:
        vals = [float(a[key]) for a in trace if a.get(key) is not None]
        if len(vals) < 2:
            for atom in trace:
                atom[f"{key}_z"] = 0.0
            continue
        mu = sum(vals) / len(vals)
        var = sum((v - mu) ** 2 for v in vals) / len(vals)
        sd = math.sqrt(var) or 1.0
        for atom in trace:
            raw = atom.get(key)
            atom[f"{key}_z"] = 0.0 if raw is None else (float(raw) - mu) / sd
    return trace


L2_TABLE_FEATURES = [
    "plddt_z",
    "burial_z",
    "exposure_z",
    "cleft_z",
    "dist_centroid_z",
    "n_ca_10_z",
    "hydro_z",
    "convexity_z",
    "ss_H",
    "ss_E",
    "ss_C",
    "charge",
    "ss_boundary",
    "plddt_low",
    "sasa_proxy",
    "win_plddt_z",
    "win_burial_z",
    "win_hydro_z",
    "win_cleft_z",
    "nb_charge_z",
    "nb_polar_z",
    "cb_dx",
    "cb_dy",
    "cb_dz",
    "cons",
    "cons_missing",
    "wt_freq",
    "sasa_z",
    "ligsite_z",
    "hemisphere_z",
    "pocketness_z",
    "win_ligsite_z",
    "sasa_missing",
]

L2_NEIGHBOR_FEATURES = [
    "nb8_sasa_z",
    "nb8_ligsite_max_z",
    "nb8_hydro_z",
    "nb8_arom_z",
    "nb8_n_z",
]


def l2_table_row(atom: dict[str, Any]) -> dict[str, float | None]:
    return {name: atom.get(name) for name in L2_TABLE_FEATURES}


def l2_neighbor_row(atom: dict[str, Any]) -> dict[str, float | None]:
    return {name: atom.get(name) for name in L2_NEIGHBOR_FEATURES}


def l2_node_vec(atom: dict[str, Any]) -> list[float]:
    return [
        *one_hot_aa(atom.get("aa") or "X"),
        float(atom.get("plddt_z") or 0.0),
        float(atom.get("burial_z") or 0.0),
        float(atom.get("exposure_z") or 0.0),
        float(atom.get("cleft_z") or 0.0),
        float(atom.get("dist_centroid_z") or 0.0),
        float(atom.get("n_ca_10_z") or 0.0),
        float(atom.get("convexity_z") or 0.0),
        float(atom.get("hydro_z") or 0.0),
        float(atom.get("charge") or 0.0),
        float(atom.get("ss_H") or 0.0),
        float(atom.get("ss_E") or 0.0),
        float(atom.get("ss_C") or 0.0),
        float(atom.get("ss_boundary") or 0.0),
        float(atom.get("plddt_low") or 0.0),
        float(atom.get("sasa_proxy") or 0.0),
        float(atom.get("win_cleft_z") or 0.0),
        float(atom.get("nb_charge_z") or 0.0),
        float(atom.get("nb_polar_z") or 0.0),
        float(atom.get("cb_dx") or 0.0),
        float(atom.get("cb_dy") or 0.0),
        float(atom.get("cb_dz") or 0.0),
        float(atom.get("cons") or 0.0),
        float(atom.get("cons_missing") if atom.get("cons_missing") is not None else 1.0),
        float(atom.get("wt_freq") or 0.0),
        float(atom.get("sasa_z") or 0.0),
        float(atom.get("ligsite_z") or 0.0),
        float(atom.get("hemisphere_z") or 0.0),
        float(atom.get("pocketness_z") or 0.0),
        float(atom.get("win_ligsite_z") or 0.0),
        float(atom.get("sasa_missing") if atom.get("sasa_missing") is not None else 1.0),
    ]


def node_features(atom: dict[str, Any], *, in_pocket: float, lig_dist: float | None) -> list[float]:
    plddt = atom.get("plddt")
    plddt_n = 0.0 if plddt is None else float(plddt) / 100.0
    lig = 12.0 if lig_dist is None else float(lig_dist)
    return [
        *one_hot_aa(atom.get("aa") or "X"),
        plddt_n,
        float(atom.get("burial") or 0.0),
        float(in_pocket),
        min(lig, 20.0) / 20.0,
        float(atom.get("ss_H") or 0.0),
        float(atom.get("ss_E") or 0.0),
        float(atom.get("ss_C") or 0.0),
        float(atom.get("ss_boundary") or 0.0),
        float(atom.get("plddt_low") or 0.0),
        float(atom.get("exposure") or 0.0),
        float(atom.get("cleft") or 0.0),
        float(atom.get("convexity") or 0.0),
        float(atom.get("win_plddt") or 0.0) / 100.0,
        float(atom.get("win_burial") or 0.0),
        float(atom.get("win_hydro") or 0.0) / 5.0,
        float(atom.get("nb_charge") or 0.0) / 8.0,
        float(atom.get("nb_polar") or 0.0),
        float(atom.get("cb_dx") or 0.0),
        float(atom.get("cb_dy") or 0.0),
        float(atom.get("cb_dz") or 0.0),
        float(atom.get("cons") or 0.0),
        float(atom.get("cons_missing") if atom.get("cons_missing") is not None else 1.0),
    ]


def neighborhood(
    trace: list[dict[str, Any]],
    center_pos: int,
    *,
    radius: float = 10.0,
    min_neighbors: int = 12,
) -> tuple[list[dict[str, Any]], int] | None:
    by_pos = {int(t["pos"]): t for t in trace}
    center = by_pos.get(center_pos)
    if center is None:
        return None
    scored = []
    for atom in trace:
        d = _dist(center, atom)
        scored.append((d, atom))
    scored.sort(key=lambda x: x[0])
    picked = [atom for d, atom in scored if d <= radius]
    if len(picked) < min_neighbors:
        picked = [atom for _, atom in scored[:min_neighbors]]
    if center not in picked:
        picked.append(center)
    picked = sorted(picked, key=lambda a: int(a["pos"]))
    center_idx = next(i for i, a in enumerate(picked) if int(a["pos"]) == center_pos)
    return picked, center_idx


def rbf_expand(distance: float, n_rbf: int = N_RBF, dmax: float = RBF_DMAX) -> list[float]:
    if n_rbf <= 0:
        return []
    step = dmax / max(n_rbf - 1, 1)
    gamma = 1.0 / max(step * step, 1e-6)
    return [math.exp(-gamma * (distance - i * step) ** 2) for i in range(n_rbf)]


def edge_vector(a: dict[str, Any], b: dict[str, Any], distance: float) -> list[float]:
    n = distance or 1.0
    dx = (b["x"] - a["x"]) / n
    dy = (b["y"] - a["y"]) / n
    dz = (b["z"] - a["z"]) / n
    return [distance / 10.0, *rbf_expand(distance), dx, dy, dz]


def knn_edges(atoms: list[dict[str, Any]], k: int = 8) -> tuple[list[tuple[int, int]], list[list[float]]]:
    edges: list[tuple[int, int]] = []
    dist: list[list[float]] = []
    for i, a in enumerate(atoms):
        scored = []
        for j, b in enumerate(atoms):
            if i == j:
                continue
            scored.append((_dist(a, b), j))
        scored.sort()
        for d, j in scored[:k]:
            edges.append((i, j))
            dist.append(edge_vector(a, atoms[j], d))
    return edges, dist


def radius_edges(atoms: list[dict[str, Any]], radius: float = 10.0) -> tuple[list[tuple[int, int]], list[list[float]]]:
    edges: list[tuple[int, int]] = []
    dist: list[list[float]] = []
    for i, a in enumerate(atoms):
        for j in range(i + 1, len(atoms)):
            d = _dist(a, atoms[j])
            if d <= radius:
                vec_ij = edge_vector(a, atoms[j], d)
                vec_ji = edge_vector(atoms[j], a, d)
                edges.append((i, j))
                edges.append((j, i))
                dist.append(vec_ij)
                dist.append(vec_ji)
    if not edges:
        return knn_edges(atoms, k=min(8, max(1, len(atoms) - 1)))
    return edges, dist


def kabsch(p: list[list[float]], q: list[list[float]]) -> tuple[list[list[float]], list[float]] | None:
    """Rotate/translate P onto Q. Returns (R 3x3, t) or None."""
    if len(p) < 8 or len(p) != len(q):
        return None
    n = len(p)
    pc = [sum(row[i] for row in p) / n for i in range(3)]
    qc = [sum(row[i] for row in q) / n for i in range(3)]
    p0 = [[row[i] - pc[i] for i in range(3)] for row in p]
    q0 = [[row[i] - qc[i] for i in range(3)] for row in q]
    h = [[0.0] * 3 for _ in range(3)]
    for a, b in zip(p0, q0):
        for i in range(3):
            for j in range(3):
                h[i][j] += a[i] * b[j]
    try:
        import numpy as np

        u, _s, vt = np.linalg.svd(np.asarray(h, dtype=float))
        r = vt.T @ u.T
        if np.linalg.det(r) < 0:
            vt[-1] *= -1
            r = vt.T @ u.T
        t = np.asarray(qc) - r @ np.asarray(pc)
        return r.tolist(), t.tolist()
    except Exception:  # noqa: BLE001
        return None


def apply_rt(xyz: tuple[float, float, float] | list[float], rot: list[list[float]], trans: list[float]) -> dict[str, float]:
    x = rot[0][0] * xyz[0] + rot[0][1] * xyz[1] + rot[0][2] * xyz[2] + trans[0]
    y = rot[1][0] * xyz[0] + rot[1][1] * xyz[1] + rot[1][2] * xyz[2] + trans[1]
    z = rot[2][0] * xyz[0] + rot[2][1] * xyz[1] + rot[2][2] * xyz[2] + trans[2]
    return {"x": float(x), "y": float(y), "z": float(z)}


def kmer_set(seq: str, k: int = 4) -> set[str]:
    seq = (seq or "").replace("X", "").replace("*", "")
    if len(seq) < k:
        return {seq} if seq else set()
    return {seq[i : i + k] for i in range(len(seq) - k + 1)}


def min_containment(a: set[str], b: set[str]) -> float:
    if not a or not b:
        return 0.0
    return len(a & b) / min(len(a), len(b))


def cluster_sequences(seqs: dict[str, str], *, k: int = 4, threshold: float = 0.12) -> dict[str, str]:
    """Connected components on 4-mer min-containment. Returns id -> cluster_id."""
    ids = sorted(seqs)
    kmers = {i: kmer_set(seqs[i], k) for i in ids}
    parent = {i: i for i in ids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(ids):
        for b in ids[i + 1 :]:
            if min_containment(kmers[a], kmers[b]) >= threshold:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[rb] = ra
    out: dict[str, str] = {}
    members: dict[str, list[str]] = {}
    for i in ids:
        members.setdefault(find(i), []).append(i)
    for cid, group in enumerate(sorted(members.values(), key=lambda g: (-len(g), g[0])), start=1):
        name = f"c{cid:02d}"
        for i in group:
            out[i] = name
    return out


def split_clusters(cluster_of: dict[str, str], *, test_fraction: float, seed: int) -> dict[str, str]:
    """Assign whole clusters to train/test. Values are 'train' or 'test' per sequence id."""
    import random

    rng = random.Random(seed)
    clusters = sorted(set(cluster_of.values()))
    rng.shuffle(clusters)
    n_test = max(1, int(round(len(clusters) * test_fraction))) if len(clusters) > 1 else 0
    if n_test >= len(clusters):
        n_test = len(clusters) - 1
    test = set(clusters[:n_test])
    return {sid: ("test" if cluster_of[sid] in test else "train") for sid in cluster_of}


def disjoint_split(rows: Iterable[dict[str, Any]], key: str = "uniprot") -> bool:
    groups: dict[str, set[str]] = {"train": set(), "test": set()}
    for row in rows:
        split = row.get("split")
        if split in groups:
            groups[split].add(str(row.get(key)))
    return groups["train"].isdisjoint(groups["test"])
