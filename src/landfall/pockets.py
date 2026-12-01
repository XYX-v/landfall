"""Experimental pockets: polymer residues within 5 Å of a ligand. No invented ligands."""

from __future__ import annotations

import math
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from landfall.mmcif import Atom, read_atoms, read_nonpoly_names

IGNORE_COMP = {
    "HOH",
    "DOD",
    "WAT",
    "SO4",
    "SO3",
    "PO4",
    "GOL",
    "EDO",
    "PEG",
    "PGE",
    "PG4",
    "1PE",
    "DMS",
    "ACE",
    "ACT",
    "CL",
    "NA",
    "MG",
    "K",
    "CA",
    "NH2",
    "EOH",
    "IPA",
    "BME",
    "MPD",
    "MES",
    "TRS",
    "EPE",
    "NO3",
    "BR",
    "IOD",
}

COFACTOR_COMP = {"ZN", "MN", "FE", "CU", "CO", "NI", "NAD", "NAP", "FAD", "FMN", "HEM", "ATP", "ADP", "GTP", "GDP"}
RADIUS = 5.0


def _dist(a: Atom, b: Atom) -> float:
    return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)


MAX_DRUGLIKE_HEAVY = 120


def _acc_matches(raw: str | None, want: str | None) -> bool:
    if want is None or raw in {None, ".", "?"}:
        return True
    return raw == want or raw.startswith(f"{want}-")


def _grid_nearby(
    polymer: list[Atom], ligand_atoms: list[Atom]
) -> dict[tuple[str, int | None, int | None], dict[str, Any]]:
    """Residues with any polymer atom within RADIUS of any ligand atom."""
    cell = RADIUS
    grid: dict[tuple[int, int, int], list[Atom]] = defaultdict(list)
    for res in polymer:
        grid[(int(res.x // cell), int(res.y // cell), int(res.z // cell))].append(res)
    nearby: dict[tuple[str, int | None, int | None], dict[str, Any]] = {}
    for lig in ligand_atoms:
        ix, iy, iz = int(lig.x // cell), int(lig.y // cell), int(lig.z // cell)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for res in grid.get((ix + dx, iy + dy, iz + dz), ()):
                        d = _dist(lig, res)
                        if d > RADIUS:
                            continue
                        key = (res.asym, res.auth_seq, res.label_seq)
                        prev = nearby.get(key)
                        if prev is None or d < prev["min_dist"]:
                            nearby[key] = {
                                "chain": res.asym,
                                "auth_seq_id": res.auth_seq,
                                "label_seq_id": res.label_seq,
                                "comp": res.comp,
                                "uniprot_acc": res.sifts_acc,
                                "uniprot_pos": res.sifts_num,
                                "min_dist": round(d, 3),
                            }
    return nearby


def experimental_pockets(
    cif_path: Path,
    *,
    mutation_uniprot: int | None,
    uniprot_acc: str | None,
    max_residues: int | None = 80,
    druglike: bool = False,
    atoms: list[Atom] | None = None,
    load_names: bool = True,
) -> dict[str, Any]:
    from landfall.ligands import classify_comp, n_heavy_atoms

    atoms = atoms if atoms is not None else read_atoms(cif_path)
    names = read_nonpoly_names(cif_path) if load_names else {}
    polymer = [a for a in atoms if a.group == "ATOM"]
    if uniprot_acc:
        mapped = [
            a
            for a in polymer
            if a.sifts_acc and (a.sifts_acc == uniprot_acc or str(a.sifts_acc).startswith(f"{uniprot_acc}-"))
        ]
        if mapped:
            polymer = mapped
    het = [a for a in atoms if a.group == "HETATM"]
    if not druglike:
        het = [a for a in het if a.comp not in IGNORE_COMP]
    groups: dict[tuple[str, str], list[Atom]] = defaultdict(list)
    for atom in het:
        groups[(atom.comp, atom.asym)].append(atom)

    pockets = []
    for (comp, asym), ligand_atoms in sorted(groups.items()):
        n_heavy = n_heavy_atoms(ligand_atoms)
        if druglike:
            raw_kind = classify_comp(comp, n_heavy=n_heavy)
            if raw_kind in {"ignore", "sugar", "metal"}:
                continue
            if n_heavy > MAX_DRUGLIKE_HEAVY:
                continue
            kind = "cofactor" if raw_kind == "cofactor" else "ligand"
        else:
            kind = "cofactor" if comp in COFACTOR_COMP else "ligand"
        nearby = _grid_nearby(polymer, ligand_atoms)
        residues = sorted(nearby.values(), key=lambda r: (r["chain"], r["auth_seq_id"] or 0))
        if max_residues is not None:
            residues = residues[:max_residues]
        lig_center = {
            "x": round(sum(a.x for a in ligand_atoms) / len(ligand_atoms), 3),
            "y": round(sum(a.y for a in ligand_atoms) / len(ligand_atoms), 3),
            "z": round(sum(a.z for a in ligand_atoms) / len(ligand_atoms), 3),
        }
        mut = None
        if mutation_uniprot is not None:
            dists = [
                r["min_dist"]
                for r in residues
                if r.get("uniprot_pos") == mutation_uniprot and _acc_matches(r.get("uniprot_acc"), uniprot_acc)
            ]
            mut_atoms = [
                a
                for a in polymer
                if a.sifts_num == mutation_uniprot and _acc_matches(a.sifts_acc, uniprot_acc)
            ]
            lig_min = None
            if mut_atoms:
                lig_min = min(_dist(m, lig) for m in mut_atoms for lig in ligand_atoms)
            mut = {
                "uniprot_pos": mutation_uniprot,
                "in_pocket": bool(dists),
                "min_dist_to_ligand": None if lig_min is None else round(lig_min, 3),
            }
        pockets.append(
            {
                "source": "experimental",
                "comp_id": comp,
                "asym_id": asym,
                "kind": kind,
                "name": names.get(comp),
                "n_ligand_atoms": len(ligand_atoms),
                "n_heavy_atoms": n_heavy,
                "radius_angstrom": RADIUS,
                "n_residues": len(residues),
                "residues": residues if max_residues is None else residues[:max_residues],
                "center": lig_center,
                "mutation": mut,
            }
        )
    return {
        "cif_name": cif_path.name,
        "method": "polymer residues with any atom within 5 Å of a non-ignored HETATM group",
        "n_polymer_atoms": len(polymer),
        "n_ligand_groups": len(pockets),
        "note": None if pockets else "this mmCIF has no non-ignored HETATM ligand groups",
        "pockets": pockets,
    }


def _pdb_residues(text: str) -> tuple[list[dict[str, Any]], dict[str, float] | None]:
    seen: dict[tuple[str, int], dict[str, Any]] = {}
    xs: list[float] = []
    ys: list[float] = []
    zs: list[float] = []
    for line in text.splitlines():
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
            continue
        name = line[12:16].strip()
        chain = (line[21].strip() or "A")
        try:
            resi = int(line[22:26])
        except ValueError:
            continue
        comp = line[17:20].strip()
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        if name == "CA":
            xs.append(x)
            ys.append(y)
            zs.append(z)
        key = (chain, resi)
        if key not in seen:
            seen[key] = {"chain": chain, "uniprot_pos": resi, "comp": comp or None}
    residues = [seen[k] for k in sorted(seen)]
    center = None
    if xs:
        center = {"x": round(sum(xs) / len(xs), 3), "y": round(sum(ys) / len(ys), 3), "z": round(sum(zs) / len(zs), 3)}
    elif residues:
        center = None
    return residues, center


def parse_fpocket_info(text: str) -> dict[int, dict[str, float]]:
    """Map 1-based pocket index to score/volume from fpocket *_info.txt."""
    out: dict[int, dict[str, float]] = {}
    current: int | None = None
    for raw in text.splitlines():
        line = raw.strip()
        if line.lower().startswith("pocket") and ":" in line:
            num = "".join(ch for ch in line.split(":", 1)[0] if ch.isdigit())
            current = int(num) if num else None
            if current is not None:
                out.setdefault(current, {})
            continue
        if current is None or ":" not in line:
            continue
        key, val = line.split(":", 1)
        key_l = key.strip().lower()
        try:
            num = float(val.strip().split()[0])
        except (ValueError, IndexError):
            continue
        if key_l == "score":
            out[current]["score"] = num
        elif "druggability" in key_l:
            out[current]["druggability"] = num
        elif key_l == "volume":
            out[current]["volume"] = num
    return out


def parse_fpocket_dir(out_dir: Path) -> list[dict[str, Any]]:
    pockets_dir = out_dir / "pockets"
    if not pockets_dir.is_dir():
        nested = list(out_dir.glob("*_out/pockets"))
        pockets_dir = nested[0] if nested else pockets_dir
    info: dict[int, dict[str, float]] = {}
    info_files = list(out_dir.glob("*_info.txt")) + list(out_dir.glob("*/*_info.txt"))
    if info_files:
        info = parse_fpocket_info(info_files[0].read_text(encoding="utf-8", errors="replace"))
    rows: list[dict[str, Any]] = []
    atm_files = sorted(pockets_dir.glob("pocket*_atm.pdb"))
    zero_based = any(path.stem.startswith("pocket0") for path in atm_files)
    for path in atm_files:
        digits = "".join(ch for ch in path.stem if ch.isdigit())
        file_n = int(digits) if digits != "" else len(rows)
        idx = file_n + 1 if zero_based else file_n
        residues, center = _pdb_residues(path.read_text(encoding="utf-8", errors="replace"))
        meta = info.get(idx) or info.get(idx - 1) or {}
        rows.append(
            {
                "source": "fpocket",
                "id": f"fpocket_{idx}",
                "score": meta.get("score"),
                "probability": meta.get("druggability"),
                "volume": meta.get("volume"),
                "n_residues": len(residues),
                "residues": residues[:80],
                "center": center,
            }
        )
    rows.sort(key=lambda r: (-(r["score"] or 0), r["id"]))
    return rows


def parse_p2rank_csv(path: Path) -> list[dict[str, Any]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    header = [h.strip() for h in lines[0].split(",")]
    idx = {name: i for i, name in enumerate(header)}
    rows: list[dict[str, Any]] = []
    for line in lines[1:]:
        parts = [p.strip() for p in line.split(",")]
        def col(*names: str) -> str | None:
            for name in names:
                if name in idx and idx[name] < len(parts):
                    return parts[idx[name]]
            return None
        def num(*names: str) -> float | None:
            raw = col(*names)
            if raw in {None, ""}:
                return None
            try:
                return float(raw)
            except ValueError:
                return None
        res_field = col("residue_ids", "residue_ids ") or ""
        residues = []
        for token in res_field.replace(";", " ").split():
            token = token.strip()
            if not token:
                continue
            if "_" in token:
                chain, resi = token.split("_", 1)
            elif ":" in token:
                chain, resi = token.split(":", 1)
            else:
                chain, resi = "A", token
            try:
                pos = int("".join(ch for ch in resi if ch.isdigit() or ch == "-") or "0")
            except ValueError:
                continue
            residues.append({"chain": chain or "A", "uniprot_pos": pos, "comp": None})
        cx, cy, cz = num("center_x"), num("center_y"), num("center_z")
        center = None if cx is None or cy is None or cz is None else {"x": cx, "y": cy, "z": cz}
        rank = col("rank") or str(len(rows) + 1)
        rows.append(
            {
                "source": "p2rank",
                "id": f"p2rank_{rank}",
                "score": num("score"),
                "probability": num("probability"),
                "volume": None,
                "n_residues": len(residues),
                "residues": residues[:80],
                "center": center,
            }
        )
    return rows


def ca_coords(atoms: list[Atom]) -> dict[int, tuple[float, float, float]]:
    out: dict[int, tuple[float, float, float]] = {}
    for atom in atoms:
        if atom.group != "ATOM" or atom.atom_id.strip() != "CA":
            continue
        pos = atom.label_seq if atom.label_seq is not None else atom.auth_seq
        if pos is not None:
            out[pos] = (atom.x, atom.y, atom.z)
    return out


def attach_mutation(pockets: list[dict[str, Any]], *, mutation_uniprot: int | None, ca: dict[int, tuple[float, float, float]]) -> list[dict[str, Any]]:
    if mutation_uniprot is None:
        for pocket in pockets:
            pocket["mutation"] = None
        return pockets
    mut_xyz = ca.get(mutation_uniprot)
    for pocket in pockets:
        positions = {r.get("uniprot_pos") for r in pocket.get("residues") or [] if r.get("uniprot_pos") is not None}
        dist = None
        center = pocket.get("center")
        if mut_xyz and center:
            dist = round(
                math.sqrt(
                    (mut_xyz[0] - center["x"]) ** 2
                    + (mut_xyz[1] - center["y"]) ** 2
                    + (mut_xyz[2] - center["z"]) ** 2
                ),
                3,
            )
        pocket["mutation"] = {
            "uniprot_pos": mutation_uniprot,
            "in_pocket": mutation_uniprot in positions,
            "min_dist_to_center": dist,
        }
    return pockets


def cluster_ligand_sites(xyz: np.ndarray, *, radius: float = 4.0) -> list[np.ndarray]:
    """Greedy connected components: ligand heavies within radius Å are one site."""
    arr = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    n = len(arr)
    if n == 0:
        return []
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    r2 = radius * radius
    for i in range(n):
        d2 = np.sum((arr[i + 1 :] - arr[i]) ** 2, axis=1)
        for k, ok in enumerate(d2 <= r2):
            if not ok:
                continue
            a, b = find(i), find(i + 1 + k)
            if a != b:
                parent[b] = a
    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return [arr[idx] for idx in groups.values()]


def nms_pocket_list(
    pockets: list[dict[str, Any]],
    *,
    cluster_r: float = 4.0,
    top_n: int = 15,
) -> list[dict[str, Any]]:
    """Keep highest-score pocket centers at least cluster_r Å apart."""
    ranked = sorted(pockets, key=lambda p: -(float(p.get("score") or 0.0)))
    kept: list[dict[str, Any]] = []
    r2 = cluster_r * cluster_r
    for pocket in ranked:
        c = pocket.get("center")
        if not c:
            continue
        x, y, z = float(c["x"]), float(c["y"]), float(c["z"])
        if any(
            (x - float(k["center"]["x"])) ** 2 + (y - float(k["center"]["y"])) ** 2 + (z - float(k["center"]["z"])) ** 2 <= r2
            for k in kept
        ):
            continue
        kept.append(pocket)
        if len(kept) >= top_n:
            break
    return kept


def pocket_dca_hit(
    predicted: list[dict[str, Any]],
    ligand_xyz: np.ndarray,
    *,
    radius: float = 4.0,
    top_n: int = 3,
    site_r: float = 4.0,
) -> dict[str, Any]:
    """Hit if a top-N pocket center is within radius Å of any ligand heavy atom.

    Ligand heavies are clustered into sites at site_r so the same pocket in two PDBs
    counts once. This is DCA-style (any heavy), not centroid-to-centroid.
    """
    used = predicted[:top_n]
    arr = np.asarray(ligand_xyz, dtype=np.float64).reshape(-1, 3) if ligand_xyz is not None else np.zeros((0, 3))
    sites = cluster_ligand_sites(arr, radius=site_r)
    hits = 0
    r2 = radius * radius
    for site in sites:
        ok = False
        for pocket in used:
            c = pocket.get("center")
            if not c:
                continue
            pc = np.asarray([float(c["x"]), float(c["y"]), float(c["z"])], dtype=np.float64)
            if float(np.min(np.sum((site - pc) ** 2, axis=1))) <= r2:
                ok = True
                break
        if ok:
            hits += 1
    n = len(sites)
    return {
        "n_ligand_centers": n,
        "n_ligand_sites": n,
        "n_ligand_heavies": int(len(arr)),
        "n_pred_topn": len(used),
        "n_hit": hits,
        "radius_angstrom": radius,
        "site_r_angstrom": site_r,
        "top_n": top_n,
        "hit_rate": None if n == 0 else round(hits / n, 6),
    }


def pocket_center_hit(
    predicted: list[dict[str, Any]],
    ligand_centers: list[dict[str, float]],
    *,
    radius: float = 4.0,
    top_n: int = 3,
) -> dict[str, Any]:
    """Hit if a top-N predicted pocket center is within radius Å of a ligand/residue centroid."""
    hits = 0
    used = predicted[:top_n]
    for lig in ligand_centers:
        lx, ly, lz = float(lig["x"]), float(lig["y"]), float(lig["z"])
        ok = False
        for pocket in used:
            c = pocket.get("center")
            if not c:
                continue
            d = math.sqrt((lx - float(c["x"])) ** 2 + (ly - float(c["y"])) ** 2 + (lz - float(c["z"])) ** 2)
            if d <= radius:
                ok = True
                break
        if ok:
            hits += 1
    n = len(ligand_centers)
    return {
        "n_ligand_centers": n,
        "n_pred_topn": len(used),
        "n_hit": hits,
        "radius_angstrom": radius,
        "top_n": top_n,
        "hit_rate": None if n == 0 else round(hits / n, 6),
    }


def residue_overlap(predicted: list[dict[str, Any]], experimental_positions: set[int], *, top_n: int = 3) -> dict[str, Any]:
    pred_pos: set[int] = set()
    for pocket in predicted[:top_n]:
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            if pos is not None:
                pred_pos.add(int(pos))
    hit = pred_pos & experimental_positions
    recall = (len(hit) / len(experimental_positions)) if experimental_positions else None
    return {
        "n_experimental_residues": len(experimental_positions),
        "n_predicted_residues_topn": len(pred_pos),
        "n_overlap": len(hit),
        "top_n": top_n,
        "recall": None if recall is None else round(recall, 6),
    }
