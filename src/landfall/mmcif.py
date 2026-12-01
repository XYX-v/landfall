"""Minimal mmCIF loop reader for atom_site / nonpoly tables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


def cif_tokens(line: str) -> list[str]:
    out: list[str] = []
    buf: list[str] = []
    quote = None
    for ch in line.rstrip("\n"):
        if quote:
            if ch == quote:
                out.append("".join(buf))
                buf = []
                quote = None
            else:
                buf.append(ch)
            continue
        if ch in {"'", '"'}:
            quote = ch
            continue
        if ch.isspace():
            if buf:
                out.append("".join(buf))
                buf = []
            continue
        buf.append(ch)
    if buf:
        out.append("".join(buf))
    return out


def iter_loops(text: str) -> list[tuple[list[str], list[list[str]]]]:
    lines = text.splitlines()
    loops: list[tuple[list[str], list[list[str]]]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        tags: list[str] = []
        while i < len(lines) and lines[i].lstrip().startswith("_"):
            tags.append(lines[i].strip())
            i += 1
        rows: list[list[str]] = []
        buf: list[str] = []
        while i < len(lines):
            raw = lines[i].strip()
            if not buf and (not raw or raw == "#" or raw == "loop_" or raw.startswith("data_") or raw.startswith("_")):
                break
            if raw.startswith(";"):
                i += 1
                continue
            buf.extend(cif_tokens(lines[i]))
            i += 1
            n = len(tags)
            while n and len(buf) >= n:
                rows.append(buf[:n])
                buf = buf[n:]
        if tags:
            loops.append((tags, rows))
    return loops


@dataclass(frozen=True)
class Atom:
    group: str
    atom_id: str
    comp: str
    asym: str
    entity_id: str
    label_seq: int | None
    auth_seq: int | None
    x: float
    y: float
    z: float
    model: str
    sifts_db: str | None
    sifts_acc: str | None
    sifts_num: int | None
    element: str | None = None


def _int(token: str) -> int | None:
    if token in {"", ".", "?"}:
        return None
    try:
        return int(token)
    except ValueError:
        return None


def _float(token: str) -> float | None:
    try:
        return float(token)
    except ValueError:
        return None


def read_atoms(path: Path) -> list[Atom]:
    if str(path).endswith(".gz"):
        import gzip

        text = gzip.open(path, "rt", encoding="utf-8", errors="replace").read()
    else:
        text = path.read_text(encoding="utf-8", errors="replace")
    atoms: list[Atom] = []
    for tags, rows in iter_loops(text):
        if not any(t.endswith(".group_PDB") for t in tags):
            continue
        idx = {t.split(".", 1)[-1]: n for n, t in enumerate(tags)}
        for row in rows:
            if len(row) < len(tags):
                continue
            x = _float(row[idx["Cartn_x"]])
            y = _float(row[idx["Cartn_y"]])
            z = _float(row[idx["Cartn_z"]])
            if x is None or y is None or z is None:
                continue
            model = row[idx["pdbx_PDB_model_num"]] if "pdbx_PDB_model_num" in idx else "1"
            if model not in {"1", ".", "?"}:
                continue
            sifts_db = row[idx["pdbx_sifts_xref_db_name"]] if "pdbx_sifts_xref_db_name" in idx else None
            sifts_acc = row[idx["pdbx_sifts_xref_db_acc"]] if "pdbx_sifts_xref_db_acc" in idx else None
            sifts_num = _int(row[idx["pdbx_sifts_xref_db_num"]]) if "pdbx_sifts_xref_db_num" in idx else None
            element = row[idx["type_symbol"]].strip() if "type_symbol" in idx else None
            atoms.append(
                Atom(
                    group=row[idx["group_PDB"]],
                    atom_id=row[idx["label_atom_id"]],
                    comp=row[idx["label_comp_id"]],
                    asym=row[idx["label_asym_id"]],
                    entity_id=row[idx["label_entity_id"]],
                    label_seq=_int(row[idx["label_seq_id"]]) if "label_seq_id" in idx else None,
                    auth_seq=_int(row[idx["auth_seq_id"]]) if "auth_seq_id" in idx else None,
                    x=x,
                    y=y,
                    z=z,
                    model=model,
                    sifts_db=None if sifts_db in {None, ".", "?"} else sifts_db,
                    sifts_acc=None if sifts_acc in {None, ".", "?"} else sifts_acc,
                    sifts_num=sifts_num,
                    element=None if element in {None, ".", "?"} else element,
                )
            )
    return atoms


def write_pdb(atoms: list[Atom], path: Path) -> int:
    """Write polymer ATOM records. Residue numbers prefer label_seq (UniProt on AF models)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    serial = 0
    for atom in atoms:
        if atom.group != "ATOM":
            continue
        serial += 1
        name = atom.atom_id.strip() or "C"
        if len(name) < 4:
            name = f" {name:<3s}"
        else:
            name = name[:4]
        resn = (atom.comp or "UNK")[:3]
        chain = (atom.asym or "A")[:1]
        resi = atom.label_seq if atom.label_seq is not None else atom.auth_seq
        if resi is None:
            resi = 0
        elem = "".join(ch for ch in atom.atom_id if ch.isalpha())[:2] or "C"
        lines.append(
            f"ATOM  {serial:5d} {name} {resn:>3s} {chain}{resi:4d}    "
            f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}  1.00  0.00          {elem:>2s}"
        )
        if serial >= 99999:
            break
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return serial


def read_nonpoly_names(path: Path) -> dict[str, str]:
    text = path.read_text(encoding="utf-8", errors="replace")
    names: dict[str, str] = {}
    for tags, rows in iter_loops(text):
        if not any(t.endswith(".comp_id") for t in tags) or not any("entity_nonpoly" in t for t in tags):
            continue
        idx = {t.split(".", 1)[-1]: n for n, t in enumerate(tags)}
        for row in rows:
            if "comp_id" in idx and "name" in idx and len(row) > max(idx["comp_id"], idx["name"]):
                names[row[idx["comp_id"]]] = row[idx["name"]]
    return names
