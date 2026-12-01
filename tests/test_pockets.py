from pathlib import Path

from landfall.mmcif import cif_tokens
from landfall.pockets import experimental_pockets

MINI = """
data_TEST
loop_
_pdbx_entity_nonpoly.entity_id
_pdbx_entity_nonpoly.name
_pdbx_entity_nonpoly.comp_id
2 'test ligand' LIG
3 water HOH
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
_atom_site.pdbx_sifts_xref_db_name
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
ATOM 1 N N . ALA A 1 10 0.0 0.0 0.0 10 1 UNP P00000 10
ATOM 2 N N . VAL A 1 11 3.0 0.0 0.0 11 1 UNP P00000 11
HETATM 3 C C . LIG B 2 . 0.4 0.0 0.0 . 1 . . .
HETATM 4 O O . HOH C 3 . 50.0 50.0 50.0 . 1 . . .
"""


def test_cif_tokens_quotes():
    assert cif_tokens("2 'test ligand' LIG") == ["2", "test ligand", "LIG"]


WRAPPED = """
data_TEST
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
_atom_site.pdbx_sifts_xref_db_name
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.pdbx_sifts_xref_db_num
ATOM 1 N N . ALA A 1 10
0.0 0.0 0.0 10 1 UNP P00000 10
HETATM 2 C C . LIG B 2 .
0.4 0.0 0.0 . 1 . . .
"""


def test_wrapped_atom_rows(tmp_path: Path):
    from landfall.mmcif import read_atoms

    path = tmp_path / "wrap.cif"
    path.write_text(WRAPPED, encoding="utf-8")
    atoms = read_atoms(path)
    assert len(atoms) == 2
    assert atoms[0].comp == "ALA"
    assert atoms[1].comp == "LIG"


def test_mini_pocket_includes_nearby_and_skips_water(tmp_path: Path):
    path = tmp_path / "mini.cif"
    path.write_text(MINI, encoding="utf-8")
    doc = experimental_pockets(path, mutation_uniprot=10, uniprot_acc="P00000")
    assert doc["n_ligand_groups"] == 1
    pocket = doc["pockets"][0]
    assert pocket["comp_id"] == "LIG"
    assert pocket["kind"] == "ligand"
    unp = {r["uniprot_pos"] for r in pocket["residues"]}
    assert 10 in unp
    assert pocket["mutation"]["in_pocket"] is True
    assert pocket["mutation"]["min_dist_to_ligand"] < 5


def test_write_pdb_and_fpocket_p2rank_parsers(tmp_path: Path):
    from landfall.mmcif import read_atoms, write_pdb
    from landfall.pockets import attach_mutation, ca_coords, parse_fpocket_dir, parse_p2rank_csv, residue_overlap

    cif = tmp_path / "mini.cif"
    cif.write_text(MINI, encoding="utf-8")
    atoms = read_atoms(cif)
    pdb = tmp_path / "mini.pdb"
    n = write_pdb(atoms, pdb)
    assert n == 2
    text = pdb.read_text(encoding="ascii")
    assert "ATOM" in text and "ALA" in text

    pocket_dir = tmp_path / "mini_out" / "pockets"
    pocket_dir.mkdir(parents=True)
    (tmp_path / "mini_out" / "mini_info.txt").write_text(
        "Pocket 1 :\n\tScore : \t12.5\n\tDruggability Score : \t0.4\n\tVolume : \t220.0\n",
        encoding="utf-8",
    )
    (pocket_dir / "pocket1_atm.pdb").write_text(
        "ATOM      1  CA  ALA A  10      0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    fp = parse_fpocket_dir(tmp_path / "mini_out")
    assert fp[0]["source"] == "fpocket"
    assert fp[0]["score"] == 12.5
    assert fp[0]["residues"][0]["uniprot_pos"] == 10
    attach_mutation(fp, mutation_uniprot=10, ca=ca_coords(atoms))
    assert fp[0]["mutation"]["in_pocket"] is True

    csv = tmp_path / "mini.pdb_predictions.csv"
    csv.write_text(
        "rank,name,score,probability,center_x,center_y,center_z,residue_ids\n"
        "1,pocket1,8.1,0.7,1,2,3,A_10 A_11\n",
        encoding="utf-8",
    )
    pr = parse_p2rank_csv(csv)
    assert pr[0]["source"] == "p2rank"
    assert {r["uniprot_pos"] for r in pr[0]["residues"]} == {10, 11}
    overlap = residue_overlap(pr, {10, 20}, top_n=1)
    assert overlap["n_overlap"] == 1
    assert overlap["recall"] == 0.5


def test_druglike_skips_peptide_sized_het(tmp_path: Path):
    from landfall.pockets import experimental_pockets

    het_lines = "\n".join(
        f"HETATM {i+10} C C{i} . BIG B 2 . {0.2 + 0.01 * i} 0.0 0.0 . 1 . . ." for i in range(130)
    )
    text = MINI.replace("HETATM 3 C C . LIG B 2 . 0.4 0.0 0.0 . 1 . . .", het_lines)
    path = tmp_path / "pep.cif"
    path.write_text(text, encoding="utf-8")
    doc = experimental_pockets(path, mutation_uniprot=10, uniprot_acc="P00000", druglike=True)
    assert all(p["comp_id"] != "BIG" for p in doc["pockets"])


def test_druglike_skips_sugar_keeps_organic(tmp_path: Path):
    from landfall.pockets import experimental_pockets

    text = MINI.replace("HETATM 3 C C . LIG B 2 . 0.4 0.0 0.0 . 1 . . .", "HETATM 3 C C1 . NAG B 2 . 0.4 0.0 0.0 . 1 . . .")
    path = tmp_path / "nag.cif"
    path.write_text(text, encoding="utf-8")
    doc = experimental_pockets(path, mutation_uniprot=10, uniprot_acc="P00000", druglike=True)
    assert all(p["comp_id"] != "NAG" for p in doc["pockets"])


def test_1uwh_has_bax_if_downloaded():
    path = Path(r"E:\生物信息学\landfall\data\raw\pdb\1uwh_updated.cif")
    if not path.exists():
        return
    doc = experimental_pockets(path, mutation_uniprot=600, uniprot_acc="P15056")
    comps = {p["comp_id"] for p in doc["pockets"]}
    assert "BAX" in comps
    assert "HOH" not in comps
    assert "CL" not in comps
    bax = next(p for p in doc["pockets"] if p["comp_id"] == "BAX")
    assert bax["mutation"]["in_pocket"] is False
    assert bax["mutation"]["min_dist_to_ligand"] > 5
    drug = experimental_pockets(path, mutation_uniprot=600, uniprot_acc="P15056", druglike=True)
    comps = {p["comp_id"] for p in drug["pockets"]}
    assert "BAX" in comps
    assert "NAG" not in comps
