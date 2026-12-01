from pathlib import Path

from landfall.mmcif import read_atoms
from landfall.sifts_check import (
    apply_alternative_sequence,
    compare_residue,
    mapped_residues,
    pdb_parent_aa,
    sequences_from_uniprot,
)

CIF = """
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
ATOM 1 N N . ALA A 1 10 0.0 0.0 0.0 10 1 UNP P00000 10
ATOM 2 CA C . ALA A 1 10 0.5 0.0 0.0 10 1 UNP P00000 10
ATOM 3 CA C . MSE A 1 11 3.0 0.0 0.0 11 1 UNP P00000 11
ATOM 4 CA C . VAL A 1 12 6.0 0.0 0.0 12 1 UNP P00000 12
HETATM 5 C C . LIG B 2 . 0.4 0.0 0.0 . 1 . . .
"""


def test_parent_aa_modified():
    assert pdb_parent_aa("ALA") == ("A", False)
    assert pdb_parent_aa("MSE") == ("M", True)
    assert pdb_parent_aa("LIG") == (None, False)


def test_mapped_residues_unique_and_compare(tmp_path: Path):
    path = tmp_path / "1abc_updated.cif"
    path.write_text(CIF, encoding="utf-8")
    rows = mapped_residues("1abc_updated", read_atoms(path), accessions={"P00000"})
    assert [(r.sifts_num, r.comp, r.pdb_aa) for r in rows] == [
        (10, "ALA", "A"),
        (11, "MSE", "M"),
        (12, "VAL", "V"),
    ]
    seqs = {"P00000": "A" * 10 + "MG"}
    ala = compare_residue(rows[0], seqs)
    mse = compare_residue(rows[1], seqs)
    val = compare_residue(rows[2], seqs)
    assert ala["match"] is True
    assert mse["match"] is True
    assert "modified_residue_same_parent" in mse["reasons"]
    assert val["match"] is False
    assert "aa_mismatch" in val["reasons"]


def test_isoform_sequence_from_uniprot_features():
    canonical = "XXXXXRVEYYYYYQYRLKKISKEEKTPGCVKIKKCIIM"
    payload = {
        "sequence": {"value": canonical},
        "features": [
            {
                "type": "Alternative sequence",
                "featureId": "VSP_A",
                "location": {"start": {"value": 6}, "end": {"value": 8}},
                "alternativeSequence": {"originalSequence": "RVE", "alternativeSequences": ["GVD"]},
            }
        ],
        "comments": [
            {
                "commentType": "ALTERNATIVE PRODUCTS",
                "isoforms": [
                    {"isoformIds": ["P00000-1"], "sequenceIds": []},
                    {"isoformIds": ["P00000-2"], "sequenceIds": ["VSP_A"]},
                ],
            }
        ],
    }
    seqs = sequences_from_uniprot(payload, "P00000")
    assert seqs["P00000"].startswith("XXXXX")
    assert seqs["P00000-2"][5:8] == "GVD"
    assert apply_alternative_sequence("ABCDE", []) == "ABCDE"
