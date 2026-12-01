from landfall.residue_map import PdbResidue, format_lock, map_residue, pdb_coords, spans_from_pdbe_uniprot_mapping


def test_pick_prefers_chain_a():
    spans = [
        PdbResidue("8vyp", "C", 1, 400, 720, 400, 720, None, None),
        PdbResidue("4r5y", "A", 1, 444, 723, 444, 723, 444, 723),
    ]
    hit = map_residue(600, alphafold_id="AF-P15056-F1", uniprot_length=766, spans=spans)
    assert hit.pdb_id == "4r5y"
    assert hit.chain_id == "A"


def test_offset_inside_span():
    span = PdbResidue("1uwj", "A", 1, 448, 723, 448, 723, 448, 723)
    label, auth = pdb_coords(span, 600)
    assert label == 600 and auth == 600
    hit = map_residue(600, alphafold_id="AF-P15056-F1", uniprot_length=766, spans=[span])
    assert hit.pdb_id == "1uwj"
    assert "res 600" in format_lock(hit)
    assert "1uwj A" in format_lock(hit)


def test_uncovered_position_keeps_alphafold_only():
    span = PdbResidue("1uwj", "A", 1, 448, 723, 448, 723, 448, 723)
    hit = map_residue(10, alphafold_id="AF-P15056-F1", uniprot_length=766, spans=[span])
    assert hit.pdb_id is None
    assert hit.alphafold_resnum == 10
    assert "no experimental structure" in (hit.note or "")


def test_parse_pdbe_list_payload():
    payload = {
        "P15056": {
            "PDB": {
                "6n0q": [
                    {
                        "entity_id": 1,
                        "chain_id": "A",
                        "unp_start": 445,
                        "unp_end": 723,
                        "start": {"residue_number": 3, "author_residue_number": None},
                        "end": {"residue_number": 281, "author_residue_number": None},
                    }
                ]
            }
        }
    }
    spans = spans_from_pdbe_uniprot_mapping(payload, "P15056")
    assert spans[0].pdb_id == "6n0q"
    hit = map_residue(600, alphafold_id="AF-P15056-F1", uniprot_length=766, spans=spans)
    assert hit.label_seq_id == 3 + (600 - 445)
    assert hit.pdb_id == "6n0q"


def test_parse_pdbe_payload():
    payload = {
        "P15056": {
            "PDB": {
                "1uwj": {
                    "mappings": [
                        {
                            "entity_id": 1,
                            "chain_id": "A",
                            "unp_start": 448,
                            "unp_end": 723,
                            "start": {"residue_number": 448, "author_residue_number": 448},
                            "end": {"residue_number": 723, "author_residue_number": 723},
                        }
                    ]
                }
            }
        }
    }
    spans = spans_from_pdbe_uniprot_mapping(payload, "P15056")
    assert len(spans) == 1
    assert spans[0].pdb_id == "1uwj"
    assert spans[0].unp_start == 448
