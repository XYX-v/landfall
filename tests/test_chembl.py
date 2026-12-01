import sqlite3

from landfall.chembl import pick_primary_target, release_name, slice_target


def _mini() -> sqlite3.Connection:
    con = sqlite3.connect(":memory:")
    con.row_factory = sqlite3.Row
    con.executescript(
        """
        CREATE TABLE version (name TEXT, creation_date TEXT, comments TEXT);
        INSERT INTO version VALUES ('ChEMBL_37', '2026-05-01', 'test');
        CREATE TABLE component_sequences (component_id INT, accession TEXT, tax_id INT, organism TEXT);
        CREATE TABLE target_components (tid INT, component_id INT);
        CREATE TABLE target_dictionary (
          tid INT, target_type TEXT, pref_name TEXT, tax_id INT, organism TEXT, chembl_id TEXT
        );
        CREATE TABLE assays (assay_id INT, tid INT, chembl_id TEXT, variant_id INT);
        CREATE TABLE activities (
          activity_id INT, assay_id INT, molregno INT, pchembl_value REAL,
          standard_type TEXT, standard_units TEXT
        );
        CREATE TABLE molecule_dictionary (molregno INT, pref_name TEXT, chembl_id TEXT, max_phase INT);
        CREATE TABLE variant_sequences (variant_id INT, mutation TEXT, accession TEXT);

        INSERT INTO component_sequences VALUES (1, 'P15056', 9606, 'Homo sapiens');
        INSERT INTO target_dictionary VALUES (10, 'PROTEIN FAMILY', 'RAF family', 9606, 'Homo sapiens', 'CHEMBLFAM');
        INSERT INTO target_dictionary VALUES (11, 'SINGLE PROTEIN', 'B-raf', 9606, 'Homo sapiens', 'CHEMBL5145');
        INSERT INTO target_components VALUES (10, 1);
        INSERT INTO target_components VALUES (11, 1);

        INSERT INTO molecule_dictionary VALUES (1, 'TESTDRUG', 'CHEMBL1', 4);
        INSERT INTO assays VALUES (100, 11, 'CHEMBLASSWT', NULL);
        INSERT INTO assays VALUES (101, 11, 'CHEMBLASSMUT', 7);
        INSERT INTO variant_sequences VALUES (7, 'V600E', 'P15056');
        INSERT INTO activities VALUES (1, 100, 1, 8.0, 'IC50', 'nM');
        INSERT INTO activities VALUES (2, 101, 1, 6.0, 'IC50', 'nM');
        INSERT INTO activities VALUES (3, 100, 1, 1.0, 'Inhibition', '%');
        """
    )
    return con


def test_release_name_skips_pipeline_string():
    con = sqlite3.connect(":memory:")
    con.execute("CREATE TABLE version (name TEXT)")
    con.execute("INSERT INTO version VALUES ('ChEMBL_Structure_Pipeline 1.2.0')")
    con.execute("INSERT INTO version VALUES ('ChEMBL_37')")
    assert release_name(con) == "ChEMBL_37"


def test_pick_single_protein_human():
    primary = pick_primary_target(
        [
            {"tid": 1, "target_type": "PROTEIN FAMILY", "tax_id": 9606, "organism": "Homo sapiens"},
            {"tid": 2, "target_type": "SINGLE PROTEIN", "tax_id": 9606, "organism": "Homo sapiens"},
        ]
    )
    assert primary is not None
    assert primary["tid"] == 2


def test_slice_keeps_pchembl_and_pairs():
    doc = slice_target(_mini(), "P15056", "V600E")
    assert doc["release"] == "ChEMBL_37"
    assert doc["primary"]["chembl_id"] == "CHEMBL5145"
    types = {a["standard_type"] for a in doc["activities"]}
    assert types == {"IC50"}
    assert any(a["mutation"] == "V600E" for a in doc["activities"])
    assert len(doc["pairs"]) == 1
    pair = doc["pairs"][0]
    assert pair["wt_pchembl"] == 8.0
    assert pair["mut_pchembl"] == 6.0
    assert pair["delta_pchembl"] == 2.0
