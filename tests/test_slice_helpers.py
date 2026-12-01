from landfall.parse import parse_query
from pipeline.slice import clinvar_stars, geneinfo_symbols, parse_info


def test_clinvar_star_tokens():
    assert clinvar_stars("criteria_provided,_multiple_submitters,_no_conflicts") == 2
    assert clinvar_stars("reviewed_by_expert_panel") == 3
    assert clinvar_stars("no_assertion_provided") == 0


def test_geneinfo_and_info():
    info = parse_info("GENEINFO=BRAF:673;CLNSIG=Pathogenic;FLAG")
    assert info["CLNSIG"] == "Pathogenic"
    assert info["FLAG"] == "true"
    assert geneinfo_symbols("BRAF:673|EGFR:1956") == {"BRAF", "EGFR"}


def test_demo_queries_parse():
    for raw in ("BRAF V600E", "EGFR L858R", "KRAS G12C"):
        q = parse_query(raw)
        assert q.kind == "gene_aa"
