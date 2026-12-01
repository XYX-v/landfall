import pytest

from landfall.parse import parse_query


def test_gene_aa_single_letter():
    q = parse_query("BRAF V600E")
    assert q.kind == "gene_aa"
    assert q.gene == "BRAF"
    assert q.aa_pos == 600
    assert q.aa_ref == "V"
    assert q.aa_alt == "E"


def test_gene_aa_three_letter():
    q = parse_query("EGFR p.Leu858Arg")
    assert q.gene == "EGFR"
    assert q.aa_pos == 858
    assert q.aa_ref == "L"
    assert q.aa_alt == "R"


def test_genomic_and_hgvs_c():
    g = parse_query("chr7:140753336A>T")
    assert g.kind == "genomic"
    assert g.chrom == "7"
    assert g.pos == 140753336
    c = parse_query("NM_004333.6:c.1799T>A")
    assert c.kind == "hgvs_c"
    assert c.ref == "T" and c.alt == "A"


def test_rsid_and_empty():
    assert parse_query("rs113488022").kind == "rsid"
    with pytest.raises(ValueError):
        parse_query("   ")
