from landfall.alphamissense import (
    compact_saturation,
    compact_strip,
    parse_aa_row,
    parse_protein_variant,
    parse_row,
    pick_variant,
)

LINE = "chr7\t140753336\tA\tT\thg38\tP15056\tENST00000288602.11\tV600E\t0.93\tlikely_pathogenic\n"


def test_parse_protein_variant():
    assert parse_protein_variant("V600E") == ("V", 600, "E")
    assert parse_protein_variant("bad") is None


def test_parse_row_and_pick_genomic_over_aa():
    row = parse_row(LINE)
    assert row is not None
    assert row["protein_pos"] == 600
    assert row["am_pathogenicity"] == 0.93
    other = parse_row("chr7\t1\tA\tC\thg38\tP15056\tENST00000288602.11\tV600E\t0.1\tlikely_benign\n")
    hit = pick_variant(
        [other, row],
        protein_variant="V600E",
        chrom="7",
        pos=140753336,
        ref="A",
        alt="T",
    )
    assert hit is not None
    assert hit["am_pathogenicity"] == 0.93


def test_missing_variant_is_not_zero_score():
    assert pick_variant([], protein_variant="L858R") is None


def test_compact_strip_keeps_max_score_and_counts():
    rows = [
        parse_row("chr7\t1\tA\tC\thg38\tP15056\tENST\tV600A\t0.2\tlikely_benign\n"),
        parse_row(LINE),
        parse_row("chr7\t2\tA\tG\thg38\tP15056\tENST\tV600G\t0.4\tambiguous\n"),
    ]
    strip = compact_strip(rows)
    assert len(strip) == 1
    assert strip[0]["protein_pos"] == 600
    assert strip[0]["am_pathogenicity"] == 0.93
    assert strip[0]["n_snv"] == 3
    assert strip[0]["am_class"] == "likely_pathogenic"


def test_aa_substitution_row_and_dense_map_keeps_nulls():
    rows = [
        parse_aa_row("P15056\tV600E\t0.9927\tpathogenic\n"),
        parse_aa_row("P15056\tV600A\t0.2\tbenign\n"),
    ]
    sat = compact_saturation(rows)
    assert sat["length"] == 600
    assert sat["n_cells"] == 2
    assert sat["wt"][599] == "V"
    e = sat["amino_acids"].index("E")
    a = sat["amino_acids"].index("A")
    g = sat["amino_acids"].index("G")
    assert sat["scores"][599][e] == 0.9927
    assert sat["classes"][599][e] == "pathogenic"
    assert sat["scores"][599][a] == 0.2
    assert sat["scores"][599][g] is None
    assert parse_aa_row("uniprot_id\tprotein_variant\tam_pathogenicity\tam_class\n") is None
