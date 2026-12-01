from landfall.consequence import Exon, Transcript, protein_change_to_snv


def _plus_tx() -> Transcript:
    cds = "ATGGTGTTTAAACCCGGGTAA"
    protein = "MVFKP G*" if False else "MVFKPG*"
    return Transcript(
        transcript_id="ENST_TEST_P",
        gene_symbol="TEST",
        chrom="1",
        strand=1,
        is_mane=True,
        protein_id="ENSP_TEST",
        cds=cds,
        protein=protein,
        exons=[Exon("1", 100, 130, 1, 110, 130)],
    )


def test_plus_strand_v2e():
    hits = protein_change_to_snv(_plus_tx(), 2, "V", "E")
    assert hits
    assert {h.ref + h.alt for h in hits} == {"TA"}
    assert all(h.pos == 114 for h in hits)
    assert all(h.so_term == "missense_variant" for h in hits)
    assert all(h.codon_alt == "GAG" for h in hits)


def test_isoform_mismatch_is_reported():
    hits = protein_change_to_snv(_plus_tx(), 2, "A", "E")
    assert hits[0].so_term == "reference_mismatch"
    assert hits[0].aa_ref == "V"


def test_minus_strand_maps_complement():
    cds = "ATGGTGTTTAAACCCGGGTAA"
    tx = Transcript(
        transcript_id="ENST_TEST_M",
        gene_symbol="TEST",
        chrom="1",
        strand=-1,
        is_mane=True,
        protein_id="ENSP_TEST",
        cds=cds,
        protein="MVFKPG*",
        exons=[Exon("1", 100, 130, -1, 110, 130)],
    )
    hits = protein_change_to_snv(tx, 2, "V", "E")
    assert hits
    hit = hits[0]
    assert hit.ref == "A" and hit.alt == "T"
    assert hit.pos == 126


def test_genomic_roundtrip_plus():
    from landfall.consequence import genomic_snv_to_consequence

    tx = _plus_tx()
    hit = genomic_snv_to_consequence(tx, "1", 114, "T", "A")
    assert hit.so_term == "missense_variant"
    assert hit.aa_ref == "V" and hit.aa_alt == "E"
    assert hit.protein_pos == 2
    assert hit.hgvs_c.endswith("c.5T>A")


def test_outside_transcript_is_up_or_downstream():
    from landfall.consequence import genomic_snv_to_consequence

    plus = _plus_tx()
    assert genomic_snv_to_consequence(plus, "1", 50, "A", "T").so_term == "upstream_gene_variant"
    assert genomic_snv_to_consequence(plus, "1", 400, "A", "T").so_term == "downstream_gene_variant"
    minus = Transcript(
        transcript_id="ENST_TEST_M",
        gene_symbol="TEST",
        chrom="1",
        strand=-1,
        is_mane=True,
        protein_id="ENSP_TEST",
        cds="ATGGTGTTTAAACCCGGGTAA",
        protein="MVFKPG*",
        exons=[Exon("1", 100, 130, -1, 110, 130)],
    )
    assert genomic_snv_to_consequence(minus, "1", 50, "A", "T").so_term == "downstream_gene_variant"
    assert genomic_snv_to_consequence(minus, "1", 400, "A", "T").so_term == "upstream_gene_variant"


def test_between_exons_stays_intron():
    from landfall.consequence import genomic_snv_to_consequence

    tx = Transcript(
        transcript_id="ENST_TEST_I",
        gene_symbol="TEST",
        chrom="1",
        strand=1,
        is_mane=True,
        protein_id="ENSP_TEST",
        cds="ATGGTGTTTAAACCCGGGTAA",
        protein="MVFKPG*",
        exons=[
            Exon("1", 100, 110, 1, 100, 110),
            Exon("1", 130, 140, 1, 130, 140),
        ],
    )
    hit = genomic_snv_to_consequence(tx, "1", 120, "A", "T")
    assert hit.so_term == "intron_variant"


def test_intron_utr_hgvs_c():
    from landfall.consequence import genomic_snv_to_consequence

    # plus strand: exon1 100-110 (CDS 105-110), exon2 130-140 (all CDS)
    tx = Transcript(
        transcript_id="ENST_T",
        gene_symbol="T",
        chrom="1",
        strand=1,
        is_mane=True,
        protein_id="P",
        cds="ATGGTGTTTAAA",
        protein="MVFK",
        exons=[Exon("1", 100, 110, 1, 105, 110), Exon("1", 130, 140, 1, 130, 140)],
    )
    utr = genomic_snv_to_consequence(tx, "1", 103, "A", "T")
    assert utr.so_term == "5_prime_UTR_variant" and utr.hgvs_c == "ENST_T:c.-2A>T"
    don = genomic_snv_to_consequence(tx, "1", 113, "A", "T")
    assert don.hgvs_c == "ENST_T:c.6+3A>T"
    acc = genomic_snv_to_consequence(tx, "1", 128, "A", "T")
    assert acc.hgvs_c == "ENST_T:c.7-2A>T"
    # minus strand mirror
    m = Transcript(
        transcript_id="ENST_M",
        gene_symbol="T",
        chrom="1",
        strand=-1,
        is_mane=True,
        protein_id="P",
        cds="ATGGTGTTTAAA",
        protein="MVFK",
        exons=[Exon("1", 100, 110, -1, 100, 110), Exon("1", 130, 140, -1, 130, 135)],
    )
    d = genomic_snv_to_consequence(m, "1", 125, "A", "T")  # 5 bp past exon at 110? intron
    assert d.so_term == "intron_variant"
    assert d.hgvs_c == "ENST_M:c.6+5T>A"
    three = genomic_snv_to_consequence(m, "1", 138, "A", "T")
    assert three.so_term == "5_prime_UTR_variant" and three.hgvs_c == "ENST_M:c.-3T>A"


def test_synonymous_and_start_lost_hgvs():
    from landfall.consequence import genomic_snv_to_consequence

    tx = _plus_tx()
    syn = genomic_snv_to_consequence(tx, "1", 115, "G", "A")  # GTG>GTA Val=
    assert syn.so_term == "synonymous_variant"
    assert syn.hgvs_p == "p.Val2="
    start = genomic_snv_to_consequence(tx, "1", 110, "A", "C")  # ATG>CTG Met>Leu
    assert start.so_term == "start_lost"
    assert start.hgvs_p == "p.Met1?"


def test_genomic_roundtrip_minus():
    from landfall.consequence import genomic_snv_to_consequence

    tx = Transcript(
        transcript_id="ENST_TEST_M",
        gene_symbol="TEST",
        chrom="1",
        strand=-1,
        is_mane=True,
        protein_id="ENSP_TEST",
        cds="ATGGTGTTTAAACCCGGGTAA",
        protein="MVFKPG*",
        exons=[Exon("1", 100, 130, -1, 110, 130)],
    )
    hit = genomic_snv_to_consequence(tx, "1", 126, "A", "T")
    assert hit.aa_ref == "V" and hit.aa_alt == "E"
    assert hit.protein_pos == 2


def test_noncoding_transcript_upstream():
    from landfall.consequence import genomic_snv_to_consequence

    tx = Transcript(
        transcript_id="ENST_NC",
        gene_symbol="RMRP",
        chrom="9",
        strand=-1,
        is_mane=False,
        protein_id=None,
        cds="",
        protein="",
        exons=[Exon("9", 100, 200, -1, None, None)],
    )
    hit = genomic_snv_to_consequence(tx, "9", 50, "A", "T")
    assert hit.so_term == "downstream_gene_variant"
    hit2 = genomic_snv_to_consequence(tx, "9", 400, "A", "T")
    assert hit2.so_term == "upstream_gene_variant"


def test_noncoding_blob_builds_transcript():
    from pipeline.build_demo import _tx_from_ensembl

    blob = {
        "raw": {"id": "ENST00000363046", "seq_region_name": "9", "strand": -1, "biotype": "ribozyme"},
        "exons": [{"seq_region_name": "9", "start": 35657750, "end": 35658019}],
        "translation": None,
        "cds": {"seq": ""},
        "is_mane_select": False,
    }
    assert _tx_from_ensembl("RMRP", blob) is None
    tx = _tx_from_ensembl("RMRP", blob, allow_noncoding=True)
    assert tx is not None
    assert tx.cds == ""
    assert tx.exons[0].start == 35657750
