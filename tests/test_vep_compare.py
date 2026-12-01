from landfall.consequence import Consequence
from landfall.vep_compare import (
    attribute,
    clinvar_coding_class,
    hgvs_c_core,
    hgvs_p_core,
    pick_vep_transcript,
    so_match,
    vcf_line_to_vep,
)


def test_hgvs_normalization():
    assert hgvs_c_core("ENST00000646891.2:c.1799T>A") == "c.1799T>A"
    assert hgvs_c_core("ENST00000646891:c.1799T>A") == "c.1799T>A"
    assert hgvs_p_core("ENSP00000493543.1:p.Val600Glu") == "p.Val600Glu"
    assert hgvs_p_core("p.Val600*") == "p.Val600Ter"
    assert hgvs_p_core("p.Val600Xaa") == "p.Val600Ter"
    assert hgvs_p_core("p.Arg107Arg") == "p.Arg107="
    assert hgvs_p_core("p.Arg107=") == "p.Arg107="


def test_clinvar_mc_single_class():
    assert clinvar_coding_class("SO:0001583|missense_variant") == "missense"
    assert clinvar_coding_class("SO:0001587|nonsense") == "nonsense"
    assert clinvar_coding_class("SO:0001589|frameshift_variant") == "frameshift"
    assert clinvar_coding_class("SO:0001583|missense_variant,SO:0001589|frameshift_variant") is None


def test_so_match_allows_splice_region_conjunction():
    assert so_match("missense_variant", ["missense_variant", "splice_region_variant"])
    assert not so_match("missense_variant", ["synonymous_variant"])


def test_attribute_concordant_mane():
    ours = Consequence(
        transcript_id="ENST00000646891",
        is_mane=True,
        hgvs_c="ENST00000646891:c.1799T>A",
        hgvs_p="p.Val600Glu",
        so_term="missense_variant",
        codon_ref="GTG",
        codon_alt="GAG",
        aa_ref="V",
        aa_alt="E",
        protein_pos=600,
        in_cds=True,
        chrom="7",
        pos=140753336,
        ref="A",
        alt="T",
    )
    vep_tx = {
        "transcript_id": "ENST00000646891",
        "mane_select": "NM_004333.6",
        "consequence_terms": ["missense_variant"],
        "hgvsc": "ENST00000646891.2:c.1799T>A",
        "hgvsp": "ENSP00000493543.1:p.Val600Glu",
    }
    got = attribute(ours=ours, vep_tx=vep_tx, vep_rec={"transcript_consequences": [vep_tx]})
    assert got["concordant"] is True
    assert got["unevaluable"] is False


def test_noncoding_null_hgvs_is_concordant():
    ours = Consequence(
        transcript_id="ENST1",
        is_mane=True,
        hgvs_c=None,
        hgvs_p=None,
        so_term="downstream_gene_variant",
        codon_ref=None,
        codon_alt=None,
        aa_ref=None,
        aa_alt=None,
        protein_pos=None,
        in_cds=False,
        chrom="1",
        pos=1,
        ref="A",
        alt="T",
    )
    vep_tx = {"transcript_id": "ENST1", "consequence_terms": ["downstream_gene_variant"]}
    got = attribute(ours=ours, vep_tx=vep_tx, vep_rec={"transcript_consequences": [vep_tx]})
    assert got["concordant"] is True


def test_coding_missing_hgvs_is_not_concordant():
    ours = Consequence(
        transcript_id="ENST1",
        is_mane=True,
        hgvs_c=None,
        hgvs_p=None,
        so_term="missense_variant",
        codon_ref=None,
        codon_alt=None,
        aa_ref="V",
        aa_alt="E",
        protein_pos=2,
        in_cds=True,
        chrom="1",
        pos=1,
        ref="T",
        alt="A",
    )
    vep_tx = {
        "transcript_id": "ENST1",
        "consequence_terms": ["missense_variant"],
        "hgvsc": "ENST1:c.5T>A",
        "hgvsp": "p.Val2Glu",
    }
    got = attribute(ours=ours, vep_tx=vep_tx, vep_rec={"transcript_consequences": [vep_tx]})
    assert got["concordant"] is False


def test_pick_prefers_mane():
    rec = {
        "transcript_consequences": [
            {"transcript_id": "A", "canonical": 1},
            {"transcript_id": "B", "mane_select": "NM_1"},
        ]
    }
    assert pick_vep_transcript(rec)["transcript_id"] == "B"


def test_vcf_line():
    assert vcf_line_to_vep("chr7", 140753336, "A", "T", ".") == "7 140753336 . A T"
