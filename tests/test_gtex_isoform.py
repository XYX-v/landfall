from pathlib import Path

from landfall.gtex_isoform import (
    compact_transcript,
    median_tpm,
    merge_gene_isoforms,
    parse_sample_tissues,
    sample_tissue_index,
    strip_version,
    tissues_from_row,
)


def test_strip_version():
    assert strip_version("ENST00000256078.9") == "ENST00000256078"
    assert strip_version("ENSG00000133703") == "ENSG00000133703"


def test_median_even_and_odd():
    assert median_tpm([1.0, 3.0]) == 2.0
    assert median_tpm([10.0, 12.0, 11.0]) == 11.0


def test_tissues_from_row_groups_by_smtsd(tmp_path: Path):
    attr = tmp_path / "attr.txt"
    attr.write_text(
        "SAMPID\tSMTS\tSMTSD\n"
        "S1\tLung\tLung\n"
        "S2\tLung\tLung\n"
        "S3\tBrain\tBrain - Cortex\n"
        "S4\tBrain\tBrain - Cortex\n"
        "S5\tBlood\t\n",
        encoding="utf-8",
    )
    samples = parse_sample_tissues(attr)
    assert samples["S1"] == "Lung"
    assert "S5" not in samples
    index = sample_tissue_index(["S1", "S2", "S3", "S4", "MISSING"], samples)
    tissues, n_mapped = tissues_from_row(["1", "3", "10", "12", "99"], index)
    assert n_mapped == 4
    by_name = {row["tissue"]: row for row in tissues}
    assert by_name["Lung"]["median_tpm"] == 2.0
    assert by_name["Lung"]["n_samples"] == 2
    assert by_name["Brain - Cortex"]["median_tpm"] == 11.0


def test_merge_keeps_ensembl_order_and_marks_missing():
    hit = compact_transcript(
        gtex_id="ENST00000256078.9",
        gene_id="ENSG00000133703.11",
        tissues=[{"tissue": "Lung", "median_tpm": 4.0, "n_samples": 2}],
        n_samples=2,
    )
    extra = compact_transcript(
        gtex_id="ENST00000311936.8",
        gene_id="ENSG00000133703.11",
        tissues=[{"tissue": "Lung", "median_tpm": 9.0, "n_samples": 2}],
        n_samples=2,
    )
    merged = merge_gene_isoforms(
        ["ENST00000256078", "ENST00009999999"],
        {hit["transcript_id"]: hit, extra["transcript_id"]: extra},
    )
    assert merged[0]["found"] is True
    assert merged[0]["transcript_id"] == "ENST00000256078"
    assert merged[1]["found"] is False
    assert merged[1]["transcript_id"] == "ENST00009999999"
    assert merged[2]["transcript_id"] == "ENST00000311936"
