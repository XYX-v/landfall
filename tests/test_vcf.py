from pathlib import Path

from landfall.cli import main
from landfall.lookup import annotate_many, lookup
from landfall.vcf import looks_like_maf, looks_like_vcf, parse_maf_text, parse_vcf_path, parse_vcf_text

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "docs" / "vcf-example.vcf"
MAF_EXAMPLE = ROOT / "docs" / "maf-example.maf"


def test_looks_like_vcf():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert looks_like_vcf(text)
    assert not looks_like_vcf("BRAF V600E\nEGFR T790M\n")


def test_parse_vcf_example_keeps_indel():
    rows = parse_vcf_path(EXAMPLE)
    queries = [q for _, q in rows]
    assert "chr7:140753336A>T" in queries
    assert "BRAF V600E" in queries
    assert any(q.startswith("UNSUPPORTED") for q in queries)
    assert len(rows) == 4


def test_vcf_csq_missense_without_header_format():
    text = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t1\t.\tA\tT\t.\t.\t"
        "CSQ=T|missense_variant|MODERATE|BRAF||||||||p.Val600Glu\n"
    )
    rows = parse_vcf_text(text)
    assert rows[0][1] == "BRAF V600E"


def test_genomic_vcf_row_resolves_braf():
    payload = lookup("chr7:140753336A>T")
    assert payload["status"] == "resolved"
    assert payload["gene"] == "BRAF"


def test_unsupported_vcf_row_stays_unsupported():
    payload = annotate_many(["UNSUPPORTED 2:12345 AC>A"])
    row = payload["rows"][0]
    assert row["status"] == "unsupported"
    assert row["l1_p"] is None
    assert row["am_p"] is None


def test_vcf_multiallelic_snvs_are_split():
    text = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t1\t.\tA\tT,C\t.\t.\t.\n"
    )
    rows = parse_vcf_text(text)
    queries = [q for _, q in rows]
    assert queries == ["chr7:1A>T", "chr7:1A>C"]


def test_vcf_splice_stays_unsupported():
    text = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t1\t.\tA\tT\t.\t.\t"
        "CSQ=T|splice_acceptor_variant|HIGH|BRAF||||||||\n"
    )
    rows = parse_vcf_text(text)
    assert rows[0][1].startswith("UNSUPPORTED splice")


def test_looks_like_maf():
    text = MAF_EXAMPLE.read_text(encoding="utf-8")
    assert looks_like_maf(text)
    assert not looks_like_maf("BRAF V600E\n")


def test_parse_maf_keeps_non_missense():
    rows = parse_maf_text(MAF_EXAMPLE.read_text(encoding="utf-8"))
    queries = [q for _, q in rows]
    assert "BRAF V600E" in queries
    assert "EGFR T790M" in queries
    assert any("UNSUPPORTED" in q and "nonsense" in q.lower() for q in queries)
    assert any("UNSUPPORTED" in q for q in queries)
    assert len(rows) == 4


def test_cli_annotate_maf(tmp_path):
    out = tmp_path / "out.json"
    assert main(["annotate", str(MAF_EXAMPLE), "--out", str(out)]) == 0
    body = __import__("json").loads(out.read_text(encoding="utf-8"))
    assert body["n"] == 4
    by_id = {row["input_id"]: row for row in body["rows"]}
    assert by_id["sample-1"]["status"] == "ok"
    assert by_id["sample-3"]["status"] == "unsupported"
    assert by_id["sample-3"]["l1_p"] is None


def test_cli_annotate_vcf(tmp_path):
    out = tmp_path / "out.json"
    assert main(["annotate", str(EXAMPLE), "--out", str(out)]) == 0
    body = __import__("json").loads(out.read_text(encoding="utf-8"))
    assert body["n"] == 4
    statuses = {row["query"]: row["status"] for row in body["rows"]}
    assert statuses["chr7:140753336A>T"] == "ok"
    assert statuses["BRAF V600E"] == "ok"
    assert any(row["status"] == "unsupported" for row in body["rows"])
