import gzip
import struct
import zlib

from landfall.gnomad import compact_strip, parse_vcf_sites, variant_id
from landfall.tabix import fetch_region_text, parse_tbi, reg2bins, virtual_offset


def _bgzf(data: bytes) -> bytes:
    out = bytearray()
    for i in range(0, max(len(data), 1), 65536):
        chunk = data[i : i + 65536] if data else b""
        compressor = zlib.compressobj(6, zlib.DEFLATED, -15)
        compressed = compressor.compress(chunk) + compressor.flush()
        crc = zlib.crc32(chunk) & 0xFFFFFFFF
        bsize = 18 + len(compressed) + 8 - 1
        header = bytes(
            [
                0x1F,
                0x8B,
                8,
                4,
                0,
                0,
                0,
                0,
                0,
                0xFF,
                6,
                0,
                66,
                67,
                2,
                0,
                bsize & 0xFF,
                (bsize >> 8) & 0xFF,
            ]
        )
        out.extend(header)
        out.extend(compressed)
        out.extend(struct.pack("<II", crc, len(chunk) & 0xFFFFFFFF))
        if not data:
            break
    return bytes(out)


def _tbi(contig: str, uncompressed_len: int) -> bytes:
    names = contig.encode("ascii") + b"\x00"
    body = bytearray(b"TBI\x01")
    body += struct.pack("<8i", 1, 2, 1, 2, 2, ord("#"), 0, len(names))
    body += names
    body += struct.pack("<i", 1)
    body += struct.pack("<Ii", 0, 1)
    body += struct.pack("<QQ", 0, uncompressed_len)
    body += struct.pack("<i", 0)
    return _bgzf(bytes(body))


VCF = """##fileformat=VCFv4.2
##INFO=<ID=vep,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp|cDNA_position|CDS_position|Protein_position">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr7	140753336	.	A	T	.	PASS	AC=2;AN=100;vep=T|missense_variant|MODERATE|BRAF|ENSG|Transcript|ENST00000646891|protein_coding|||c.1799T>A|p.Val600Glu||1799|600
chr7	140753400	.	C	G	.	PASS	AC=5;AN=100;vep=G|missense_variant|MODERATE|BRAF|ENSG|Transcript|ENST00000646891|protein_coding|||||||601
"""


def test_reg2bins_includes_bin_zero():
    bins = reg2bins(0, 1)
    assert bins[0] == 0
    assert 4681 in bins


def test_parse_vcf_maps_braf_v600e_and_does_not_invent_missing():
    sites = parse_vcf_sites(
        VCF,
        symbol="BRAF",
        mane_id="ENST00000646891",
        chrom="7",
        start=140719327,
        end=140925199,
    )
    by_id = {s["variant_id"]: s for s in sites}
    hit = by_id["7-140753336-A-T"]
    assert hit["protein_pos"] == 600
    assert hit["af"] == 0.02
    assert "7-55191822-T-G" not in by_id


def test_compact_strip_one_point_per_residue():
    sites = parse_vcf_sites(
        VCF,
        symbol="BRAF",
        mane_id="ENST00000646891",
        chrom="7",
        start=1,
        end=200000000,
    )
    strip = compact_strip(sites, cap=250)
    assert [s["protein_pos"] for s in strip] == [600, 601]


def test_compact_keeps_rare_demo_when_capped():
    sites = [{"protein_pos": i, "af": 0.2, "variant_id": f"x-{i}"} for i in range(1, 400)]
    sites.append({"protein_pos": 600, "af": 1e-6, "variant_id": "7-140753336-A-T"})
    strip = compact_strip(sites, cap=10, keep_variant_ids={"7-140753336-A-T"})
    assert any(s["variant_id"] == "7-140753336-A-T" for s in strip)
    assert len(strip) <= 10


def test_tabix_roundtrip_reads_only_indexed_window():
    vcf_bytes = VCF.encode("utf-8")
    bgz = _bgzf(vcf_bytes)
    index = parse_tbi(_tbi("chr7", len(vcf_bytes)))
    fetched = {}

    def fetch_range(start: int, end: int) -> bytes:
        fetched["span"] = (start, end)
        return bgz[start : end + 1]

    text, meta = fetch_region_text(index, "chr7", 140753336, 140753336, fetch_range)
    assert "140753336" in text
    assert meta["bytes_fetched"] <= len(bgz)
    assert variant_id("7", 140753336, "A", "T") == "7-140753336-A-T"


def test_gzip_concat_not_truncated_to_first_member():
    a = gzip.compress(b"aaa")
    b = gzip.compress(b"bbb")
    from landfall.tabix import gunzip_concat

    assert gunzip_concat(a + b) == b"aaabbb"
