"""Parse omnibox queries. No network."""

from __future__ import annotations

import re
from dataclasses import dataclass

from landfall.genetic_code import normalize_aa

GENE_AA = re.compile(
    r"^(?P<gene>[A-Za-z0-9-]+)\s+(?:p\.)?(?P<ref>[A-Za-z]{1,3})(?P<pos>\d+)(?P<alt>[A-Za-z]{1,3})$"
)
HGVS_P = re.compile(
    r"^(?P<gene>[A-Za-z0-9-]+):p\.(?P<ref>[A-Za-z]{1,3})(?P<pos>\d+)(?P<alt>[A-Za-z]{1,3})$"
)
HGVS_C = re.compile(
    r"^(?P<tx>N[MR]_\d+(?:\.\d+)?|ENST\d+(?:\.\d+)?):c\.(?P<pos>\d+)(?P<ref>[ACGT])>(?P<alt>[ACGT])$",
    re.I,
)
GENOMIC = re.compile(
    r"^(?:chr)?(?P<chrom>\d+|X|Y|M|MT)[:\s-]+(?P<pos>\d+)[:\s]*(?P<ref>[ACGT]+)>(?P<alt>[ACGT]+)$",
    re.I,
)
RSID = re.compile(r"^rs\d+$", re.I)
CLINVAR = re.compile(r"^(VCV|RCV)\d+", re.I)


@dataclass(frozen=True)
class ParsedQuery:
    kind: str
    raw: str
    gene: str | None = None
    aa_pos: int | None = None
    aa_ref: str | None = None
    aa_alt: str | None = None
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    transcript: str | None = None
    rsid: str | None = None
    clinvar_id: str | None = None


def parse_query(raw: str) -> ParsedQuery:
    text = re.sub(r"\s+", " ", raw.strip())
    if not text:
        raise ValueError("empty query")

    m = GENOMIC.match(text.replace(" ", ""))
    if m:
        chrom = m.group("chrom").upper().replace("MT", "M")
        return ParsedQuery(
            kind="genomic",
            raw=text,
            chrom=chrom,
            pos=int(m.group("pos")),
            ref=m.group("ref").upper(),
            alt=m.group("alt").upper(),
        )

    if RSID.match(text):
        return ParsedQuery(kind="rsid", raw=text, rsid=text.lower())

    if CLINVAR.match(text.replace(" ", "")):
        return ParsedQuery(kind="clinvar", raw=text, clinvar_id=text.upper())

    m = HGVS_C.match(text.replace(" ", ""))
    if m:
        return ParsedQuery(
            kind="hgvs_c",
            raw=text,
            transcript=m.group("tx"),
            pos=int(m.group("pos")),
            ref=m.group("ref").upper(),
            alt=m.group("alt").upper(),
        )

    m = HGVS_P.match(text.replace(" ", "")) or GENE_AA.match(text)
    if m:
        return ParsedQuery(
            kind="gene_aa",
            raw=text,
            gene=m.group("gene").upper(),
            aa_pos=int(m.group("pos")),
            aa_ref=normalize_aa(m.group("ref")),
            aa_alt=normalize_aa(m.group("alt")),
        )

    raise ValueError(f"unrecognized query: {raw}")
