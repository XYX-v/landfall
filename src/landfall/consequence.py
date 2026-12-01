"""Map a protein change onto a transcript and emit consequence records."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from landfall.genetic_code import AA1_TO_3, CODON_TABLE, reverse_complement, translate


@dataclass(frozen=True)
class Exon:
    chrom: str
    start: int  # 1-based inclusive
    end: int  # 1-based inclusive
    strand: int  # +1 / -1
    cds_start: int | None
    cds_end: int | None


@dataclass
class Transcript:
    transcript_id: str
    gene_symbol: str
    chrom: str
    strand: int
    is_mane: bool
    protein_id: str | None
    cds: str
    protein: str
    exons: list[Exon]


@dataclass(frozen=True)
class Consequence:
    transcript_id: str
    is_mane: bool
    hgvs_c: str | None
    hgvs_p: str | None
    so_term: str
    codon_ref: str | None
    codon_alt: str | None
    aa_ref: str | None
    aa_alt: str | None
    protein_pos: int | None
    in_cds: bool
    chrom: str
    pos: int
    ref: str
    alt: str
    note: str | None = None


def _coding_segments(tx: Transcript) -> list[tuple[int, int, int]]:
    """Return genomic inclusive segments in CDS order as (g_start, g_end, strand)."""
    segs: list[tuple[int, int, int]] = []
    ordered = sorted(tx.exons, key=lambda e: e.start)
    if tx.strand < 0:
        ordered = list(reversed(ordered))
    for exon in ordered:
        if exon.cds_start is None or exon.cds_end is None:
            continue
        cds_g0 = max(exon.start, exon.cds_start)
        cds_g1 = min(exon.end, exon.cds_end)
        if cds_g0 <= cds_g1:
            segs.append((cds_g0, cds_g1, tx.strand))
    return segs


def cds_index_to_genomic(tx: Transcript, cds_index0: int) -> int:
    remaining = cds_index0
    for g0, g1, strand in _coding_segments(tx):
        length = g1 - g0 + 1
        if remaining < length:
            return g0 + remaining if strand > 0 else g1 - remaining
        remaining -= length
    raise ValueError(f"{tx.transcript_id}: CDS index {cds_index0} out of range")


def genomic_to_cds_index(tx: Transcript, pos: int) -> int | None:
    walked = 0
    for g0, g1, strand in _coding_segments(tx):
        if g0 <= pos <= g1:
            offset = pos - g0 if strand > 0 else g1 - pos
            return walked + offset
        walked += g1 - g0 + 1
    return None


def _exon_containing(tx: Transcript, pos: int) -> Exon | None:
    for exon in tx.exons:
        if exon.start <= pos <= exon.end:
            return exon
    return None


def _nearest_exon_edge(tx: Transcript, pos: int) -> int | None:
    if not tx.exons:
        return None
    return min(min(abs(pos - exon.start), abs(pos - exon.end)) for exon in tx.exons)


def _transcript_span(tx: Transcript) -> tuple[int, int] | None:
    if not tx.exons:
        return None
    return min(exon.start for exon in tx.exons), max(exon.end for exon in tx.exons)


def _up_or_downstream(tx: Transcript, pos: int) -> str | None:
    span = _transcript_span(tx)
    if span is None:
        return None
    lo, hi = span
    if lo <= pos <= hi:
        return None
    if tx.strand > 0:
        return "upstream_gene_variant" if pos < lo else "downstream_gene_variant"
    return "upstream_gene_variant" if pos > hi else "downstream_gene_variant"


def _tx_exons(tx: Transcript) -> list[Exon]:
    ordered = sorted(tx.exons, key=lambda e: e.start)
    return list(reversed(ordered)) if tx.strand < 0 else ordered


def _tx_index(tx: Transcript, exons: list[Exon], exon_i: int, pos: int) -> int:
    walked = sum(e.end - e.start + 1 for e in exons[:exon_i])
    e = exons[exon_i]
    return walked + ((pos - e.start) if tx.strand > 0 else (e.end - pos))


def _c_coord(tx: Transcript, tx_i: int, cds_first: int, cds_last: int) -> str:
    if tx_i < cds_first:
        return f"-{cds_first - tx_i}"
    if tx_i > cds_last:
        return f"*{tx_i - cds_last}"
    return str(tx_i - cds_first + 1)


def _noncoding_hgvs_c(tx: Transcript, pos: int, ref: str, alt: str) -> str | None:
    """HGVS c. for UTR and intronic SNVs on a coding transcript."""
    segs = _coding_segments(tx)
    exons = _tx_exons(tx)
    if not segs or not exons:
        return None
    first_g = segs[0][0] if tx.strand > 0 else segs[0][1]
    last_g = segs[-1][1] if tx.strand > 0 else segs[-1][0]

    def idx_of_genomic(g: int) -> int | None:
        for i, e in enumerate(exons):
            if e.start <= g <= e.end:
                return _tx_index(tx, exons, i, g)
        return None

    cds_first = idx_of_genomic(first_g)
    cds_last = idx_of_genomic(last_g)
    if cds_first is None or cds_last is None:
        return None
    r = ref.upper() if tx.strand > 0 else reverse_complement(ref.upper())
    a = alt.upper() if tx.strand > 0 else reverse_complement(alt.upper())
    for i, e in enumerate(exons):
        if e.start <= pos <= e.end:
            return f"{_c_coord(tx, _tx_index(tx, exons, i, pos), cds_first, cds_last)}{r}>{a}"
    for i in range(len(exons) - 1):
        left, right = exons[i], exons[i + 1]
        if tx.strand > 0:
            inside = left.end < pos < right.start
            d_donor = pos - left.end
            d_acc = right.start - pos
            donor_pos, acc_pos = left.end, right.start
        else:
            inside = right.end < pos < left.start
            d_donor = left.start - pos
            d_acc = pos - right.end
            donor_pos, acc_pos = left.start, right.end
        if not inside:
            continue
        if d_donor <= d_acc:
            x = _c_coord(tx, _tx_index(tx, exons, i, donor_pos), cds_first, cds_last)
            return f"{x}+{d_donor}{r}>{a}"
        y = _c_coord(tx, _tx_index(tx, exons, i + 1, acc_pos), cds_first, cds_last)
        return f"{y}-{d_acc}{r}>{a}"
    return None


def _protein_hgvs(so: str, aa_ref: str | None, aa_alt: str | None, protein_pos: int) -> str | None:
    if not aa_ref:
        return None
    ref3 = AA1_TO_3.get(aa_ref, aa_ref)
    if so == "start_lost":
        return f"p.{ref3}{protein_pos}?"
    if aa_alt is None:
        return None
    if aa_ref == aa_alt:
        return f"p.{ref3}{protein_pos}="
    return f"p.{ref3}{protein_pos}{AA1_TO_3.get(aa_alt, aa_alt)}"


def _coding_so(aa_ref: str | None, aa_alt: str | None, protein_pos: int) -> str:
    if protein_pos == 1 and aa_ref == "M" and aa_alt and aa_alt != "M":
        return "start_lost"
    if aa_ref == aa_alt:
        return "synonymous_variant"
    if aa_alt == "*":
        return "stop_gained"
    if aa_ref == "*":
        return "stop_lost"
    return "missense_variant"


def genomic_snv_to_consequence(tx: Transcript, chrom: str, pos: int, ref: str, alt: str) -> Consequence:
    """Map a genomic SNV onto one transcript. Ref/alt are GRCh38 plus-strand bases."""
    want = chrom.upper().replace("CHR", "")
    have = tx.chrom.upper().replace("CHR", "")
    if want != have:
        return Consequence(
            transcript_id=tx.transcript_id,
            is_mane=tx.is_mane,
            hgvs_c=None,
            hgvs_p=None,
            so_term="wrong_chromosome",
            codon_ref=None,
            codon_alt=None,
            aa_ref=None,
            aa_alt=None,
            protein_pos=None,
            in_cds=False,
            chrom=tx.chrom,
            pos=pos,
            ref=ref,
            alt=alt,
            note=f"transcript is on chr{tx.chrom}",
        )
    if len(ref) != 1 or len(alt) != 1:
        return Consequence(
            transcript_id=tx.transcript_id,
            is_mane=tx.is_mane,
            hgvs_c=None,
            hgvs_p=None,
            so_term="not_snv",
            codon_ref=None,
            codon_alt=None,
            aa_ref=None,
            aa_alt=None,
            protein_pos=None,
            in_cds=False,
            chrom=tx.chrom,
            pos=pos,
            ref=ref,
            alt=alt,
            note="M1 consequence mapper handles single-nucleotide substitutions only",
        )

    exon = _exon_containing(tx, pos)
    cds_i = genomic_to_cds_index(tx, pos)
    if cds_i is None:
        outside = _up_or_downstream(tx, pos)
        if outside:
            return Consequence(
                transcript_id=tx.transcript_id,
                is_mane=tx.is_mane,
                hgvs_c=None,
                hgvs_p=None,
                so_term=outside,
                codon_ref=None,
                codon_alt=None,
                aa_ref=None,
                aa_alt=None,
                protein_pos=None,
                in_cds=False,
                chrom=tx.chrom,
                pos=pos,
                ref=ref,
                alt=alt,
            )
        edge = _nearest_exon_edge(tx, pos)
        nc = _noncoding_hgvs_c(tx, pos, ref, alt)
        nc_c = f"{tx.transcript_id}:c.{nc}" if nc else None
        if exon is None:
            so = "intron_variant"
            if edge is not None and edge <= 2:
                so = "splice_region_variant"
            return Consequence(
                transcript_id=tx.transcript_id,
                is_mane=tx.is_mane,
                hgvs_c=nc_c,
                hgvs_p=None,
                so_term=so,
                codon_ref=None,
                codon_alt=None,
                aa_ref=None,
                aa_alt=None,
                protein_pos=None,
                in_cds=False,
                chrom=tx.chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                note=None if edge is None else f"{edge} bp from nearest exon edge",
            )
        segs = _coding_segments(tx)
        so = "non_coding_exon_variant"
        if segs:
            cds_lo = min(s[0] for s in segs)
            cds_hi = max(s[1] for s in segs)
            if tx.strand > 0:
                so = "5_prime_UTR_variant" if pos < cds_lo else "3_prime_UTR_variant"
            else:
                so = "5_prime_UTR_variant" if pos > cds_hi else "3_prime_UTR_variant"
        return Consequence(
            transcript_id=tx.transcript_id,
            is_mane=tx.is_mane,
            hgvs_c=nc_c,
            hgvs_p=None,
            so_term=so,
            codon_ref=None,
            codon_alt=None,
            aa_ref=None,
            aa_alt=None,
            protein_pos=None,
            in_cds=False,
            chrom=tx.chrom,
            pos=pos,
            ref=ref,
            alt=alt,
        )

    expected_cds = tx.cds[cds_i].upper()
    ref_cds = ref.upper() if tx.strand > 0 else reverse_complement(ref.upper())
    alt_cds = alt.upper() if tx.strand > 0 else reverse_complement(alt.upper())
    note = None
    if expected_cds != ref_cds:
        note = f"transcript CDS has {expected_cds} at c.{cds_i + 1}, genomic ref maps to {ref_cds}"

    codon_i = cds_i - (cds_i % 3)
    codon = tx.cds[codon_i : codon_i + 3].upper()
    offset = cds_i % 3
    new_codon = codon[:offset] + alt_cds + codon[offset + 1 :]
    aa_ref = CODON_TABLE.get(codon)
    aa_alt = CODON_TABLE.get(new_codon)
    protein_pos = codon_i // 3 + 1
    so = _coding_so(aa_ref, aa_alt, protein_pos)
    hgvs_c = f"{tx.transcript_id}:c.{cds_i + 1}{expected_cds}>{alt_cds}"
    hgvs_p = _protein_hgvs(so, aa_ref, aa_alt, protein_pos)
    return Consequence(
        transcript_id=tx.transcript_id,
        is_mane=tx.is_mane,
        hgvs_c=hgvs_c,
        hgvs_p=hgvs_p,
        so_term=so,
        codon_ref=codon if len(codon) == 3 else None,
        codon_alt=new_codon if len(new_codon) == 3 else None,
        aa_ref=aa_ref,
        aa_alt=aa_alt,
        protein_pos=protein_pos,
        in_cds=True,
        chrom=tx.chrom,
        pos=pos,
        ref=ref.upper(),
        alt=alt.upper(),
        note=note,
    )


def protein_change_to_snv(tx: Transcript, aa_pos: int, aa_ref: str, aa_alt: str) -> list[Consequence]:
    if aa_pos < 1 or aa_pos > len(tx.protein):
        return [
            Consequence(
                transcript_id=tx.transcript_id,
                is_mane=tx.is_mane,
                hgvs_c=None,
                hgvs_p=None,
                so_term="stop_lost" if False else "out_of_range",
                codon_ref=None,
                codon_alt=None,
                aa_ref=aa_ref,
                aa_alt=aa_alt,
                protein_pos=aa_pos,
                in_cds=False,
                chrom=tx.chrom,
                pos=tx.exons[0].start if tx.exons else 0,
                ref="N",
                alt="N",
                note="protein position not on this isoform",
            )
        ]
    observed = tx.protein[aa_pos - 1]
    if observed != aa_ref:
        return [
            Consequence(
                transcript_id=tx.transcript_id,
                is_mane=tx.is_mane,
                hgvs_c=None,
                hgvs_p=f"p.{AA1_TO_3.get(observed, observed)}{aa_pos}{AA1_TO_3.get(aa_alt, aa_alt)}",
                so_term="reference_mismatch",
                codon_ref=None,
                codon_alt=None,
                aa_ref=observed,
                aa_alt=aa_alt,
                protein_pos=aa_pos,
                in_cds=True,
                chrom=tx.chrom,
                pos=0,
                ref="N",
                alt="N",
                note=f"isoform has {observed} at {aa_pos}, query asked for {aa_ref}",
            )
        ]
    cds_i = (aa_pos - 1) * 3
    codon = tx.cds[cds_i : cds_i + 3].upper()
    if len(codon) != 3 or CODON_TABLE.get(codon) != aa_ref:
        raise ValueError(f"{tx.transcript_id}: codon/protein disagree at {aa_pos}")

    hits: list[Consequence] = []
    for i, base in enumerate(codon):
        for alt in "ACGT":
            if alt == base:
                continue
            new_codon = codon[:i] + alt + codon[i + 1 :]
            if CODON_TABLE.get(new_codon) != aa_alt:
                continue
            gpos = cds_index_to_genomic(tx, cds_i + i)
            if tx.strand > 0:
                g_ref, g_alt = base, alt
            else:
                g_ref, g_alt = reverse_complement(base), reverse_complement(alt)
            so = _coding_so(aa_ref, aa_alt, aa_pos)
            hgvs_c = f"{tx.transcript_id}:c.{cds_i + i + 1}{base}>{alt}"
            hgvs_p = _protein_hgvs(so, aa_ref, aa_alt, aa_pos)
            hits.append(
                Consequence(
                    transcript_id=tx.transcript_id,
                    is_mane=tx.is_mane,
                    hgvs_c=hgvs_c,
                    hgvs_p=hgvs_p,
                    so_term=so,
                    codon_ref=codon,
                    codon_alt=new_codon,
                    aa_ref=aa_ref,
                    aa_alt=aa_alt,
                    protein_pos=aa_pos,
                    in_cds=True,
                    chrom=tx.chrom,
                    pos=gpos,
                    ref=g_ref,
                    alt=g_alt,
                )
            )
    if not hits:
        raise ValueError(f"no single-nucleotide change on {tx.transcript_id} yields {aa_ref}{aa_pos}{aa_alt}")
    return hits


def consequence_as_dict(item: Consequence) -> dict:
    return asdict(item)


def protein_from_cds(cds: str) -> str:
    return translate(cds)
