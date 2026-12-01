"""Build MANE transcripts from GENCODE GTF + Ensembl CDS FASTA. Offline, no invented exons."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterable

from landfall.consequence import Exon, Transcript
from landfall.genetic_code import translate


def _attrs(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in text.strip().strip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        if " " not in part:
            continue
        key, val = part.split(" ", 1)
        out[key] = val.strip().strip('"')
    return out


def load_mane_exons(gtf_gz: Path, symbols: Iterable[str]) -> dict[str, dict]:
    wanted = {s.upper() for s in symbols}
    genes: dict[str, dict] = {}
    with gzip.open(gtf_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _src, kind, start_s, end_s, _score, strand, _frame, attr_s = fields
            if kind not in {"transcript", "exon", "CDS"}:
                continue
            attr = _attrs(attr_s)
            symbol = (attr.get("gene_name") or "").upper()
            if symbol not in wanted:
                continue
            tid = (attr.get("transcript_id") or "").split(".")[0]
            if not tid:
                continue
            if kind == "transcript" and "MANE_Select" in attr_s:
                genes[symbol] = {
                    "symbol": symbol,
                    "transcript_id": tid,
                    "chrom": chrom.replace("chr", "").replace("CHR", ""),
                    "strand": 1 if strand == "+" else -1,
                    "exons": {},
                    "cds": {},
                    "gene_id": (attr.get("gene_id") or "").split(".")[0],
                }
                continue
            rec = genes.get(symbol)
            if rec is None or rec["transcript_id"] != tid:
                continue
            start, end = int(start_s), int(end_s)
            if kind == "exon":
                rec["exons"][(start, end)] = True
            elif kind == "CDS":
                rec["cds"][(start, end)] = True
    return genes


def load_cds_fasta(fasta_gz: Path, transcript_ids: Iterable[str]) -> dict[str, str]:
    want = {t.split(".")[0] for t in transcript_ids}
    out: dict[str, str] = {}
    current = None
    chunks: list[str] = []
    with gzip.open(fasta_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None and current in want:
                    out[current] = "".join(chunks).upper().replace("U", "T")
                header = line[1:].split()[0]
                current = header.split(".")[0]
                chunks = []
                if len(out) == len(want):
                    current = None
            else:
                if current in want:
                    chunks.append(line.strip())
        if current is not None and current in want:
            out[current] = "".join(chunks).upper().replace("U", "T")
    return out


def build_transcripts(gtf_gz: Path, fasta_gz: Path, symbols: Iterable[str]) -> dict[str, Transcript]:
    raw = load_mane_exons(gtf_gz, symbols)
    cds_map = load_cds_fasta(fasta_gz, [r["transcript_id"] for r in raw.values()])
    out: dict[str, Transcript] = {}
    for symbol, rec in raw.items():
        cds_seq = cds_map.get(rec["transcript_id"], "")
        if not cds_seq:
            continue
        exons: list[Exon] = []
        for start, end in sorted(rec["exons"]):
            cds_hits = [(c0, c1) for c0, c1 in rec["cds"] if c0 >= start and c1 <= end]
            cds_start = min((c0 for c0, _ in cds_hits), default=None)
            cds_end = max((c1 for _, c1 in cds_hits), default=None)
            exons.append(
                Exon(
                    chrom=rec["chrom"],
                    start=start,
                    end=end,
                    strand=rec["strand"],
                    cds_start=cds_start,
                    cds_end=cds_end,
                )
            )
        protein = translate(cds_seq)
        out[symbol] = Transcript(
            transcript_id=rec["transcript_id"],
            gene_symbol=symbol,
            chrom=rec["chrom"],
            strand=rec["strand"],
            is_mane=True,
            protein_id=None,
            cds=cds_seq,
            protein=protein,
            exons=exons,
        )
    return out
