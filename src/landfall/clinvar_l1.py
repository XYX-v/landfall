"""ClinVar P/LP vs B/LB missense labels. Protein position comes from the MANE mapper."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any, Iterable

from landfall.consequence import Transcript, genomic_snv_to_consequence
from pipeline.slice import clinvar_stars, geneinfo_symbols, parse_info

POS = {
    "pathogenic",
    "likely_pathogenic",
    "pathogenic/likely_pathogenic",
}
NEG = {
    "benign",
    "likely_benign",
    "benign/likely_benign",
}


def clinvar_binary_label(clnsig: str | None) -> int | None:
    if not clnsig:
        return None
    text = clnsig.strip().lower().replace(" ", "")
    if "conflicting" in text or "uncertain" in text:
        return None
    if "drug_response" in text and "pathogenic" not in text:
        return None
    if text in POS:
        return 1
    if text in NEG:
        return 0
    if "pathogenic" in text and "benign" not in text:
        return 1
    if "benign" in text and "pathogenic" not in text:
        return 0
    return None


def iter_panel_clinvar(vcf_gz: Path, symbols: Iterable[str], *, min_stars: int = 2) -> list[dict[str, Any]]:
    wanted = {s.upper() for s in symbols}
    rows: list[dict[str, Any]] = []
    opener = gzip.open if str(vcf_gz).endswith(".gz") else open
    with opener(vcf_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            ref = fields[3].upper()
            alts = fields[4].upper().split(",")
            if len(alts) != 1 or len(ref) != 1 or len(alts[0]) != 1:
                continue
            info = parse_info(fields[7])
            symbols_here = geneinfo_symbols(info.get("GENEINFO", ""))
            hit = symbols_here & wanted
            if not hit:
                continue
            if "missense_variant" not in (info.get("MC") or ""):
                continue
            stars = clinvar_stars(info.get("CLNREVSTAT", ""))
            if stars is None or stars < min_stars:
                continue
            label = clinvar_binary_label(info.get("CLNSIG"))
            if label is None:
                continue
            af = None
            af_source = None
            for key in ("AF_EXAC", "AF_ESP", "AF_TGP"):
                raw = info.get(key)
                if not raw:
                    continue
                try:
                    af = float(raw.split(",")[0])
                    af_source = key
                    break
                except ValueError:
                    continue
            rows.append(
                {
                    "chrom": fields[0].replace("chr", "").replace("CHR", ""),
                    "pos": int(fields[1]),
                    "clinvar_id": fields[2],
                    "ref": ref,
                    "alt": alts[0],
                    "symbol": sorted(hit)[0],
                    "clnsig": info.get("CLNSIG"),
                    "stars": stars,
                    "y": label,
                    "pop_af": af,
                    "pop_af_source": af_source,
                }
            )
    return rows


def map_rows(
    rows: list[dict[str, Any]],
    transcripts: dict[str, Transcript],
    sequences: dict[str, str],
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    mapped: list[dict[str, Any]] = []
    n_unmapped = 0
    n_aa_mismatch = 0
    for row in rows:
        tx = transcripts.get(row["symbol"])
        if tx is None:
            n_unmapped += 1
            continue
        cons = genomic_snv_to_consequence(tx, row["chrom"], int(row["pos"]), row["ref"], row["alt"])
        if cons.so_term != "missense_variant" or cons.protein_pos is None or not cons.aa_ref or not cons.aa_alt:
            n_unmapped += 1
            continue
        seq = sequences.get(row["symbol"], "")
        idx = cons.protein_pos - 1
        if not seq or idx < 0 or idx >= len(seq) or seq[idx] != cons.aa_ref:
            n_aa_mismatch += 1
            continue
        mapped.append(
            {
                **row,
                "transcript_id": tx.transcript_id,
                "protein_pos": cons.protein_pos,
                "aa_ref": cons.aa_ref,
                "aa_alt": cons.aa_alt,
                "hgvs_p": cons.hgvs_p,
            }
        )
    stats = {"n_input": len(rows), "n_mapped": len(mapped), "n_unmapped": n_unmapped, "n_aa_mismatch": n_aa_mismatch}
    return mapped, stats
