"""Slice downloaded tables down to demo genes. Counts come from the files, not guesses."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any, Iterable

from pipeline.paths import SLICES, ensure_dirs

STAR_RANK = [
    ("practice_guideline", 4),
    ("reviewed_by_expert_panel", 3),
    ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
    ("criteria_provided,_conflicting_classifications", 1),
    ("criteria_provided,_conflicting_interpretations", 1),
    ("criteria_provided,_single_submitter", 1),
    ("no_assertion_criteria_provided", 0),
    ("no_assertion_provided", 0),
    ("no_interpretation_for_the_single_variant", 0),
]


def clinvar_stars(clnrevstat: str) -> int | None:
    text = clnrevstat.strip().lower()
    for token, stars in STAR_RANK:
        if token == text or token in text:
            return stars
    return None


def parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in info.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            out[key] = value
        else:
            out[item] = "true"
    return out


def geneinfo_symbols(value: str) -> set[str]:
    symbols = set()
    for chunk in value.split("|"):
        symbol = chunk.split(":")[0].strip()
        if symbol:
            symbols.add(symbol.upper())
    return symbols


def slice_clinvar_vcf(vcf_gz: Path, symbols: Iterable[str], dest: Path) -> dict[str, Any]:
    ensure_dirs()
    wanted = {s.upper() for s in symbols}
    n_header = 0
    n_kept = 0
    n_total = 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as src, dest.open("w", encoding="utf-8") as out:
        for line in src:
            if line.startswith("#"):
                out.write(line)
                n_header += 1
                continue
            n_total += 1
            fields = line.split("\t")
            if len(fields) < 8:
                continue
            info = parse_info(fields[7])
            symbols_here = geneinfo_symbols(info.get("GENEINFO", ""))
            if symbols_here & wanted:
                out.write(line)
                n_kept += 1
                if n_kept % 500 == 0:
                    print(f"  clinvar slice kept {n_kept} / scanned {n_total}", flush=True)
    summary = {
        "source": str(vcf_gz),
        "dest": str(dest),
        "symbols": sorted(wanted),
        "header_lines": n_header,
        "records_scanned": n_total,
        "records_kept": n_kept,
    }
    summary_path = dest.with_suffix(dest.suffix + ".summary.json")
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def iter_clinvar_records(slice_vcf: Path) -> Iterable[dict[str, Any]]:
    with slice_vcf.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            info = parse_info(fields[7])
            yield {
                "chrom": fields[0].replace("chr", ""),
                "pos": int(fields[1]),
                "id": fields[2],
                "ref": fields[3],
                "alt": fields[4],
                "qual": fields[5],
                "filter": fields[6],
                "info": info,
                "clnsig": info.get("CLNSIG"),
                "clnrevstat": info.get("CLNREVSTAT"),
                "stars": clinvar_stars(info.get("CLNREVSTAT", "")),
                "clnvc": info.get("CLNVC"),
                "mc": info.get("MC"),
                "geneinfo": info.get("GENEINFO"),
                "clnhgvs": info.get("CLNHGVS"),
            }


def slice_gtex_gct(gct_gz: Path, symbols: Iterable[str], dest: Path) -> dict[str, Any]:
    ensure_dirs()
    wanted = {s.upper() for s in symbols}
    dest.parent.mkdir(parents=True, exist_ok=True)
    n_kept = 0
    n_genes = 0
    tissues: list[str] = []
    with gzip.open(gct_gz, "rt", encoding="utf-8", errors="replace") as src, dest.open("w", encoding="utf-8") as out:
        version = src.readline()
        dims = src.readline()
        header = src.readline()
        out.write(version)
        out.write(dims)
        out.write(header)
        cols = header.rstrip("\n").split("\t")
        tissues = cols[2:]
        for line in src:
            n_genes += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            name = fields[0]
            desc = fields[1]
            symbol = desc.split(".")[0].upper() if desc else ""
            ensembl = name.split(".")[0].upper()
            if symbol in wanted or any(s in desc.upper().split() for s in wanted):
                out.write(line)
                n_kept += 1
            elif ensembl in wanted:
                out.write(line)
                n_kept += 1
    summary = {
        "source": str(gct_gz),
        "dest": str(dest),
        "version_line": version.strip() if "version" in dir() else None,
        "n_tissues": len(tissues),
        "tissues": tissues,
        "genes_scanned": n_genes,
        "rows_kept": n_kept,
        "symbols": sorted(wanted),
    }
    dest.with_suffix(dest.suffix + ".summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def gtex_rows(slice_gct: Path) -> list[dict[str, Any]]:
    lines = slice_gct.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        return []
    header = lines[2].split("\t")
    tissues = header[2:]
    rows = []
    for line in lines[3:]:
        fields = line.split("\t")
        if len(fields) < 3:
            continue
        values = []
        for tissue, raw in zip(tissues, fields[2:]):
            try:
                values.append({"tissue": tissue, "median_tpm": float(raw)})
            except ValueError:
                continue
        rows.append({"name": fields[0], "description": fields[1], "tissues": values})
    return rows
