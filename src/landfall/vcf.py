"""Parse VCF/TSV variant lists into omnibox queries. Do not drop rows silently."""

from __future__ import annotations

import re
from pathlib import Path

from landfall.genetic_code import normalize_aa

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "TER": "*",
}

HGVSP = re.compile(r"(?:p\.)?\(?([A-Za-z]{3}|[A-Z*])(\d+)([A-Za-z]{3}|[A-Z*]|fs|\*)\)?", re.I)
SYMBOL = re.compile(r"^[A-Z][A-Z0-9-]+$")


def looks_like_vcf(text: str) -> bool:
    head = text.lstrip()
    return head.startswith("##fileformat=VCF") or head.startswith("#CHROM") or "\n#CHROM" in head[:4000]


def _aa(token: str) -> str | None:
    t = token.strip()
    if not t:
        return None
    if t in {"*", "Ter", "TER"}:
        return "*"
    if len(t) == 1:
        return normalize_aa(t)
    return AA3.get(t.upper()) or normalize_aa(t)


def _from_hgvs_p(raw: str) -> str | None:
    m = HGVSP.search(raw.replace(" ", ""))
    if not m:
        return None
    ref, pos, alt = m.group(1), m.group(2), m.group(3)
    if alt.lower() == "fs":
        return None
    r = _aa(ref)
    a = _aa(alt)
    if not r or not a:
        return None
    return f"{r}{pos}{a}"


def _csq_missense(info: str, fmt: list[str] | None) -> str | None:
    if "CSQ=" not in info and "ANN=" not in info:
        return None
    key = "CSQ=" if "CSQ=" in info else "ANN="
    blob = info.split(key, 1)[1].split(";", 1)[0]
    names = fmt or []
    for rec in blob.split(","):
        parts = rec.split("|")
        fields = {names[i]: parts[i] if i < len(parts) else "" for i in range(len(names))} if names else {}
        if not fields and len(parts) >= 12:
            symbol = parts[3] if key == "CSQ=" else parts[3]
            consequence = parts[1]
            hgvs_p = parts[11] if key == "CSQ=" else parts[10] if len(parts) > 10 else ""
        else:
            symbol = fields.get("SYMBOL") or fields.get("Gene_Name") or ""
            consequence = fields.get("Consequence") or fields.get("Annotation") or ""
            hgvs_p = fields.get("HGVSp") or fields.get("HGVS.p") or ""
        if "missense" not in consequence.lower():
            continue
        mut = _from_hgvs_p(hgvs_p)
        if SYMBOL.match(symbol) and mut:
            return f"{symbol} {mut}"
    return None


def _csq_format(header_lines: list[str]) -> list[str] | None:
    for line in header_lines:
        if "ID=CSQ" in line or "ID=ANN" in line:
            m = re.search(r"Format: ([^>\"]+)", line)
            if m:
                return [x.strip() for x in m.group(1).split("|")]
    return None


def _non_missense_label(consequence: str) -> str:
    text = consequence.lower()
    if "splice" in text:
        return "splice"
    if "stop" in text or "nonsense" in text:
        return "nonsense"
    if "frame" in text:
        return "frameshift"
    if "insert" in text or "delet" in text or "indel" in text:
        return "indel"
    return "non_missense"


def _csq_records(info: str, fmt: list[str] | None) -> list[dict[str, str]]:
    if "CSQ=" not in info and "ANN=" not in info:
        return []
    key = "CSQ=" if "CSQ=" in info else "ANN="
    blob = info.split(key, 1)[1].split(";", 1)[0]
    names = fmt or []
    out = []
    for rec in blob.split(","):
        parts = rec.split("|")
        if names:
            fields = {names[i]: parts[i] if i < len(parts) else "" for i in range(len(names))}
        elif len(parts) >= 12:
            fields = {
                "Allele": parts[0],
                "Consequence": parts[1],
                "SYMBOL": parts[3],
                "HGVSp": parts[11] if key == "CSQ=" else parts[10] if len(parts) > 10 else "",
            }
        else:
            continue
        if not fields.get("Consequence") and not fields.get("Annotation"):
            fields["Consequence"] = parts[1] if len(parts) > 1 else ""
        out.append(fields)
    return out


def parse_vcf_text(text: str) -> list[tuple[str | None, str]]:
    lines = text.splitlines()
    meta = [ln for ln in lines if ln.startswith("##")]
    fmt = _csq_format(meta)
    body = [ln for ln in lines if ln and not ln.startswith("##")]
    if not body:
        return []
    header = body[0]
    rows = body[1:] if header.startswith("#CHROM") or header.startswith("CHROM") else body
    out: list[tuple[str | None, str]] = []
    for i, line in enumerate(rows, start=1):
        cols = line.split("\t") if "\t" in line else line.split()
        if len(cols) < 5:
            out.append((f"vcf-{i}", line.strip() or f"unparsed-row-{i}"))
            continue
        chrom, pos, vid, ref, alt_blob = cols[0], cols[1], cols[2], cols[3], cols[4]
        info = cols[7] if len(cols) > 7 else ""
        ident = None if vid in {".", ""} else vid
        alts = [a for a in alt_blob.split(",") if a]
        records = _csq_records(info, fmt)
        for j, alt in enumerate(alts):
            rid = ident or f"vcf-{i}"
            if len(alts) > 1:
                rid = f"{rid}/alt{j + 1}"
            allele_csq = [
                rec
                for rec in records
                if not rec.get("Allele") or rec.get("Allele") in {alt, alt.upper(), alt.lower()}
            ] or records
            mapped = None
            other = None
            for rec in allele_csq:
                consequence = rec.get("Consequence") or rec.get("Annotation") or ""
                symbol = rec.get("SYMBOL") or rec.get("Gene_Name") or ""
                hgvs_p = rec.get("HGVSp") or rec.get("HGVS.p") or ""
                if "missense" in consequence.lower():
                    mut = _from_hgvs_p(hgvs_p)
                    if SYMBOL.match(symbol) and mut:
                        mapped = f"{symbol} {mut}"
                        break
                elif consequence:
                    other = _non_missense_label(consequence)
            if mapped:
                out.append((rid, mapped))
                continue
            if other:
                out.append((rid, f"UNSUPPORTED {other} {chrom}:{pos} {ref}>{alt}"))
                continue
            chrom_n = chrom.replace("chr", "").replace("CHR", "")
            if len(ref) == 1 and len(alt) == 1 and ref.isalpha() and alt.isalpha():
                out.append((rid, f"chr{chrom_n}:{pos}{ref[0]}>{alt[0]}"))
            else:
                out.append((rid, f"UNSUPPORTED {chrom_n}:{pos} {ref}>{alt}"))
    return out


def looks_like_maf(text: str) -> bool:
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        header = line.lower()
        return "hugo_symbol" in header and ("hgvsp" in header or "amino_acid" in header or "variant_classification" in header)
    return False


def parse_maf_text(text: str) -> list[tuple[str | None, str]]:
    import csv
    from io import StringIO

    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    reader = csv.DictReader(StringIO("\n".join(lines)), delimiter="\t" if "\t" in lines[0] else ",")
    out: list[tuple[str | None, str]] = []
    for i, row in enumerate(reader, start=1):
        lower = {str(k).strip().lower(): v for k, v in row.items() if k}
        gene = (lower.get("hugo_symbol") or lower.get("gene") or "").strip()
        klass = (lower.get("variant_classification") or lower.get("consequence") or "").lower()
        ident = (lower.get("tumor_sample_barcode") or lower.get("input_id") or "").strip() or f"maf-{i}"
        hgvs = lower.get("hgvsp_short") or lower.get("hgvsp") or lower.get("amino_acid_change") or ""
        vtype = (lower.get("variant_type") or "").upper()
        if "missense" not in klass and vtype not in {"SNP", "SNV", ""}:
            out.append((ident, f"UNSUPPORTED {klass or vtype or 'non_missense'} {gene} {hgvs}".strip()))
            continue
        if "missense" not in klass and klass and "snp" not in klass and "missense" not in klass:
            if any(x in klass for x in ("frame", "splice", "nonsense", "stop", "insert", "delet", "silent", "utr", "intron", "rna")):
                out.append((ident, f"UNSUPPORTED {klass} {gene} {hgvs}".strip()))
                continue
        mut = _from_hgvs_p(hgvs) if hgvs else None
        if SYMBOL.match(gene) and mut:
            out.append((ident, f"{gene} {mut}"))
            continue
        chrom = (lower.get("chromosome") or "").replace("chr", "")
        pos = lower.get("start_position") or lower.get("start") or ""
        ref = lower.get("reference_allele") or ""
        alt = lower.get("tumor_seq_allele2") or lower.get("alt") or ""
        if chrom and pos and len(ref) == 1 and len(alt) == 1:
            out.append((ident, f"chr{chrom}:{pos}{ref}>{alt}"))
        else:
            out.append((ident, f"UNSUPPORTED maf-row {gene} {hgvs or vtype}".strip()))
    return out


def parse_vcf_path(path: Path) -> list[tuple[str | None, str]]:
    return parse_vcf_text(path.read_text(encoding="utf-8"))


def parse_maf_path(path: Path) -> list[tuple[str | None, str]]:
    return parse_maf_text(path.read_text(encoding="utf-8"))
