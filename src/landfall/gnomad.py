"""Parse gnomAD GraphQL payloads and gene-window VCF slices. AF is ac/an, never invented."""

from __future__ import annotations

from typing import Any

CONTINENTAL = {"afr", "ami", "amr", "asj", "eas", "fin", "mid", "nfe", "remaining", "sas"}


def variant_id(chrom: str, pos: int, ref: str, alt: str) -> str:
    chrom = str(chrom).removeprefix("chr")
    return f"{chrom}-{int(pos)}-{ref.upper()}-{alt.upper()}"


def _af(ac: Any, an: Any) -> float | None:
    try:
        ac_i = int(ac)
        an_i = int(an)
    except (TypeError, ValueError):
        return None
    if an_i <= 0:
        return None
    return ac_i / an_i


def compact_counts(block: dict[str, Any] | None) -> dict[str, Any] | None:
    if not block:
        return None
    ac, an = block.get("ac"), block.get("an")
    pops = []
    for row in block.get("populations") or []:
        pid = str(row.get("id") or "")
        if pid not in CONTINENTAL:
            continue
        af = _af(row.get("ac"), row.get("an"))
        pops.append({"id": pid, "ac": row.get("ac"), "an": row.get("an"), "af": af})
    pops.sort(key=lambda r: (-(r["af"] or 0), r["id"]))
    return {
        "ac": ac,
        "an": an,
        "af": _af(ac, an),
        "filters": list(block.get("filters") or []),
        "populations": pops,
    }


def from_graphql_variant(payload: dict[str, Any], *, variant_id_query: str, dataset: str) -> dict[str, Any]:
    errors = payload.get("errors") or []
    data = (payload.get("data") or {}).get("variant")
    if not data:
        msg = errors[0].get("message") if errors else "variant missing"
        return {
            "variant_id": variant_id_query,
            "dataset": dataset,
            "found": False,
            "error": msg,
            "exome": None,
            "genome": None,
            "chosen": None,
        }
    exome = compact_counts(data.get("exome"))
    genome = compact_counts(data.get("genome"))
    chosen = "genome" if genome and genome.get("an") else "exome" if exome and exome.get("an") else None
    return {
        "variant_id": data.get("variant_id") or variant_id_query,
        "dataset": dataset,
        "found": True,
        "error": None,
        "exome": exome,
        "genome": genome,
        "chosen": chosen,
    }


def from_graphql_constraint(payload: dict[str, Any], symbol: str) -> dict[str, Any]:
    errors = payload.get("errors") or []
    gene = (payload.get("data") or {}).get("gene") or {}
    raw = gene.get("gnomad_constraint")
    if not raw:
        return {
            "symbol": symbol,
            "gene_id": gene.get("gene_id"),
            "found": False,
            "error": errors[0].get("message") if errors else "constraint missing",
        }
    keep = (
        "exp_lof",
        "obs_lof",
        "oe_lof",
        "oe_lof_lower",
        "oe_lof_upper",
        "lof_z",
        "mis_z",
        "pLI",
    )
    out = {k: raw.get(k) for k in keep if k in raw}
    return {"symbol": symbol, "gene_id": gene.get("gene_id"), "found": True, "error": None, **out}


# gnomAD v4.1 exome VEP column order (used if the VCF header is not in the Range slice).
GNOMAD_V4_VEP_FIELDS = (
    "Allele",
    "Consequence",
    "IMPACT",
    "SYMBOL",
    "Gene",
    "Feature_type",
    "Feature",
    "BIOTYPE",
    "EXON",
    "INTRON",
    "HGVSc",
    "HGVSp",
    "cDNA_position",
    "CDS_position",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "ALLELE_NUM",
    "DISTANCE",
    "STRAND",
    "VARIANT_CLASS",
    "MINIMISED",
    "SYMBOL_SOURCE",
    "HGNC_ID",
    "CANONICAL",
    "TSL",
    "APPRIS",
    "CCDS",
    "ENSP",
    "SWISSPROT",
    "TREMBL",
    "UNIPARC",
    "GENE_PHENO",
    "SIFT",
    "PolyPhen",
    "DOMAINS",
    "HGVS_OFFSET",
    "MOTIF_NAME",
    "MOTIF_POS",
    "HIGH_INF_POS",
    "MOTIF_SCORE_CHANGE",
    "LoF",
    "LoF_filter",
    "LoF_flags",
    "LoF_info",
    "MANE_SELECT",
    "MANE_PLUS_CLINICAL",
)

STRIP_CAP = 250


def parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in info.split(";"):
        if not part:
            continue
        if "=" in part:
            key, val = part.split("=", 1)
            out[key] = val
        else:
            out[part] = "true"
    return out


def parse_vep_format_from_header(header_text: str) -> tuple[str, ...]:
    for line in header_text.splitlines():
        if not line.startswith("##INFO=<ID=vep") and not line.startswith("##INFO=<ID=CSQ"):
            continue
        if "Format:" not in line:
            continue
        fmt = line.split("Format:", 1)[1]
        fmt = fmt.strip().strip('"').rstrip(">").strip().strip('"')
        fields = tuple(p.strip() for p in fmt.split("|") if p.strip())
        if fields:
            return fields
    return GNOMAD_V4_VEP_FIELDS


def _first_int(text: str | None) -> int | None:
    if not text or text in {".", "-"}:
        return None
    digits = []
    for ch in text:
        if ch.isdigit():
            digits.append(ch)
        elif digits:
            break
    if not digits:
        return None
    return int("".join(digits))


def _nth_csv(text: str | None, index: int) -> str | None:
    if text is None or text == "":
        return None
    parts = text.split(",")
    if index < 0 or index >= len(parts):
        return parts[0] if parts else None
    return parts[index]


def _as_int(text: str | None) -> int | None:
    if text is None or text in {"", ".", "true"}:
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def pick_vep(
    vep_blob: str | None,
    *,
    symbol: str,
    mane_id: str | None,
    fields: tuple[str, ...] = GNOMAD_V4_VEP_FIELDS,
    allele: str | None = None,
) -> dict[str, str] | None:
    if not vep_blob:
        return None
    rows: list[dict[str, str]] = []
    for ann in vep_blob.split(","):
        cols = ann.split("|")
        row = {fields[i]: cols[i] if i < len(cols) else "" for i in range(len(fields))}
        rows.append(row)
    if allele:
        matched = [r for r in rows if r.get("Allele") in {allele, ""}]
        if matched:
            rows = matched

    def usable(row: dict[str, str]) -> bool:
        return bool(_first_int(row.get("Protein_position")))

    if mane_id:
        for row in rows:
            if row.get("Feature") == mane_id and usable(row):
                return row
    for row in rows:
        if row.get("SYMBOL") == symbol and row.get("CANONICAL") == "YES" and usable(row):
            return row
    for row in rows:
        if row.get("SYMBOL") == symbol and usable(row):
            return row
    return None


def parse_vcf_sites(
    text: str,
    *,
    symbol: str,
    mane_id: str | None,
    chrom: str,
    start: int,
    end: int,
    fields: tuple[str, ...] = GNOMAD_V4_VEP_FIELDS,
) -> list[dict[str, Any]]:
    want = str(chrom).removeprefix("chr")
    sites: list[dict[str, Any]] = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 8:
            continue
        rec_chrom, pos_s, _vid, ref, alt_blob, _qual, filt, info_s = cols[:8]
        if rec_chrom.removeprefix("chr") != want:
            continue
        try:
            pos = int(pos_s)
        except ValueError:
            continue
        if pos < start or pos > end:
            continue
        alts = alt_blob.split(",")
        info = parse_info(info_s)
        vep_blob = info.get("vep") or info.get("CSQ")
        for alt_i, alt in enumerate(alts):
            ac = _as_int(_nth_csv(info.get("AC"), alt_i))
            an = _as_int(info.get("AN"))
            nhomalt = _as_int(_nth_csv(info.get("nhomalt"), alt_i))
            vep = pick_vep(vep_blob, symbol=symbol, mane_id=mane_id, fields=fields, allele=alt)
            protein_pos = _first_int((vep or {}).get("Protein_position"))
            sites.append(
                {
                    "chrom": rec_chrom.removeprefix("chr"),
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "variant_id": variant_id(rec_chrom, pos, ref, alt),
                    "filter": filt,
                    "ac": ac,
                    "an": an,
                    "af": _af(ac, an),
                    "nhomalt": nhomalt,
                    "protein_pos": protein_pos,
                    "consequence": (vep or {}).get("Consequence") or None,
                    "transcript_id": (vep or {}).get("Feature") or None,
                    "hgvs_p": (vep or {}).get("HGVSp") or None,
                }
            )
    return sites


def _site_point(site: dict[str, Any]) -> dict[str, Any]:
    return {
        "protein_pos": site.get("protein_pos"),
        "variant_id": site.get("variant_id"),
        "pos": site.get("pos"),
        "ref": site.get("ref"),
        "alt": site.get("alt"),
        "ac": site.get("ac"),
        "an": site.get("an"),
        "af": site.get("af"),
        "filter": site.get("filter"),
        "nhomalt": site.get("nhomalt"),
        "consequence": site.get("consequence"),
        "transcript_id": site.get("transcript_id"),
    }


def _even_sample(rows: list[dict[str, Any]], n: int) -> list[dict[str, Any]]:
    if n <= 0:
        return []
    if n >= len(rows):
        return list(rows)
    if n == 1:
        return [rows[len(rows) // 2]]
    picked: list[dict[str, Any]] = []
    seen: set[int] = set()
    for i in range(n):
        idx = round(i * (len(rows) - 1) / (n - 1))
        row = rows[idx]
        pos = row["protein_pos"]
        if pos in seen:
            continue
        seen.add(pos)
        picked.append(row)
    return picked


def compact_strip(
    sites: list[dict[str, Any]],
    *,
    cap: int = STRIP_CAP,
    keep_variant_ids: set[str] | None = None,
) -> list[dict[str, Any]]:
    """One point per UniProt position, spaced along the protein. Rare demo SNVs are kept."""
    by_pos: dict[int, dict[str, Any]] = {}
    keep_ids = set(keep_variant_ids or [])
    for site in sites:
        pos = site.get("protein_pos")
        if not isinstance(pos, int) or pos <= 0:
            continue
        point = _site_point(site)
        prev = by_pos.get(pos)
        if site.get("variant_id") in keep_ids:
            by_pos[pos] = point
            continue
        if prev is None or (prev.get("variant_id") not in keep_ids and (site.get("af") or 0) > (prev.get("af") or 0)):
            by_pos[pos] = point
    rows = list(by_pos.values())
    must = [r for r in rows if r.get("variant_id") in keep_ids]
    rest = [r for r in rows if r.get("variant_id") not in keep_ids]
    rest.sort(key=lambda r: r["protein_pos"])
    budget = max(0, cap - len(must))
    sampled = must + _even_sample(rest, budget)
    sampled.sort(key=lambda r: r["protein_pos"])
    return sampled[:cap]
