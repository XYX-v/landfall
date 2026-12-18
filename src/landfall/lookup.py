"""Resolve a query against demo-data and assemble a compact payload."""

from __future__ import annotations

from dataclasses import asdict
from typing import Any

from landfall.catalog import (
    canonical_symbol,
    gene_bundle,
    gene_symbols,
    index,
    l1_scores,
    l2_scores,
    queries,
    relative_source,
)
from landfall.panel import panel_canonical, panel_coverage, panel_l1_scores, panel_l2_scores
from landfall.parse import ParsedQuery, parse_query

DISCLAIMER = "research/teaching only; not for clinical decision-making"
ANNOTATION_SCHEMA = "landfall.annotation.v1"
ANNOTATION_RELEASE = "2026.12"


def _parsed_dict(parsed: ParsedQuery) -> dict[str, Any]:
    return asdict(parsed)


def _chrom(value: str | None) -> str | None:
    if not value:
        return None
    text = str(value).upper().replace("CHR", "")
    if text == "MT":
        return "M"
    return text


def _match_gene_aa(row: dict[str, Any], parsed: ParsedQuery) -> bool:
    p = row.get("parsed") or {}
    gene = canonical_symbol(str(p.get("gene") or row.get("gene") or ""))
    return (
        gene == canonical_symbol(parsed.gene or "")
        and int(p.get("aa_pos") or 0) == parsed.aa_pos
        and str(p.get("aa_ref") or "") == parsed.aa_ref
        and str(p.get("aa_alt") or "") == parsed.aa_alt
    )


def _match_genomic(row: dict[str, Any], parsed: ParsedQuery) -> bool:
    want = (_chrom(parsed.chrom), parsed.pos, parsed.ref, parsed.alt)
    p = row.get("parsed") or {}
    if p.get("kind") == "genomic":
        got = (_chrom(p.get("chrom")), p.get("pos"), p.get("ref"), p.get("alt"))
        if got == want:
            return True
    for cons in row.get("consequences") or []:
        got = (_chrom(cons.get("chrom")), cons.get("pos"), cons.get("ref"), cons.get("alt"))
        if got == want:
            return True
    return False


def _match_hgvs_c(row: dict[str, Any], parsed: ParsedQuery) -> bool:
    want_tx = (parsed.transcript or "").split(".")[0].upper()
    for cons in row.get("consequences") or []:
        tx = str(cons.get("transcript_id") or "").split(".")[0].upper()
        hgvs = str(cons.get("hgvs_c") or "").upper().replace(" ", "")
        if tx == want_tx and parsed.ref and parsed.alt and parsed.pos is not None:
            needle = f":C.{parsed.pos}{parsed.ref}>{parsed.alt}"
            if needle in hgvs.replace(" ", ""):
                return True
    p = row.get("parsed") or {}
    if p.get("kind") == "hgvs_c":
        tx = str(p.get("transcript") or "").split(".")[0].upper()
        return tx == want_tx and p.get("pos") == parsed.pos and p.get("ref") == parsed.ref and p.get("alt") == parsed.alt
    return False


def _match_clinvar(row: dict[str, Any], parsed: ParsedQuery) -> bool:
    want = (parsed.clinvar_id or "").upper().replace(" ", "")
    if not want:
        return False
    for hit in row.get("clinvar_at_site") or []:
        got = str(hit.get("clinvar_id") or "").upper().replace(" ", "")
        if got == want or got.endswith(want) or want.endswith(got):
            return True
    return False


def _match_rsid(row: dict[str, Any], parsed: ParsedQuery) -> bool:
    want = (parsed.rsid or "").lower()
    p = row.get("parsed") or {}
    if str(p.get("rsid") or "").lower() == want:
        return True
    gnomad = row.get("gnomad_at_site") or {}
    return str(gnomad.get("variant_id") or "").lower() == want


def match_demo_queries(parsed: ParsedQuery, *, root: str | None = None) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for row in queries(root):
        if parsed.kind == "gene_aa" and _match_gene_aa(row, parsed):
            hits.append(row)
        elif parsed.kind == "genomic" and _match_genomic(row, parsed):
            hits.append(row)
        elif parsed.kind == "hgvs_c" and _match_hgvs_c(row, parsed):
            hits.append(row)
        elif parsed.kind == "clinvar" and _match_clinvar(row, parsed):
            hits.append(row)
        elif parsed.kind == "rsid" and _match_rsid(row, parsed):
            hits.append(row)
    return hits


def _l1_cell(
    symbol: str,
    pos: int | None,
    ref: str | None,
    alt: str | None,
    *,
    root: str | None,
    scores: dict[str, Any] | None = None,
    source: str | None = None,
) -> dict[str, Any]:
    scores = scores if scores is not None else l1_scores(symbol, root)
    if scores is None:
        return {
            "missing": True,
            "p": None,
            "model_version": None,
            "reason": "no L1 score file for this gene",
            "source": source or relative_source("l1", symbol),
        }
    cell = None
    if pos is not None and ref and alt:
        for item in scores.get("cells") or []:
            if item.get("pos") == pos and item.get("wt") == ref and item.get("alt") == alt:
                cell = item
                break
    if cell is None:
        return {
            "missing": True,
            "p": None,
            "model_version": scores.get("model_version"),
            "reason": "this missense is not in the precomputed L1 table",
            "source": source or relative_source("l1", symbol),
            "note": scores.get("note"),
        }
    return {
        "missing": False,
        "p": cell.get("p_gbdt"),
        "protein_pos": cell.get("pos"),
        "aa_ref": cell.get("wt"),
        "aa_alt": cell.get("alt"),
        "model_version": scores.get("model_version"),
        "predictor": scores.get("predictor"),
        "source": source or relative_source("l1", symbol),
        "note": scores.get("note"),
    }


def _l2_residue(
    symbol: str,
    pos: int | None,
    *,
    root: str | None,
    scores: dict[str, Any] | None = None,
    source: str | None = None,
) -> dict[str, Any]:
    scores = scores if scores is not None else l2_scores(symbol, root)
    if scores is None:
        return {
            "missing": True,
            "p": None,
            "model_version": None,
            "reason": "no L2 score file for this gene",
            "source": source or relative_source("l2", symbol),
        }
    raw_missing = scores.get("missing")
    missing_pos = raw_missing if isinstance(raw_missing, list) else []
    if pos is not None and pos in missing_pos:
        return {
            "missing": True,
            "p": None,
            "protein_pos": pos,
            "model_version": scores.get("model_version"),
            "reason": "residue listed as missing in L2 scores (not filled with 0)",
            "source": source or relative_source("l2", symbol),
            "note": scores.get("note"),
        }
    hit = None
    if pos is not None:
        for item in scores.get("residues") or []:
            if item.get("pos") == pos:
                hit = item
                break
    if hit is None:
        return {
            "missing": True,
            "p": None,
            "protein_pos": pos,
            "model_version": scores.get("model_version"),
            "reason": "this residue is not in the precomputed L2 table",
            "source": source or relative_source("l2", symbol),
            "note": scores.get("note"),
        }
    return {
        "missing": False,
        "p": hit.get("p_gbdt"),
        "protein_pos": hit.get("pos"),
        "model_version": scores.get("model_version"),
        "predictor": scores.get("predictor"),
        "source": source or relative_source("l2", symbol),
        "note": scores.get("note"),
        "not_a_pocket_location": True,
    }


def _compact_consequences(row: dict[str, Any]) -> list[dict[str, Any]]:
    out = []
    for cons in row.get("consequences") or []:
        out.append(
            {
                "transcript_id": cons.get("transcript_id"),
                "is_mane": cons.get("is_mane"),
                "hgvs_c": cons.get("hgvs_c"),
                "hgvs_p": cons.get("hgvs_p"),
                "so_term": cons.get("so_term"),
                "in_cds": cons.get("in_cds"),
                "protein_pos": cons.get("protein_pos"),
                "aa_ref": cons.get("aa_ref"),
                "aa_alt": cons.get("aa_alt"),
                "chrom": cons.get("chrom"),
                "pos": cons.get("pos"),
                "ref": cons.get("ref"),
                "alt": cons.get("alt"),
            }
        )
    return out


def _pockets(bundle: dict[str, Any] | None, pos: int | None) -> dict[str, Any]:
    if not bundle:
        return {}
    structure = bundle.get("structure") or {}
    experimental = (structure.get("experimental") or {}).get("pockets") or {}
    exp_hits = []
    for pocket in experimental.get("pockets") or []:
        mut = pocket.get("mutation") or {}
        if pos is not None and mut.get("uniprot_pos") not in (None, pos):
            continue
        exp_hits.append(
            {
                "comp_id": pocket.get("comp_id"),
                "in_pocket": mut.get("in_pocket"),
                "min_dist_to_ligand": mut.get("min_dist_to_ligand"),
                "n_residues": pocket.get("n_residues"),
            }
        )
    predicted = structure.get("predicted") or {}

    def _tool(name: str) -> dict[str, Any]:
        block = predicted.get(name) or {}
        return {
            "status": block.get("status"),
            "n_pockets": block.get("n_pockets"),
            "model_version": block.get("model_version"),
            "note": block.get("note"),
        }

    return {
        "experimental": exp_hits,
        "fpocket": _tool("fpocket"),
        "p2rank": _tool("p2rank"),
        "landfall": {
            **_tool("landfall"),
            "not_a_pocket_location": True,
        },
    }


def _l3_impacts(bundle: dict[str, Any] | None, aa: str | None) -> dict[str, Any]:
    if not bundle:
        return {"missing": True, "impacts": []}
    models = (bundle.get("models") or {}).get("l3") or {}
    chembl = bundle.get("chembl") or {}
    rows = []
    for item in chembl.get("impacts") or []:
        if aa and item.get("mutation") and item.get("mutation") != aa:
            continue
        rows.append(
            {
                "chembl_id": item.get("chembl_id"),
                "mutation": item.get("mutation"),
                "standard_type": item.get("standard_type"),
                "wt_pchembl": item.get("wt_pchembl"),
                "mut_pchembl": item.get("mut_pchembl"),
                "delta_pchembl": item.get("delta_pchembl"),
                "y": item.get("y"),
                "source": item.get("source"),
                "predictor": item.get("predictor"),
            }
        )
    return {
        "missing": False,
        "model_version": models.get("model_version"),
        "predictor": models.get("predictor"),
        "split": models.get("split"),
        "n_impacts": models.get("n_impacts"),
        "note": models.get("note"),
        "impacts": rows,
        "chembl_release": chembl.get("release"),
        "license": chembl.get("license"),
    }


def _candidate(row: dict[str, Any]) -> dict[str, Any]:
    p = row.get("parsed") or {}
    return {
        "query": row.get("query"),
        "gene": row.get("gene") or p.get("gene"),
        "protein_pos": p.get("aa_pos"),
        "aa_ref": p.get("aa_ref"),
        "aa_alt": p.get("aa_alt"),
        "status": row.get("status"),
    }


def _gnomad_compact(block: dict[str, Any] | None) -> dict[str, Any] | None:
    if not block:
        return None
    chosen = block.get("chosen")
    counts = block.get(chosen) if chosen in ("exome", "genome") else None
    pops = None
    if isinstance(counts, dict):
        pops = [
            {"id": p.get("id"), "af": p.get("af"), "ac": p.get("ac"), "an": p.get("an")}
            for p in counts.get("populations") or []
            if p.get("id")
        ]
        counts = {k: counts.get(k) for k in ("af", "ac", "an") if k in counts}
    return {
        "found": block.get("found"),
        "variant_id": block.get("variant_id"),
        "dataset": block.get("dataset"),
        "chosen": chosen,
        "counts": counts,
        "populations": pops,
        "error": block.get("error"),
    }


def _variant_key(ref: Any, pos: Any, alt: Any) -> str | None:
    if ref and pos is not None and alt:
        return f"{ref}{pos}{alt}"
    return None


def _am_names_substitution(block: dict[str, Any] | None, key: str | None, pos: Any, alt: Any) -> bool:
    if not isinstance(block, dict) or not key:
        return False
    pv = str(block.get("protein_variant") or "").replace("p.", "")
    if pv == key:
        return True
    return block.get("protein_pos") == pos and str(block.get("aa_alt") or "") == str(alt or "")


def _alphamissense_for(
    row: dict[str, Any],
    bundle: dict[str, Any] | None,
    *,
    pos: Any,
    ref: Any,
    alt: Any,
    catalog_hit: bool,
) -> dict[str, Any]:
    """Never reuse another substitution's AlphaMissense (e.g. V600E for V600K)."""
    key = _variant_key(ref, pos, alt)
    site = row.get("alphamissense_at_site")
    if catalog_hit:
        if isinstance(site, dict):
            return site
        return {"found": False, "missing": True, "protein_pos": pos, "protein_variant": key}
    am = (bundle or {}).get("alphamissense") or {}
    at_query = am.get("at_query")
    if isinstance(at_query, dict) and _am_names_substitution(at_query, key, pos, alt):
        return at_query
    if key:
        for item in am.get("strip") or []:
            if isinstance(item, dict) and _am_names_substitution(item, key, pos, alt):
                return {**item, "found": True, "source": "strip"}
    sat = am.get("saturation") or {}
    aas = sat.get("amino_acids") or ""
    scores = sat.get("scores")
    if key and pos and alt and isinstance(aas, str) and isinstance(scores, list):
        try:
            col = aas.index(str(alt))
            cell = scores[int(pos) - 1][col]
        except (ValueError, IndexError, TypeError):
            cell = None
        if cell is not None:
            return {
                "found": True,
                "protein_pos": pos,
                "protein_variant": key,
                "am_pathogenicity": cell,
                "source": "saturation",
            }
    return {"found": False, "missing": True, "protein_pos": pos, "protein_variant": key}


def variant_payload(
    row: dict[str, Any],
    parsed: ParsedQuery,
    *,
    root: str | None = None,
    catalog_hit: bool,
) -> dict[str, Any]:
    p = row.get("parsed") or {}
    gene = canonical_symbol(str(row.get("gene") or p.get("gene") or parsed.gene or ""), root)
    pos = p.get("aa_pos") if p.get("aa_pos") is not None else parsed.aa_pos
    ref = p.get("aa_ref") or parsed.aa_ref
    alt = p.get("aa_alt") or parsed.aa_alt
    bundle = gene_bundle(gene, root) if gene else None
    aa = f"{ref}{pos}{alt}" if ref and pos is not None and alt else None
    payload: dict[str, Any] = {
        "disclaimer": DISCLAIMER,
        "status": "resolved" if catalog_hit else "scored",
        "query": parsed.raw,
        "parsed": _parsed_dict(parsed),
        "gene": gene,
        "uniprot": (bundle or {}).get("uniprot", {}).get("accession") if bundle else None,
        "assembly": (bundle or {}).get("assembly") or index(root).get("assembly"),
        "active_transcript_id": row.get("active_transcript_id"),
        "coord_lock": row.get("coord_lock"),
        "mapping_note": row.get("mapping_note"),
        "consequences": _compact_consequences(row),
        "l1": _l1_cell(gene, pos, ref, alt, root=root) if gene else {"missing": True, "p": None},
        "l2": _l2_residue(gene, pos, root=root) if gene else {"missing": True, "p": None},
        "l3": _l3_impacts(bundle, aa),
        "alphamissense": _alphamissense_for(row, bundle, pos=pos, ref=ref, alt=alt, catalog_hit=catalog_hit),
        "gnomad": _gnomad_compact(row.get("gnomad_at_site")),
        "clinvar": row.get("clinvar_at_site") or [],
        "pockets": _pockets(bundle, pos),
        "sources": {
            "queries": relative_source("queries") if catalog_hit else None,
            "gene": relative_source("gene", gene) if gene else None,
            "l1": relative_source("l1", gene) if gene else None,
            "l2": relative_source("l2", gene) if gene else None,
        },
    }
    if not catalog_hit:
        payload["note"] = (
            "Not in the curated demo query list; L1/L2 come from precomputed score tables only. "
            "Consequences, ClinVar, gnomAD, and coordinate lock are omitted unless a demo query matches."
        )
    return payload


def panel_variant_payload(parsed: ParsedQuery, gene: str) -> dict[str, Any]:
    pos, ref, alt = parsed.aa_pos, parsed.aa_ref, parsed.aa_alt
    l1 = panel_l1_scores(gene)
    l2 = panel_l2_scores(gene)
    return {
        "disclaimer": DISCLAIMER,
        "status": "scored",
        "query": parsed.raw,
        "parsed": _parsed_dict(parsed),
        "gene": gene,
        "l1": _l1_cell(
            gene,
            pos,
            ref,
            alt,
            root=None,
            scores=l1,
            source=f"results/panel_scores/l1_{gene}.json",
        ),
        "l2": _l2_residue(
            gene,
            pos,
            root=None,
            scores=l2,
            source=f"results/panel_scores/l2_{gene}.json",
        ),
        "l3": {"missing": True, "impacts": [], "reason": "no ChEMBL bundle for panel-only genes"},
        "alphamissense": {"found": False, "missing": True, "protein_pos": pos, "protein_variant": _variant_key(ref, pos, alt)},
        "gnomad": None,
        "clinvar": [],
        "pockets": {},
        "model_domain": "panel",
        "note": (
            "Panel precompute only (results/panel_scores). No atlas 3D page, ClinVar, or AlphaMissense "
            "unless a demo record matches. Missing stays missing."
        ),
    }


def lookup(raw: str, *, root: str | None = None, scope: str = "demo") -> dict[str, Any]:
    if str(raw).lstrip().upper().startswith("UNSUPPORTED"):
        return {
            "disclaimer": DISCLAIMER,
            "status": "unrecognized",
            "query": raw,
            "error": "non-missense or unmapped VCF row; not dropped silently",
        }
    try:
        parsed = parse_query(raw)
    except ValueError as exc:
        return {
            "disclaimer": DISCLAIMER,
            "status": "unrecognized",
            "query": raw,
            "error": str(exc),
        }
    hits = match_demo_queries(parsed, root=root)
    if len(hits) > 1:
        return {
            "disclaimer": DISCLAIMER,
            "status": "ambiguous",
            "query": raw,
            "parsed": _parsed_dict(parsed),
            "candidates": [_candidate(row) for row in hits],
        }
    if len(hits) == 1:
        return variant_payload(hits[0], parsed, root=root, catalog_hit=True)

    if parsed.kind == "gene_aa":
        gene = canonical_symbol(parsed.gene or "", root)
        if gene:
            synthetic = {
                "query": raw,
                "parsed": _parsed_dict(parsed),
                "gene": gene,
                "status": "scored",
                "consequences": [],
                "coord_lock": None,
            }
            return variant_payload(synthetic, parsed, root=root, catalog_hit=False)
        if scope == "panel":
            panel_gene = panel_canonical(parsed.gene or "")
            if panel_gene:
                return panel_variant_payload(parsed, panel_gene)
        return {
            "disclaimer": DISCLAIMER,
            "status": "not_in_demo",
            "query": raw,
            "parsed": _parsed_dict(parsed),
            "error": "gene is not in the demo set; scores are not computed here"
            + ("" if scope == "panel" else "; pass --scope panel for the 250-gene L1/L2 tables"),
            "demo_genes": gene_symbols(root),
        }

    return {
        "disclaimer": DISCLAIMER,
        "status": "not_in_demo",
        "query": raw,
        "parsed": _parsed_dict(parsed),
        "error": "this query kind is only resolved when it matches a curated demo query",
        "demo_queries": [row.get("query") for row in queries(root)],
    }


def _score_cell(
    *,
    value: Any,
    available: bool,
    model: str | None = None,
    reason: str | None = None,
) -> dict[str, Any]:
    cell: dict[str, Any] = {
        "value": value if available else None,
        "available": bool(available),
    }
    if model:
        cell["model"] = model
    if not available:
        cell["reason"] = reason or "missing"
    return cell


def _am_cell(am: Any) -> dict[str, Any]:
    if not isinstance(am, dict):
        return _score_cell(value=None, available=False, reason="AlphaMissense block missing")
    value = am.get("am_pathogenicity")
    found = am.get("found") is True and value is not None and am.get("missing") is not True
    if found:
        return _score_cell(value=value, available=True)
    return _score_cell(
        value=None,
        available=False,
        reason="AlphaMissense not recorded for this substitution",
    )


def _layer_cell(block: Any, *, empty_reason: str) -> dict[str, Any]:
    if not isinstance(block, dict):
        return _score_cell(value=None, available=False, reason=empty_reason)
    missing = block.get("missing") is True or block.get("p") is None
    if missing:
        return _score_cell(
            value=None,
            available=False,
            model=block.get("model_version"),
            reason=block.get("reason") or empty_reason,
        )
    return _score_cell(value=block.get("p"), available=True, model=block.get("model_version"))


def _l3_cell(block: Any) -> dict[str, Any]:
    if not isinstance(block, dict):
        return _score_cell(value=None, available=False, reason="no L3 block")
    impacts = block.get("impacts") or []
    if impacts:
        return _score_cell(
            value=len(impacts),
            available=True,
            model=block.get("model_version"),
        )
    return _score_cell(
        value=None,
        available=False,
        model=block.get("model_version"),
        reason=block.get("note") or "no ChEMBL impact pairs for this mutation",
    )


def _clinvar_summary(rows: Any) -> str | None:
    if not isinstance(rows, list) or not rows:
        return None
    first = rows[0] if isinstance(rows[0], dict) else {}
    label = first.get("clnsig") or first.get("clinical_significance") or first.get("clinvar_id")
    if not label:
        return f"{len(rows)} ClinVar row(s)"
    if len(rows) == 1:
        return str(label)
    return f"{label} (+{len(rows) - 1})"


def _gnomad_af(block: Any) -> float | None:
    if not isinstance(block, dict):
        return None
    counts = block.get("counts")
    if isinstance(counts, dict) and counts.get("af") is not None:
        return counts.get("af")
    return None


def _structure_summary(result: dict[str, Any], *, catalog_hit: bool) -> str | None:
    if not catalog_hit:
        return None
    lock = result.get("coord_lock") or {}
    pockets = result.get("pockets") or {}
    experimental = pockets.get("experimental") if isinstance(pockets, dict) else None
    bits = []
    if isinstance(lock, dict) and lock.get("structure"):
        bits.append(str(lock.get("structure")))
    if isinstance(experimental, list) and experimental:
        bits.append(f"{len(experimental)} experimental pocket(s)")
    return "; ".join(bits) if bits else None


def _annotation_status(
    result: dict[str, Any],
    *,
    catalog_hit: bool,
    l1: dict[str, Any],
    am: dict[str, Any],
    l2: dict[str, Any],
) -> tuple[str, str | None]:
    lookup_status = result.get("status")
    if lookup_status == "unrecognized":
        return "unsupported", result.get("error") or "unrecognized query"
    if lookup_status == "not_in_demo":
        return "unsupported", result.get("error") or "outside the demo gene/query set"
    if lookup_status == "ambiguous":
        return "ambiguous", "multiple demo records match; pick one candidate"
    if lookup_status == "missing_scores":
        return "missing", result.get("error") or "score file missing"
    missing = [name for name, cell in (("l1", l1), ("am", am), ("l2", l2)) if not cell.get("available")]
    if not catalog_hit:
        note = result.get("note") or "not in the curated demo query list; L1/L2 from precomputed tables only"
        if missing:
            return "partial", f"{note}; missing {', '.join(missing)}"
        return "partial", note
    if missing:
        return "partial", "missing " + ", ".join(missing)
    return "ok", None


def _normalize_annotate_items(
    raws: list[Any],
) -> list[tuple[str | None, str]]:
    items: list[tuple[str | None, str]] = []
    for item in raws:
        if isinstance(item, str):
            items.append((None, item))
        elif isinstance(item, dict):
            query = item.get("query") or item.get("q") or ""
            ident = item.get("input_id") or item.get("id")
            items.append((None if ident in (None, "") else str(ident), str(query)))
        elif isinstance(item, (tuple, list)) and len(item) >= 2:
            ident, query = item[0], item[1]
            items.append((None if ident in (None, "") else str(ident), str(query)))
        else:
            items.append((None, str(item)))
    return items


def annotate_one(
    raw: str,
    *,
    root: str | None = None,
    input_id: str | None = None,
    scope: str = "demo",
) -> dict[str, Any]:
    result = lookup(raw, root=root, scope=scope)
    l1_raw = result.get("l1") if isinstance(result.get("l1"), dict) else {}
    l2_raw = result.get("l2") if isinstance(result.get("l2"), dict) else {}
    parsed = result.get("parsed") if isinstance(result.get("parsed"), dict) else {}
    lookup_status = result.get("status")
    catalog_hit = lookup_status == "resolved"
    gene = result.get("gene") or parsed.get("gene")
    pos = parsed.get("aa_pos") or (l1_raw.get("protein_pos") if l1_raw else None)
    ref = parsed.get("aa_ref") or (l1_raw.get("aa_ref") if l1_raw else None)
    alt = parsed.get("aa_alt") or (l1_raw.get("aa_alt") if l1_raw else None)
    mutation = f"{ref}{pos}{alt}" if ref and pos is not None and alt else None
    l1 = _layer_cell(l1_raw, empty_reason="L1 not available for this query")
    l2 = _layer_cell(l2_raw, empty_reason="L2 not available for this query")
    am = _am_cell(result.get("alphamissense"))
    l3 = _l3_cell(result.get("l3"))
    status, reason = _annotation_status(result, catalog_hit=catalog_hit, l1=l1, am=am, l2=l2)
    detail_href = f"#/v/{gene}/{mutation}" if catalog_hit and gene and mutation else None
    transcript = result.get("active_transcript_id") if catalog_hit else None
    mane_cons = None
    for item in result.get("consequences") or []:
        if not isinstance(item, dict):
            continue
        if item.get("is_mane") or mane_cons is None:
            mane_cons = item
        if item.get("is_mane"):
            break
    consequence = {
        "hgvs_c": None if not mane_cons else mane_cons.get("hgvs_c"),
        "hgvs_p": None if not mane_cons else mane_cons.get("hgvs_p"),
        "protein_pos": pos,
        "in_cds": None if not mane_cons else mane_cons.get("in_cds"),
        "so_term": None if not mane_cons else mane_cons.get("so_term"),
        "reason": None if mane_cons else ("not a catalog hit" if not catalog_hit else "no consequence block"),
    }
    return {
        "schema": ANNOTATION_SCHEMA,
        "input_id": input_id,
        "query": raw,
        "status": status,
        "lookup_status": lookup_status,
        "reason": reason,
        "gene": gene,
        "mutation": mutation,
        "protein_pos": pos,
        "aa_ref": ref,
        "aa_alt": alt,
        "transcript": transcript,
        "consequence": consequence,
        "catalog_hit": catalog_hit,
        "detail_href": detail_href,
        "l1_p": l1.get("value"),
        "l1_missing": None if not l1_raw else l1_raw.get("missing"),
        "l1_model": l1.get("model"),
        "l1_reason": None if l1.get("available") else l1.get("reason"),
        "am_p": am.get("value"),
        "am_missing": not am.get("available"),
        "l2_p": l2.get("value"),
        "l2_missing": None if not l2_raw else l2_raw.get("missing"),
        "l2_model": l2.get("model"),
        "l2_reason": None if l2.get("available") else l2.get("reason"),
        "l3_available": l3.get("available"),
        "l3_reason": None if l3.get("available") else l3.get("reason"),
        "scores": {"l1": l1, "am": am, "l2": l2, "l3": l3},
        "clinvar_summary": _clinvar_summary(result.get("clinvar")),
        "gnomad_af": _gnomad_af(result.get("gnomad")),
        "structure_summary": _structure_summary(result, catalog_hit=catalog_hit),
        "evidence": {
            "clinvar": result.get("clinvar") or [],
            "gnomad": result.get("gnomad"),
            "gtex": {"available": False, "reason": "GTEx is on the gene bundle, not this annotation row"},
            "pockets": result.get("pockets") if catalog_hit else None,
            "compounds": (result.get("l3") or {}).get("impacts") if isinstance(result.get("l3"), dict) else [],
        },
        "applicability": {
            "transcript_apply": bool(transcript),
            "model_domain": result.get("model_domain") or ("panel" if not catalog_hit and scope == "panel" else "demo"),
            "catalog_hit": catalog_hit,
            "notes": [reason] if reason else [],
        },
        "sources": result.get("sources") or {},
        "candidates": result.get("candidates"),
        "error": result.get("error"),
        "disclaimer": DISCLAIMER,
        "model_domain": result.get("model_domain") or ("panel" if not catalog_hit and scope == "panel" else "demo"),
    }


def annotate_many(
    raws: list[Any],
    *,
    root: str | None = None,
    release: str | None = None,
    scope: str = "demo",
) -> dict[str, Any]:
    items = _normalize_annotate_items(raws)
    rows = []
    seen: dict[str, str] = {}
    duplicates: list[dict[str, str]] = []
    for index, (ident, query) in enumerate(items, start=1):
        row = annotate_one(query, root=root, input_id=ident or f"row-{index}", scope=scope)
        key = str(query or "").strip().upper()
        if key in seen:
            row["duplicate_of"] = seen[key]
            duplicates.append({"input_id": row["input_id"], "query": query, "duplicate_of": seen[key]})
        else:
            seen[key] = row["input_id"]
        rows.append(row)
    return {
        "schema": ANNOTATION_SCHEMA,
        "release": release or ANNOTATION_RELEASE,
        "disclaimer": DISCLAIMER,
        "scope": scope,
        "n": len(rows),
        "n_duplicates": len(duplicates),
        "duplicates": duplicates,
        "rows": rows,
    }


def coverage(*, root: str | None = None) -> dict[str, Any]:
    genes = gene_symbols(root)
    l1_ok = [g for g in genes if l1_scores(g, root) is not None]
    l2_ok = [g for g in genes if l2_scores(g, root) is not None]
    idx = index(root)
    return {
        "disclaimer": DISCLAIMER,
        "assembly": idx.get("assembly"),
        "n_genes": len(genes),
        "genes": genes,
        "n_demo_queries": len(queries(root)),
        "demo_queries": [row.get("query") for row in queries(root)],
        "l1_score_genes": l1_ok,
        "l2_score_genes": l2_ok,
        "n_l1_score_genes": len(l1_ok),
        "n_l2_score_genes": len(l2_ok),
        "note": "API/CLI only return precomputed demo-data. Missing scores are omitted, never filled with 0.",
        "panel": panel_coverage(),
    }


def l2_protein(symbol: str, *, root: str | None = None) -> dict[str, Any]:
    gene = canonical_symbol(symbol, root)
    if not gene:
        return {
            "disclaimer": DISCLAIMER,
            "status": "not_in_demo",
            "gene": symbol,
            "error": "gene is not in the demo set",
            "demo_genes": gene_symbols(root),
        }
    scores = l2_scores(gene, root)
    if scores is None:
        return {
            "disclaimer": DISCLAIMER,
            "status": "missing_scores",
            "gene": gene,
            "error": "no L2 score file",
            "p": None,
            "residues": None,
        }
    residues = []
    missing_set = set(scores.get("missing") or [])
    for item in scores.get("residues") or []:
        pos = item.get("pos")
        if pos in missing_set:
            residues.append({"pos": pos, "p": None, "missing": True})
        else:
            residues.append({"pos": pos, "p": item.get("p_gbdt"), "missing": False})
    return {
        "disclaimer": DISCLAIMER,
        "status": "ok",
        "gene": gene,
        "uniprot": scores.get("uniprot"),
        "model_version": scores.get("model_version"),
        "predictor": scores.get("predictor"),
        "n": scores.get("n"),
        "n_missing": scores.get("n_missing"),
        "residues": residues,
        "source": relative_source("l2", gene),
        "note": scores.get("note"),
        "not_a_pocket_location": True,
    }
