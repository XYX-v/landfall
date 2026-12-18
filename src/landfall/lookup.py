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
from landfall.parse import ParsedQuery, parse_query

DISCLAIMER = "research/teaching only; not for clinical decision-making"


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


def _l1_cell(symbol: str, pos: int | None, ref: str | None, alt: str | None, *, root: str | None) -> dict[str, Any]:
    scores = l1_scores(symbol, root)
    if scores is None:
        return {
            "missing": True,
            "p": None,
            "model_version": None,
            "reason": "no L1 score file for this gene",
            "source": relative_source("l1", symbol),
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
            "source": relative_source("l1", symbol),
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
        "source": relative_source("l1", symbol),
        "note": scores.get("note"),
    }


def _l2_residue(symbol: str, pos: int | None, *, root: str | None) -> dict[str, Any]:
    scores = l2_scores(symbol, root)
    if scores is None:
        return {
            "missing": True,
            "p": None,
            "model_version": None,
            "reason": "no L2 score file for this gene",
            "source": relative_source("l2", symbol),
        }
    missing_pos = scores.get("missing") or []
    if pos is not None and pos in missing_pos:
        return {
            "missing": True,
            "p": None,
            "protein_pos": pos,
            "model_version": scores.get("model_version"),
            "reason": "residue listed as missing in L2 scores (not filled with 0)",
            "source": relative_source("l2", symbol),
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
            "source": relative_source("l2", symbol),
            "note": scores.get("note"),
        }
    return {
        "missing": False,
        "p": hit.get("p_gbdt"),
        "protein_pos": hit.get("pos"),
        "model_version": scores.get("model_version"),
        "predictor": scores.get("predictor"),
        "source": relative_source("l2", symbol),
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


def lookup(raw: str, *, root: str | None = None) -> dict[str, Any]:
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
        if not gene:
            return {
                "disclaimer": DISCLAIMER,
                "status": "not_in_demo",
                "query": raw,
                "parsed": _parsed_dict(parsed),
                "error": "gene is not in the demo set; scores are not computed here",
                "demo_genes": gene_symbols(root),
            }
        synthetic = {
            "query": raw,
            "parsed": _parsed_dict(parsed),
            "gene": gene,
            "status": "scored",
            "consequences": [],
            "coord_lock": None,
        }
        return variant_payload(synthetic, parsed, root=root, catalog_hit=False)

    return {
        "disclaimer": DISCLAIMER,
        "status": "not_in_demo",
        "query": raw,
        "parsed": _parsed_dict(parsed),
        "error": "this query kind is only resolved when it matches a curated demo query",
        "demo_queries": [row.get("query") for row in queries(root)],
    }


def annotate_one(raw: str, *, root: str | None = None) -> dict[str, Any]:
    result = lookup(raw, root=root)
    l1 = result.get("l1") or {}
    l2 = result.get("l2") or {}
    parsed = result.get("parsed") or {}
    return {
        "query": raw,
        "status": result.get("status"),
        "gene": result.get("gene") or parsed.get("gene"),
        "protein_pos": parsed.get("aa_pos") or (l1.get("protein_pos") if isinstance(l1, dict) else None),
        "aa_ref": parsed.get("aa_ref") or (l1.get("aa_ref") if isinstance(l1, dict) else None),
        "aa_alt": parsed.get("aa_alt") or (l1.get("aa_alt") if isinstance(l1, dict) else None),
        "l1_p": None if not isinstance(l1, dict) or l1.get("missing") else l1.get("p"),
        "l1_missing": None if not isinstance(l1, dict) else l1.get("missing"),
        "l1_model": None if not isinstance(l1, dict) else l1.get("model_version"),
        "l2_p": None if not isinstance(l2, dict) or l2.get("missing") else l2.get("p"),
        "l2_missing": None if not isinstance(l2, dict) else l2.get("missing"),
        "l2_model": None if not isinstance(l2, dict) else l2.get("model_version"),
        "error": result.get("error"),
    }


def annotate_many(raws: list[str], *, root: str | None = None) -> dict[str, Any]:
    rows = [annotate_one(item, root=root) for item in raws]
    return {"disclaimer": DISCLAIMER, "n": len(rows), "rows": rows}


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
