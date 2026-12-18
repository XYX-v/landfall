"""Local REST API over precomputed demo-data. Research/teaching only."""

from __future__ import annotations

import json
from typing import Any

from fastapi import FastAPI, Query
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field

from landfall import __version__
from landfall.catalog import demo_data_dir, gene_symbols, index
from landfall.graph import query_graph
from landfall.lookup import (
    ANNOTATION_RELEASE,
    ANNOTATION_SCHEMA,
    DISCLAIMER,
    annotate_many,
    coverage,
    l2_protein,
    lookup,
)

app = FastAPI(
    title="Landfall API",
    version=__version__,
    description=(
        "Lookup and annotate human missense variants from Landfall demo-data. "
        "Research and teaching only; not for clinical decision-making. "
        "Scores are never invented: missing features stay missing."
    ),
)
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)


class AnnotateItem(BaseModel):
    id: str | None = Field(default=None, description="Caller-supplied row id")
    query: str = Field(..., min_length=1)


class AnnotateBody(BaseModel):
    queries: list[str] = Field(default_factory=list, description="Omnibox strings, one per variant")
    rows: list[AnnotateItem] = Field(default_factory=list, description="Optional rows with input ids")
    scope: str = Field(default="demo", description="demo (18 genes) or panel (250-gene local scores)")


def _error_status(payload: dict[str, Any]) -> int:
    status = payload.get("status")
    if status == "unrecognized":
        return 400
    if status in {"not_in_demo", "missing_scores"}:
        return 404
    return 200


@app.get("/health")
def health() -> dict[str, Any]:
    root = demo_data_dir()
    idx = index()
    return {
        "status": "ok",
        "version": __version__,
        "disclaimer": DISCLAIMER,
        "demo_data": str(root),
        "assembly": idx.get("assembly"),
        "n_genes": len(gene_symbols()),
        "n_demo_queries": len(idx.get("queries") or []),
    }


@app.get("/v1/coverage")
def v1_coverage() -> dict[str, Any]:
    return coverage()


@app.get("/v1/meta")
def v1_meta() -> dict[str, Any]:
    payload = coverage()
    payload.update(
        {
            "schema": ANNOTATION_SCHEMA,
            "release": ANNOTATION_RELEASE,
            "version": __version__,
            "supported_input": ["gene_aa", "csv", "tsv", "json", "vcf"],
            "supported_consequence": ["missense"],
            "scopes": ["demo", "panel"],
        }
    )
    return payload


def _demo_json(name: str) -> dict[str, Any] | None:
    path = demo_data_dir() / name
    if not path.is_file():
        return None
    with path.open(encoding="utf-8") as handle:
        payload = json.load(handle)
    if isinstance(payload, dict):
        payload = {**payload, "disclaimer": DISCLAIMER}
    return payload


@app.get("/v1/catalog", response_model=None)
def v1_catalog():
    payload = _demo_json("catalog.json")
    if payload is None:
        return JSONResponse(
            status_code=404,
            content={"status": "missing", "error": "catalog.json not derived", "disclaimer": DISCLAIMER},
        )
    return payload


@app.get("/v1/field-coverage", response_model=None)
def v1_field_coverage():
    payload = _demo_json("coverage.json")
    if payload is None:
        return JSONResponse(
            status_code=404,
            content={"status": "missing", "error": "coverage.json not derived", "disclaimer": DISCLAIMER},
        )
    return payload


def _respond(payload: dict[str, Any]) -> JSONResponse | dict[str, Any]:
    code = _error_status(payload)
    if code >= 400:
        return JSONResponse(status_code=code, content=payload)
    return payload


@app.get("/v1/query")
def v1_query(
    q: str = Query(..., min_length=1, description="HGVS, gene+AA, rsID, ClinVar ID, or chr:pos ref>alt"),
    scope: str = Query("demo", description="demo (18 genes) or panel (250-gene local scores)"),
):
    used = scope if scope in {"demo", "panel"} else "demo"
    return _respond(lookup(q, scope=used))


@app.get("/v1/variant/{gene}/{hgvs_p}")
def v1_variant(gene: str, hgvs_p: str):
    text = hgvs_p if hgvs_p.lower().startswith("p.") else hgvs_p
    return _respond(lookup(f"{gene} {text}"))


@app.get("/v1/protein/{gene}/l2")
def v1_l2(gene: str):
    return _respond(l2_protein(gene))


@app.get("/v1/graph", response_model=None)
def v1_graph(
    preset: str | None = None,
    gene: str | None = None,
    in_pocket: bool | None = None,
    l3_drop: bool | None = None,
    clinvar: str | None = None,
    am_missing: bool | None = None,
    am_and_l1: bool | None = None,
    no_structure: bool | None = None,
    drug: str | None = None,
):
    return query_graph(
        gene=gene,
        in_pocket=in_pocket,
        l3_drop=l3_drop,
        clinvar=clinvar,
        am_missing=am_missing,
        am_and_l1=am_and_l1,
        no_structure=no_structure,
        drug=drug,
        preset=preset,
    )


@app.post("/v1/annotate", response_model=None)
def v1_annotate(body: AnnotateBody):
    items: list[tuple[str | None, str]] = [(row.id, row.query) for row in body.rows]
    items.extend((None, query) for query in body.queries)
    if not items:
        return JSONResponse(
            status_code=400,
            content={"status": "unsupported", "error": "provide queries or rows", "disclaimer": DISCLAIMER},
        )
    scope = body.scope if body.scope in {"demo", "panel"} else "demo"
    return annotate_many(items, scope=scope)
