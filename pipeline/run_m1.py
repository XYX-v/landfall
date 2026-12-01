"""M1 orchestrator: probe, fetch 3 genes, whitelist downloads, slice, demo JSON."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.build_demo import build_all  # noqa: E402
from pipeline.download_whitelist import download_clinvar, download_gtex, probe_chembl  # noqa: E402
from pipeline.fetch_genes import fetch_ensembl_gene, fetch_uniprot, genes_config, pick_base  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.l3_feasibility import run as run_l3  # noqa: E402
from pipeline.manifest import upsert  # noqa: E402
from pipeline.paths import RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.slice import slice_clinvar_vcf, slice_gtex_gct  # noqa: E402


def _write_status(payload: dict) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "m1_run.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    argv = argv if argv is not None else sys.argv[1:]
    skip_chembl = "--skip-chembl-download" in argv
    demo_only = "--demo-only" in argv
    ensure_dirs()
    cfg = genes_config()
    symbols = [g["symbol"] for g in cfg["demo_genes"]]
    report: dict = {"started_at": utc_now(), "steps": []}

    print("== probe Ensembl / UniProt ==", flush=True)
    try:
        ensembl_base, ensembl_ping = pick_base("ensembl_rest")
        upsert({"id": "ensembl_rest", "status": "ok", "base": ensembl_base, "ping": ensembl_ping})
        report["steps"].append({"id": "ensembl_rest", "ok": True, "base": ensembl_base})
    except Exception as exc:
        upsert({"id": "ensembl_rest", "status": "unverified", "error": f"{type(exc).__name__}: {exc}"})
        report["steps"].append({"id": "ensembl_rest", "ok": False, "error": str(exc)})
        report["finished_at"] = utc_now()
        _write_status(report)
        print("Ensembl REST unverified; stopping gene fetch.", flush=True)
        return 2

    try:
        uniprot_base, uniprot_ping = pick_base("uniprot_rest")
        upsert({"id": "uniprot_rest", "status": "ok", "base": uniprot_base, "ping": uniprot_ping})
        report["steps"].append({"id": "uniprot_rest", "ok": True, "base": uniprot_base})
    except Exception as exc:
        upsert({"id": "uniprot_rest", "status": "unverified", "error": f"{type(exc).__name__}: {exc}"})
        report["steps"].append({"id": "uniprot_rest", "ok": False, "error": str(exc)})
        report["finished_at"] = utc_now()
        _write_status(report)
        return 2

    print("== fetch 3 genes ==", flush=True)
    ensembl_docs = {}
    uniprot_docs = {}
    for gene in cfg["demo_genes"]:
        print(f"  Ensembl {gene['symbol']}", flush=True)
        ensembl_docs[gene["symbol"]] = fetch_ensembl_gene(ensembl_base, gene["symbol"])
        print(f"  UniProt {gene['uniprot']}", flush=True)
        uniprot_docs[gene["uniprot"]] = fetch_uniprot(uniprot_base, gene["uniprot"])
    report["steps"].append({"id": "fetch_genes", "ok": True, "genes": symbols})

    print("== GTEx gene median ==", flush=True)
    gtex_slice = SLICES / "gtex_gene_median_demo.gct"
    if demo_only and gtex_slice.exists():
        report["steps"].append({"id": "gtex", "ok": True, "entry": "reused_slice"})
    else:
        gtex_entry = download_gtex()
        report["steps"].append({"id": "gtex", "ok": gtex_entry.get("status") == "ok", "entry": gtex_entry.get("status")})
        if gtex_entry.get("status") == "ok":
            summary = slice_gtex_gct(Path(gtex_entry["download"]["path"]), symbols, gtex_slice)
            report["steps"].append({"id": "gtex_slice", "ok": True, "summary": summary})
        else:
            gtex_slice = None

    print("== ClinVar GRCh38 VCF ==", flush=True)
    clinvar_slice = SLICES / "clinvar_demo.vcf"
    if demo_only and clinvar_slice.exists():
        report["steps"].append({"id": "clinvar", "ok": True, "entry": "reused_slice"})
    else:
        clinvar_entry = download_clinvar()
        report["steps"].append({"id": "clinvar", "ok": clinvar_entry.get("status") == "ok", "entry": clinvar_entry.get("status")})
        if clinvar_entry.get("status") == "ok":
            summary = slice_clinvar_vcf(Path(clinvar_entry["download"]["path"]), symbols, clinvar_slice)
            report["steps"].append({"id": "clinvar_slice", "ok": True, "summary": summary})
        else:
            clinvar_slice = None

    print("== build demo JSON ==", flush=True)
    built = build_all(
        gene_cfgs=cfg["demo_genes"],
        queries=cfg["demo_queries"],
        ensembl_docs=ensembl_docs,
        uniprot_docs=uniprot_docs,
        clinvar_slice=clinvar_slice,
        gtex_slice=gtex_slice,
        ensembl_base=ensembl_base,
    )
    report["steps"].append(
        {
            "id": "build_demo",
            "ok": True,
            "index": built["index"],
            "query_status": [q["status"] for q in built["queries"]],
        }
    )

    print("== ChEMBL probe ==", flush=True)
    chembl = probe_chembl()
    report["steps"].append({"id": "chembl_probe", "ok": chembl.get("status") in {"probed", "ok"}, "filename": chembl.get("filename")})
    if not skip_chembl and chembl.get("status") == "probed":
        print("ChEMBL SQLite will download in a later step (large). Probe recorded.", flush=True)

    l3 = run_l3()
    report["steps"].append({"id": "l3_feasibility", "status": l3.get("status"), "gate": l3.get("gate")})
    report["finished_at"] = utc_now()
    _write_status(report)
    print(json.dumps({"query_status": [q["status"] for q in built["queries"]], "l3": l3.get("status")}, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
