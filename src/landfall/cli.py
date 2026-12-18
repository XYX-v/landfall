from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from landfall import __version__
from landfall.graph import PRESETS, default_graph_paths, query_graph, write_graph
from landfall.panel import sample_panel_queries, write_lab_release
from landfall.lookup import ANNOTATION_RELEASE, annotate_many, coverage, lookup
from landfall.vcf import looks_like_maf, looks_like_vcf, parse_maf_path, parse_vcf_path


def _print_json(payload: object) -> None:
    json.dump(payload, sys.stdout, ensure_ascii=False, indent=2)
    sys.stdout.write("\n")


def _read_queries(path: Path) -> list[tuple[str | None, str]]:
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".vcf" or looks_like_vcf(text):
        return parse_vcf_path(path)
    if path.suffix.lower() == ".maf" or looks_like_maf(text):
        return parse_maf_path(path)
    if path.suffix.lower() in {".json"}:
        payload = json.loads(text)
        if isinstance(payload, list):
            out: list[tuple[str | None, str]] = []
            for item in payload:
                if isinstance(item, dict):
                    query = str(item.get("query") or item.get("q") or "").strip()
                    ident = item.get("input_id") or item.get("id")
                    if query:
                        out.append((None if ident in (None, "") else str(ident), query))
                else:
                    query = str(item).strip()
                    if query:
                        out.append((None, query))
            return out
        if isinstance(payload, dict) and "rows" in payload:
            out = []
            for item in payload["rows"] or []:
                if not isinstance(item, dict):
                    continue
                query = str(item.get("query") or item.get("q") or "").strip()
                ident = item.get("input_id") or item.get("id")
                if query:
                    out.append((None if ident in (None, "") else str(ident), query))
            return out
        if isinstance(payload, dict) and "queries" in payload:
            return [(None, str(x).strip()) for x in payload["queries"] if str(x).strip()]
        raise ValueError("JSON must be a list, {\"queries\": [...]} or {\"rows\": [...]}")
    lines = [line.strip() for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        return []
    if "\t" in lines[0] or "," in lines[0]:
        dialect = csv.Sniffer().sniff(lines[0], delimiters="\t,")
        reader = csv.DictReader(lines, dialect=dialect)
        names = [n.strip().lower() for n in (reader.fieldnames or [])]
        id_key = next((n for n in (reader.fieldnames or []) if n.strip().lower() in {"input_id", "id"}), None)
        if reader.fieldnames and "query" in names:
            key = next(n for n in reader.fieldnames if n.strip().lower() == "query")
            out = []
            for row in reader:
                query = str(row.get(key) or "").strip()
                if not query:
                    continue
                ident = str(row.get(id_key) or "").strip() if id_key else ""
                out.append((ident or None, query))
            return out
        if reader.fieldnames:
            keys = set(names)
            if {"gene", "ref", "pos", "alt"} <= keys or {"gene", "aa_ref", "aa_pos", "aa_alt"} <= keys:
                out = []
                for row in csv.DictReader(lines, dialect=dialect):
                    lower = {k.strip().lower(): v for k, v in row.items()}
                    gene = lower.get("gene")
                    ref = lower.get("aa_ref") or lower.get("ref")
                    pos = lower.get("aa_pos") or lower.get("pos")
                    alt = lower.get("aa_alt") or lower.get("alt")
                    ident = str(lower.get("input_id") or lower.get("id") or "").strip()
                    if gene and ref and pos and alt:
                        out.append((ident or None, f"{gene} {ref}{pos}{alt}"))
                return out
        return [(None, line.split(dialect.delimiter)[0].strip()) for line in lines[1:] if line.split(dialect.delimiter)[0].strip()]
    return [(None, line) for line in lines]


def _write_annotate(payload: dict, out: Path | None, fmt: str) -> None:
    if out is None or fmt == "json" or (out and out.suffix.lower() == ".json"):
        text = json.dumps(payload, ensure_ascii=False, indent=2)
        if out:
            out.write_text(text + "\n", encoding="utf-8")
        else:
            sys.stdout.write(text + "\n")
        return
    rows = payload.get("rows") or []
    fieldnames = [
        "input_id",
        "query",
        "status",
        "reason",
        "lookup_status",
        "gene",
        "mutation",
        "protein_pos",
        "aa_ref",
        "aa_alt",
        "transcript",
        "catalog_hit",
        "l1_p",
        "l1_missing",
        "l1_model",
        "l1_reason",
        "am_p",
        "am_missing",
        "l2_p",
        "l2_missing",
        "l2_model",
        "l2_reason",
        "l3_available",
        "l3_reason",
        "clinvar_summary",
        "gnomad_af",
        "structure_summary",
        "detail_href",
        "duplicate_of",
        "error",
        "release",
        "disclaimer",
    ]
    handle = out.open("w", encoding="utf-8", newline="") if out else sys.stdout
    close = out is not None
    try:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        release = payload.get("release")
        disclaimer = payload.get("disclaimer")
        for row in rows:
            writer.writerow({**row, "release": release, "disclaimer": disclaimer})
    finally:
        if close:
            handle.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="landfall",
        description="Mutation landing lookup (research/teaching only; not clinical).",
    )
    parser.add_argument("--version", action="version", version=f"landfall {__version__}")
    sub = parser.add_subparsers(dest="cmd")

    sub.add_parser("serve", help="Start the product site (app/ npm run dev)")
    sub.add_parser("build", help="Build the static site into app/dist")
    data = sub.add_parser("data", help="Run the M1 whitelist pipeline")
    data.add_argument("--skip-chembl-download", action="store_true")
    sub.add_parser("train", help="Re-run pipeline/train_all.py (skip if frozen weights exist)")

    look = sub.add_parser("lookup", help="Resolve one omnibox query against demo-data")
    look.add_argument("query", help='e.g. "BRAF V600E" or chr7:140753336A>T')
    look.add_argument("--json", action="store_true", help="always JSON (default)")
    look.add_argument("--scope", choices=["demo", "panel"], default="demo")

    ann = sub.add_parser("annotate", help="Score a list of queries (precomputed genes only)")
    ann.add_argument("input", nargs="?", help="text/tsv/csv/json file; or omit and pass --query")
    ann.add_argument("--query", action="append", dest="queries", help="repeatable omnibox string")
    ann.add_argument("--out", type=Path, help="output .json or .csv")
    ann.add_argument("--format", choices=["json", "csv"], default=None)
    ann.add_argument("--release", default=ANNOTATION_RELEASE, help="stamp release id on the output")
    ann.add_argument("--scope", choices=["demo", "panel"], default="demo")
    exp = sub.add_parser("export", help="Same as annotate (batch table for the paper)")
    exp.add_argument("input", nargs="?", help="text/tsv/csv/json file; or omit and pass --query")
    exp.add_argument("--query", action="append", dest="queries", help="repeatable omnibox string")
    exp.add_argument("--out", type=Path, help="output .json or .csv")
    exp.add_argument("--format", choices=["json", "csv"], default=None)
    exp.add_argument("--release", default=ANNOTATION_RELEASE, help="stamp release id on the output")
    exp.add_argument("--scope", choices=["demo", "panel"], default="demo")

    sub.add_parser("genes", help="List demo genes and which have L1/L2 scores")

    graph = sub.add_parser("graph", help="Filter the 26 demo evidence rows (not a new evaluation)")
    graph.add_argument("--preset", choices=sorted(PRESETS), help="named filter set")
    graph.add_argument("--gene")
    graph.add_argument("--in-pocket", action="store_true")
    graph.add_argument("--l3-drop", action="store_true")
    graph.add_argument("--clinvar", choices=["pathogenic"])
    graph.add_argument("--am-missing", action="store_true")
    graph.add_argument("--am-and-l1", action="store_true")
    graph.add_argument("--no-structure", action="store_true")
    graph.add_argument("--drug", help="ChEMBL id or pref_name, e.g. DASATINIB")
    graph.add_argument("--write", action="store_true", help="rewrite demo-data/graph.json")

    rel = sub.add_parser("release", help="Write local Lab panel release index (no score copies)")
    rel.add_argument("--out", type=Path, default=Path("results/lab_release.json"))
    rel.add_argument("--sample", type=int, default=0, help="also write N panel example queries as CSV")

    api = sub.add_parser("serve-api", help="Run the local REST API (FastAPI/uvicorn)")
    api.add_argument("--host", default="127.0.0.1")
    api.add_argument("--port", type=int, default=8000)

    args = parser.parse_args(argv)

    if args.cmd is None:
        parser.print_help()
        return 0
    if args.cmd == "serve":
        import subprocess

        app = Path(__file__).resolve().parents[2] / "app"
        npm = "npm.cmd" if sys.platform == "win32" else "npm"
        print("Starting Landfall site from app/ (research/teaching only).")
        return subprocess.call([npm, "run", "dev"], cwd=app)
    if args.cmd == "build":
        import subprocess

        app = Path(__file__).resolve().parents[2] / "app"
        npm = "npm.cmd" if sys.platform == "win32" else "npm"
        print("Building static site into app/dist (research/teaching only).")
        return subprocess.call([npm, "run", "build"], cwd=app)
    if args.cmd == "train":
        import subprocess

        root = Path(__file__).resolve().parents[2]
        script = root / "pipeline" / "train_all.py"
        print("pipeline/train_all.py — frozen official metrics.json must not be overwritten.")
        return subprocess.call([sys.executable, str(script)], cwd=root)
    if args.cmd == "data":
        import runpy

        script = Path(__file__).resolve().parents[2] / "pipeline" / "run_m1.py"
        extra = ["--skip-chembl-download"] if args.skip_chembl_download else []
        sys.argv = [str(script), *extra]
        runpy.run_path(str(script), run_name="__main__")
        return 0
    if args.cmd == "lookup":
        payload = lookup(args.query, scope=getattr(args, "scope", "demo"))
        _print_json(payload)
        return 0 if payload.get("status") in {"resolved", "scored", "ambiguous"} else 1
    if args.cmd in {"annotate", "export"}:
        raws: list[tuple[str | None, str]] = [(None, q) for q in (args.queries or [])]
        if args.input:
            raws.extend(_read_queries(Path(args.input)))
        if not raws:
            print("pass a file or --query", file=sys.stderr)
            return 2
        payload = annotate_many(raws, release=args.release, scope=getattr(args, "scope", "demo"))
        fmt = args.format
        if fmt is None and args.out is not None:
            fmt = "csv" if args.out.suffix.lower() == ".csv" else "json"
        if fmt is None:
            fmt = "json"
        _write_annotate(payload, args.out, fmt)
        return 0
    if args.cmd == "genes":
        _print_json(coverage())
        return 0
    if args.cmd == "graph":
        if args.write:
            paths = [write_graph(path) for path in default_graph_paths()]
            _print_json({"wrote": [str(path) for path in paths]})
            return 0
        payload = query_graph(
            gene=args.gene,
            in_pocket=True if args.in_pocket else None,
            l3_drop=True if args.l3_drop else None,
            clinvar=args.clinvar,
            am_missing=True if args.am_missing else None,
            am_and_l1=True if args.am_and_l1 else None,
            no_structure=True if args.no_structure else None,
            drug=args.drug,
            preset=args.preset,
        )
        _print_json(payload)
        return 0
    if args.cmd == "release":
        path = write_lab_release(args.out)
        extra = {}
        if args.sample:
            sample = sample_panel_queries(args.sample)
            csv_path = path.with_name("panel-batch-sample.csv")
            with csv_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["input_id", "query"])
                writer.writeheader()
                for row in sample:
                    writer.writerow({"input_id": row["input_id"], "query": row["query"]})
            extra["sample"] = str(csv_path)
            extra["n_sample"] = len(sample)
        _print_json({"wrote": str(path), **extra})
        return 0
    if args.cmd == "serve-api":
        import uvicorn

        uvicorn.run("landfall.service:app", host=args.host, port=args.port, reload=False)
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
