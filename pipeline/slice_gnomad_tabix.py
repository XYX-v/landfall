"""Gene-window gnomAD v4.1 exome tabix slices. HTTP Range only; never a chromosome VCF."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.gnomad import compact_strip, parse_vcf_sites, parse_vep_format_from_header, variant_id  # noqa: E402
from landfall.tabix import fetch_region_text, parse_tbi  # noqa: E402
from pipeline.manifest import upsert  # noqa: E402
from pipeline.net import get_bytes, get_range, probe, utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, DEMO, RESULTS, SLICES, SOURCES, WEB_DEMO, ensure_dirs  # noqa: E402

MAX_BYTES = 48 * 1024 * 1024
HEADER_BYTES = 1024 * 1024
DEMO_SNVS = {
    "BRAF": ("7", 140753336, "A", "T"),
    "EGFR": ("7", 55191822, "T", "G"),
    "KRAS": ("12", 25245351, "C", "A"),
}


def _patterns() -> dict[str, str]:
    src = json.loads(SOURCES.read_text(encoding="utf-8"))["gnomad_exomes_v4_1_tabix"]
    return src


def chrom_urls(chrom: str) -> tuple[str, str]:
    n = str(chrom).removeprefix("chr")
    src = _patterns()
    return src["vcf_pattern"].format(chrom=n), src["tbi_pattern"].format(chrom=n)


def _mane_id(bundle: dict[str, Any]) -> str | None:
    for tx in bundle.get("transcripts") or []:
        if tx.get("is_mane_select") and tx.get("matches_uniprot_sequence"):
            return tx.get("transcript_id")
    for tx in bundle.get("transcripts") or []:
        if tx.get("is_mane_select"):
            return tx.get("transcript_id")
    return None


def _load_tbi(chrom: str, url: str) -> tuple[Any, Path, dict[str, Any]]:
    cache = CACHE / "gnomad_tabix"
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache / f"gnomad.exomes.v4.1.sites.chr{chrom.removeprefix('chr')}.vcf.bgz.tbi"
    if dest.exists() and dest.stat().st_size > 0:
        data = dest.read_bytes()
        meta = {"url": url, "bytes": len(data), "cached": True}
    else:
        data, meta = get_bytes(url, timeout=60)
        dest.write_bytes(data)
        meta["cached"] = False
    return parse_tbi(data), dest, meta


def _header_fields(vcf_url: str, cache_key: str) -> tuple[tuple[str, ...], dict[str, Any]]:
    cache = CACHE / "gnomad_tabix" / f"header.chr{cache_key}.txt"
    if cache.exists():
        text = cache.read_text(encoding="utf-8", errors="replace")
        return parse_vep_format_from_header(text), {"cached": True, "bytes": cache.stat().st_size}
    payload, meta = get_range(vcf_url, 0, HEADER_BYTES - 1, timeout=90)
    from landfall.tabix import iter_bgzf_blocks

    text = b"".join(chunk for _, chunk in iter_bgzf_blocks(payload)).decode("utf-8", errors="replace")
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(text[:200_000], encoding="utf-8")
    return parse_vep_format_from_header(text), {**meta, "cached": False}


def _graphql_row(queries_doc: dict[str, Any], symbol: str, demo_id: str | None) -> dict[str, Any] | None:
    for q in queries_doc.get("queries") or []:
        if q.get("gene") == symbol and (q.get("gnomad_at_site") or {}).get("variant_id") == demo_id:
            return q.get("gnomad_at_site")
    return None


def recompact_from_slices() -> int:
    """Rebuild protein-strip points from local gene-window JSON. No network."""
    ensure_dirs()
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    queries_doc = json.loads((DEMO / "queries.json").read_text(encoding="utf-8"))
    src = _patterns()
    prev_summary = {}
    tabix_path = RESULTS / "gnomad_tabix.json"
    if tabix_path.exists():
        prev_summary = json.loads(tabix_path.read_text(encoding="utf-8"))
    prev_by_symbol = {g["symbol"]: g for g in prev_summary.get("genes") or []}
    summary: dict[str, Any] = {
        "retrieved_at": prev_summary.get("retrieved_at") or utc_now(),
        "recompacted_at": utc_now(),
        "release": src.get("release"),
        "method": "tabix HTTP Range gene window",
        "max_bytes_per_gene": MAX_BYTES,
        "genes": [],
    }
    slice_dir = SLICES / "gnomad"
    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        slice_path = slice_dir / f"{symbol}.sites.json"
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        sliced = json.loads(slice_path.read_text(encoding="utf-8"))
        sites = sliced.get("sites") or []
        demo = DEMO_SNVS.get(symbol)
        demo_id = variant_id(*demo) if demo else None
        keep_ids = {demo_id} if demo_id else set()
        strip = compact_strip(sites, keep_variant_ids=keep_ids)
        demo_hits = [s for s in sites if s.get("variant_id") == demo_id] if demo_id else []
        prev_g = bundle.get("gnomad") or {}
        prev_strip = prev_g.get("strip") or {}
        bundle["gnomad"] = {
            **prev_g,
            "dataset": "gnomad_r4",
            "vcf": "gnomad.exomes.v4.1.sites",
            "strip": {
                **prev_strip,
                "release": src.get("release"),
                "contig": sliced.get("contig") or prev_strip.get("contig"),
                "start": sliced.get("start"),
                "end": sliced.get("end"),
                "transcript_id": _mane_id(bundle),
                "n_in_window": len(sites),
                "n_on_strip": len(strip),
                "sites": strip,
            },
        }
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        graphql_row = _graphql_row(queries_doc, symbol, demo_id)
        row = dict(prev_by_symbol.get(symbol) or {})
        row.update(
            {
                "symbol": symbol,
                "n_in_window": len(sites),
                "n_on_strip": len(strip),
                "demo_variant_id": demo_id,
                "demo_in_slice": bool(demo_hits),
                "demo_on_strip": any(s.get("variant_id") == demo_id for s in strip),
                "graphql_found": bool((graphql_row or {}).get("found")),
                "graphql_and_slice_agree_presence": bool(demo_hits) == bool((graphql_row or {}).get("found")),
                "slice_ac": demo_hits[0].get("ac") if demo_hits else None,
                "slice_an": demo_hits[0].get("an") if demo_hits else None,
                "slice_af": demo_hits[0].get("af") if demo_hits else None,
            }
        )
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    tabix_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


def main() -> int:
    if "--from-slices" in sys.argv:
        return recompact_from_slices()
    ensure_dirs()
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    queries_doc = json.loads((DEMO / "queries.json").read_text(encoding="utf-8"))
    src = _patterns()
    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "release": src.get("release"),
        "method": "tabix HTTP Range gene window",
        "max_bytes_per_gene": MAX_BYTES,
        "genes": [],
    }
    slice_dir = SLICES / "gnomad"
    slice_dir.mkdir(parents=True, exist_ok=True)
    tbi_cache: dict[str, Any] = {}
    header_cache: dict[str, tuple[tuple[str, ...], dict[str, Any]]] = {}

    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        chrom = str(bundle["gene"]["chrom"])
        start = int(bundle["gene"]["start"])
        end = int(bundle["gene"]["end"])
        contig = f"chr{chrom.removeprefix('chr')}"
        vcf_url, tbi_url = chrom_urls(chrom)
        probed = probe(tbi_url, timeout=30)
        upsert(
            {
                "id": f"gnomad_exomes_v4_1_chr{chrom.removeprefix('chr')}_tbi",
                "status": "ok" if probed.get("ok") else "unverified",
                "url": tbi_url,
                "probe": probed,
            }
        )
        if chrom not in tbi_cache:
            index, tbi_path, tbi_meta = _load_tbi(chrom, tbi_url)
            tbi_cache[chrom] = (index, tbi_path, tbi_meta)
        else:
            index, tbi_path, tbi_meta = tbi_cache[chrom]
        if chrom not in header_cache:
            header_cache[chrom] = _header_fields(vcf_url, chrom.removeprefix("chr"))
        fields, header_meta = header_cache[chrom]

        def fetch_range(byte_start: int, byte_end: int, url: str = vcf_url) -> bytes:
            payload, _meta = get_range(url, byte_start, byte_end, timeout=180)
            return payload

        text, fetch_meta = fetch_region_text(
            index, contig, start, end, fetch_range, max_bytes=MAX_BYTES
        )
        mane = _mane_id(bundle)
        sites = parse_vcf_sites(
            text, symbol=symbol, mane_id=mane, chrom=chrom, start=start, end=end, fields=fields
        )
        demo = DEMO_SNVS.get(symbol)
        demo_id = variant_id(*demo) if demo else None
        keep_ids = {demo_id} if demo_id else set()
        strip = compact_strip(sites, keep_variant_ids=keep_ids)
        demo_hits = [s for s in sites if s.get("variant_id") == demo_id] if demo_id else []
        demo_on_strip = any(s.get("variant_id") == demo_id for s in strip)
        slice_path = slice_dir / f"{symbol}.sites.json"
        slice_path.write_text(
            json.dumps(
                {
                    "symbol": symbol,
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "n_in_window": len(sites),
                    "sites": sites,
                },
                indent=2,
                ensure_ascii=False,
            )
            + "\n",
            encoding="utf-8",
        )
        prev = bundle.get("gnomad") or {}
        bundle["gnomad"] = {
            **prev,
            "dataset": "gnomad_r4",
            "vcf": "gnomad.exomes.v4.1.sites",
            "strip": {
                "release": src.get("release"),
                "contig": contig,
                "start": start,
                "end": end,
                "transcript_id": mane,
                "n_in_window": len(sites),
                "n_on_strip": len(strip),
                "bytes_fetched": fetch_meta.get("bytes_fetched"),
                "sites": strip,
            },
        }
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)

        graphql_row = None
        for q in queries_doc.get("queries") or []:
            if q.get("gene") == symbol and (q.get("gnomad_at_site") or {}).get("variant_id") == demo_id:
                graphql_row = q.get("gnomad_at_site")
                break
        slice_found = bool(demo_hits)
        graphql_found = bool((graphql_row or {}).get("found"))
        agree = slice_found == graphql_found
        row = {
            "symbol": symbol,
            "contig": contig,
            "start": start,
            "end": end,
            "tbi_bytes": tbi_meta.get("bytes"),
            "tbi_cached": tbi_meta.get("cached"),
            "header_cached": header_meta.get("cached"),
            "bytes_fetched": fetch_meta.get("bytes_fetched"),
            "byte_start": fetch_meta.get("byte_start"),
            "byte_end": fetch_meta.get("byte_end"),
            "chunks": fetch_meta.get("chunks"),
            "n_in_window": len(sites),
            "n_on_strip": len(strip),
            "demo_variant_id": demo_id,
            "demo_in_slice": slice_found,
            "demo_on_strip": demo_on_strip,
            "graphql_found": graphql_found,
            "graphql_and_slice_agree_presence": agree,
            "slice_ac": demo_hits[0].get("ac") if demo_hits else None,
            "slice_an": demo_hits[0].get("an") if demo_hits else None,
            "slice_af": demo_hits[0].get("af") if demo_hits else None,
        }
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)

    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "gnomad_tabix.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    upsert(
        {
            "id": "gnomad_exomes_v4_1_gene_windows",
            "status": "ok",
            "release": src.get("release"),
            "method": "tabix HTTP Range",
            "genes": [g["symbol"] for g in summary["genes"]],
            "bytes_fetched": [g["bytes_fetched"] for g in summary["genes"]],
        }
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
