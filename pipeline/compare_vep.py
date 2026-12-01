"""Sample ClinVar SNVs and compare Landfall consequences to Ensembl VEP REST."""

from __future__ import annotations

import gzip
import json
import random
import subprocess
import sys
import time
import urllib.error
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.consequence import genomic_snv_to_consequence  # noqa: E402
from landfall.vep_compare import (  # noqa: E402
    attribute,
    clinvar_coding_class,
    pick_vep_transcript,
    vcf_line_to_vep,
    vep_coding_on_chosen,
)
from pipeline.build_demo import _tx_from_ensembl  # noqa: E402
from pipeline.fetch_genes import cache_load, cache_write, ensembl_get, pick_base, sources_config  # noqa: E402
from pipeline.net import download_file, post_json, utc_now  # noqa: E402
from pipeline.paths import CACHE, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.slice import parse_info  # noqa: E402

CLINVAR = RAW / "clinvar.vcf.gz"
SEED = 20261118
N_MISSENSE = 1700
N_NONSENSE = 300
BATCH = 200
AUTOSOMES = {str(i) for i in range(1, 23)} | {"X", "Y"}


def _bases_ok(seq: str) -> bool:
    return bool(seq) and set(seq.upper()) <= set("ACGT")


def reservoir_sample() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rng = random.Random(SEED)
    buckets: dict[str, list[dict[str, Any]]] = {"missense": [], "nonsense": []}
    seen = {"missense": 0, "nonsense": 0}
    want = {"missense": N_MISSENSE, "nonsense": N_NONSENSE}
    n_scanned = 0
    n_eligible = 0
    with gzip.open(CLINVAR, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            n_scanned += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom = fields[0].replace("chr", "").replace("CHR", "")
            if chrom not in AUTOSOMES:
                continue
            ref = fields[3].upper()
            alts = fields[4].upper().split(",")
            if len(alts) != 1:
                continue
            alt = alts[0]
            if len(ref) != 1 or len(alt) != 1 or not _bases_ok(ref) or not _bases_ok(alt):
                continue
            info = parse_info(fields[7])
            kind = clinvar_coding_class(info.get("MC"))
            if kind not in buckets:
                continue
            n_eligible += 1
            row = {
                "chrom": chrom,
                "pos": int(fields[1]),
                "id": fields[2],
                "ref": ref,
                "alt": alt,
                "mc": info.get("MC"),
                "gene": (info.get("GENEINFO") or "").split(":")[0] or None,
                "clnhgvs": info.get("CLNHGVS"),
                "class": kind,
            }
            seen[kind] += 1
            pool = buckets[kind]
            k = want[kind]
            if len(pool) < k:
                pool.append(row)
            else:
                j = rng.randrange(seen[kind])
                if j < k:
                    pool[j] = row
            if n_scanned % 500000 == 0:
                print(f"  clinvar scan {n_scanned} eligible {n_eligible}", flush=True)
    sample = buckets["missense"] + buckets["nonsense"]
    rng.shuffle(sample)
    for i, row in enumerate(sample):
        row["sample_id"] = f"s{i:04d}"
        row["vep_input"] = vcf_line_to_vep(row["chrom"], row["pos"], row["ref"], row["alt"], row["sample_id"])
    return sample, {"n_scanned": n_scanned, "n_eligible": n_eligible, "n_missense_pool": seen["missense"], "n_nonsense_pool": seen["nonsense"]}


def vep_post(base: str, variants: list[str]) -> list[dict[str, Any]]:
    url = f"{base}/vep/human/region?hgvs=1&canonical=1&mane=1&failed=1"
    last_err: Exception | None = None
    attempts = 4 if len(variants) > 25 else 8
    for attempt in range(attempts):
        try:
            payload, _meta = post_json(url, {"variants": variants}, timeout=600)
            if not isinstance(payload, list):
                raise RuntimeError(f"VEP returned {type(payload)}")
            return payload
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            wait = 8 * (attempt + 1)
            if isinstance(exc, urllib.error.HTTPError) and exc.code == 429:
                wait = 30 * (attempt + 1)
            print(f"  VEP retry {attempt + 1} n={len(variants)} wait {wait}s: {exc}", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"VEP POST failed n={len(variants)}: {last_err}") from last_err


def index_vep_records(payload: list[dict[str, Any]], by_input: dict[str, dict[str, Any]]) -> None:
    for rec in payload:
        key = rec.get("input") or ""
        if key:
            by_input[key] = rec
            by_input[key.strip()] = rec
        rid = rec.get("id")
        if rid:
            by_input[str(rid)] = rec
        chrom = str(rec.get("seq_region_name") or "")
        pos = rec.get("start")
        allele = rec.get("allele_string") or ""
        if chrom and pos and "/" in allele:
            ref, alt = allele.split("/", 1)
            by_input[f"{chrom}:{pos}:{ref}:{alt}"] = rec


def fetch_vep_chunk(base: str, cache_dir: Path, start: int, chunk: list[dict[str, Any]]) -> list[dict[str, Any]]:
    names = [cache_dir / f"batch_{start:04d}_n{len(chunk)}.json"]
    if len(chunk) == BATCH:
        names.insert(0, cache_dir / f"batch_{start:04d}.json")
    for path in names:
        cached = cache_load(path)
        if cached:
            payload, _ = cached
            return payload
    print(f"  VEP batch {start}-{start + len(chunk)} n={len(chunk)}", flush=True)
    try:
        payload = vep_post(base, [row["vep_input"] for row in chunk])
    except Exception as exc:  # noqa: BLE001
        if len(chunk) <= 10:
            raise
        print(f"  split after failure n={len(chunk)}: {exc}", flush=True)
        mid = len(chunk) // 2
        payload = fetch_vep_chunk(base, cache_dir, start, chunk[:mid]) + fetch_vep_chunk(
            base, cache_dir, start + mid, chunk[mid:]
        )
        cache_write(names[0], payload, {"n": len(chunk), "retrieved_at": utc_now(), "split": True})
        return payload
    cache_write(names[0], payload, {"n": len(chunk), "retrieved_at": utc_now()})
    time.sleep(0.4)
    return payload


def load_or_run_vep(base: str, sample: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    cache_dir = CACHE / "vep"
    cache_dir.mkdir(parents=True, exist_ok=True)
    by_input: dict[str, dict[str, Any]] = {}
    for start in range(0, len(sample), BATCH):
        chunk = sample[start : start + BATCH]
        payload = fetch_vep_chunk(base, cache_dir, start, chunk)
        index_vep_records(payload, by_input)
    return by_input


def _tid(transcript_id: str) -> str:
    return transcript_id.split(".")[0]


def ensembl_get_soft(base: str, path: str) -> tuple[Any, dict[str, Any]] | None:
    last: Exception | None = None
    for attempt in range(2):
        try:
            return ensembl_get(base, path)
        except Exception as exc:  # noqa: BLE001
            last = exc
            wait = 2 * (attempt + 1)
            print(f"  GET retry {attempt + 1} wait {wait}s {path}: {exc}", flush=True)
            time.sleep(wait)
    print(f"  skip {path}: {last}", flush=True)
    return None


def resolve_ensembl_base() -> tuple[str, bool]:
    try:
        base, _ = pick_base("ensembl_rest")
        return base, True
    except Exception as exc:  # noqa: BLE001
        print(f"ensembl REST unreachable, continue with cache/FASTA: {exc}", flush=True)
        return "https://rest.ensembl.org", False


def cds_fasta_spec() -> tuple[str, int, Path]:
    cfg = sources_config()["ensembl_grch38_cds_fasta"]
    return cfg["urls"][0], int(cfg["bytes"]), RAW / "Homo_sapiens.GRCh38.cds.all.fa.gz"


def ensure_cds_fasta() -> Path:
    url, size, dest = cds_fasta_spec()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size == size:
        print(f"reuse CDS FASTA {dest.stat().st_size} bytes", flush=True)
        return dest
    print(f"download CDS FASTA {url}", flush=True)
    rec = download_file(url, dest, expected_size=size, timeout=300)
    if rec.get("ok"):
        print(f"  fasta ok {rec.get('bytes')} {rec.get('status')}", flush=True)
        return dest
    print(f"  urllib fasta failed: {rec.get('error')}; trying curl", flush=True)
    subprocess.run(
        ["curl.exe", "-L", "--fail", "--retry", "3", "--max-time", "300", "-o", str(dest), url],
        check=True,
    )
    if dest.stat().st_size != size:
        raise RuntimeError(f"CDS FASTA size {dest.stat().st_size} != {size}")
    return dest


def fill_cds_from_fasta(transcript_ids: list[str]) -> dict[str, int]:
    wanted = {
        _tid(tid)
        for tid in transcript_ids
        if tid and not (CACHE / "ensembl" / f"{_tid(tid)}.cds.json").exists()
    }
    stats = {"wanted": len(wanted), "filled": 0, "fasta_records": 0}
    if not wanted:
        print("CDS FASTA fill: nothing missing", flush=True)
        return stats
    fasta = ensure_cds_fasta()
    meta = {
        "url": cds_fasta_spec()[0],
        "retrieved_at": utc_now(),
        "source": "ensembl_grch38_cds_fasta",
    }
    current_id: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        nonlocal current_id, chunks
        stats["fasta_records"] += 1
        if current_id and current_id in wanted:
            seq = "".join(chunks).upper().replace("U", "T")
            if seq and set(seq) <= set("ACGTN"):
                cache_write(
                    CACHE / "ensembl" / f"{current_id}.cds.json",
                    {"id": current_id, "query": current_id, "seq": seq, "molecule": "dna"},
                    meta,
                )
                wanted.discard(current_id)
                stats["filled"] += 1
        current_id = None
        chunks = []

    with gzip.open(fasta, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                token = line[1:].split()[0]
                current_id = _tid(token)
            else:
                chunks.append(line.strip())
        flush()
    stats["still_missing"] = len(wanted)
    print(json.dumps({"cds_fasta_fill": stats}, ensure_ascii=False), flush=True)
    return stats


def prefetch_transcripts(base: str, transcript_ids: list[str], *, live: bool = True) -> None:
    ids = sorted({_tid(tid) for tid in transcript_ids if tid})
    lookup_missing = [tid for tid in ids if not (CACHE / "ensembl" / f"{tid}.lookup.json").exists()]
    seq_missing = [tid for tid in ids if not (CACHE / "ensembl" / f"{tid}.cds.json").exists()]
    print(f"prefetch transcripts {len(ids)} lookup_missing {len(lookup_missing)} cds_missing {len(seq_missing)} live={live}", flush=True)
    if not live:
        print("  skip REST prefetch; using cache/FASTA only", flush=True)
        return
    if not lookup_missing and not seq_missing:
        return
    step = 8
    for i in range(0, len(lookup_missing), step):
        chunk = lookup_missing[i : i + step]
        print(f"  lookup {i}-{i + len(chunk)}", flush=True)
        try:
            payload, meta = post_json(f"{base}/lookup/id?expand=1", {"ids": chunk}, timeout=180)
            if isinstance(payload, dict):
                for tid, lookup in payload.items():
                    cache_write(CACHE / "ensembl" / f"{_tid(tid)}.lookup.json", lookup, meta)
        except Exception as exc:  # noqa: BLE001
            print(f"  lookup POST failed, GET one-by-one: {exc}", flush=True)
            for tid in chunk:
                if (CACHE / "ensembl" / f"{tid}.lookup.json").exists():
                    continue
                got = ensembl_get_soft(base, f"/lookup/id/{tid}?expand=1")
                if got:
                    lookup, meta = got
                    cache_write(CACHE / "ensembl" / f"{tid}.lookup.json", lookup, meta)
        time.sleep(0.25)
    for i in range(0, len(seq_missing), step):
        chunk = [tid for tid in seq_missing[i : i + step] if not (CACHE / "ensembl" / f"{tid}.cds.json").exists()]
        if not chunk:
            continue
        print(f"  sequence {i}-{i + len(chunk)}", flush=True)
        try:
            payload, meta = post_json(f"{base}/sequence/id?type=cds", {"ids": chunk}, timeout=180)
            rows = payload if isinstance(payload, list) else list((payload or {}).values())
            for seq in rows:
                tid = _tid(str((seq or {}).get("id") or (seq or {}).get("query") or ""))
                if tid:
                    cache_write(CACHE / "ensembl" / f"{tid}.cds.json", seq, meta)
        except Exception as exc:  # noqa: BLE001
            print(f"  sequence POST failed, GET one-by-one: {exc}", flush=True)
            for tid in chunk:
                if (CACHE / "ensembl" / f"{tid}.cds.json").exists():
                    continue
                got = ensembl_get_soft(base, f"/sequence/id/{tid}?type=cds")
                if got:
                    seq, meta = got
                    cache_write(CACHE / "ensembl" / f"{tid}.cds.json", seq, meta)
        time.sleep(0.25)


def fetch_transcript(base: str, transcript_id: str, *, live: bool = True) -> Any:
    tid = _tid(transcript_id)
    lookup_path = CACHE / "ensembl" / f"{tid}.lookup.json"
    seq_path = CACHE / "ensembl" / f"{tid}.cds.json"
    cached = cache_load(lookup_path)
    if cached:
        lookup, lookup_meta = cached
    elif live:
        lookup, lookup_meta = ensembl_get(base, f"/lookup/id/{tid}?expand=1")
        cache_write(lookup_path, lookup, lookup_meta)
    else:
        raise FileNotFoundError(str(lookup_path))
    cached_seq = cache_load(seq_path)
    biotype = str(lookup.get("biotype") or "")
    has_translation = bool(lookup.get("Translation"))
    noncoding = (not has_translation) or biotype not in {"protein_coding", ""}
    if cached_seq:
        seq, seq_meta = cached_seq
    elif noncoding:
        seq, seq_meta = {"id": tid, "seq": "", "molecule": "dna"}, {"source": "noncoding_no_cds"}
    elif live:
        seq, seq_meta = ensembl_get(base, f"/sequence/id/{tid}?type=cds")
        cache_write(seq_path, seq, seq_meta)
    else:
        raise FileNotFoundError(str(seq_path))
    blob = {
        "raw": {k: lookup[k] for k in lookup if k != "Exon"},
        "exons": lookup.get("Exon") or [],
        "translation": lookup.get("Translation"),
        "cds": seq,
        "cds_meta": seq_meta,
        "is_mane_select": bool(lookup.get("is_mane_select") or lookup.get("mane_select")),
    }
    return _tx_from_ensembl(lookup.get("display_name") or tid, blob, allow_noncoding=noncoding)


def attach_summary(summary: dict[str, Any]) -> None:
    for folder in (DEMO, WEB_DEMO):
        folder.mkdir(parents=True, exist_ok=True)
        dest = folder / "vep_compare.json"
        dest.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        index_path = folder / "index.json"
        if index_path.exists():
            index = json.loads(index_path.read_text(encoding="utf-8"))
            index["vep_compare"] = {
                "n_compared": summary.get("n_compared"),
                "n_concordant": summary.get("n_concordant"),
                "concordance": summary.get("concordance"),
                "target": summary.get("target"),
                "pass": summary.get("pass"),
                "vep_coding": summary.get("vep_coding"),
            }
            index_path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main() -> int:
    ensure_dirs()
    if not CLINVAR.exists():
        print("missing clinvar.vcf.gz", flush=True)
        return 2
    sample_path = SLICES / "vep" / "sample.json"
    sample_path.parent.mkdir(parents=True, exist_ok=True)
    if sample_path.exists():
        sample_doc = json.loads(sample_path.read_text(encoding="utf-8"))
        sample = sample_doc["sample"]
        scan_meta = sample_doc.get("scan") or {}
        print(f"reuse sample n={len(sample)}", flush=True)
    else:
        sample, scan_meta = reservoir_sample()
        sample_path.write_text(
            json.dumps({"seed": SEED, "scan": scan_meta, "sample": sample}, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        print(json.dumps({"sampled": len(sample), **scan_meta}, ensure_ascii=False), flush=True)
    vep_ready = all((CACHE / "vep" / f"batch_{start:04d}.json").exists() for start in range(0, len(sample), BATCH))
    if vep_ready:
        base, rest_live = "https://rest.ensembl.org", False
        print("VEP cache complete; skip REST ping", flush=True)
    else:
        base, rest_live = resolve_ensembl_base()
    print(f"ensembl {base} live={rest_live}", flush=True)
    vep_by_input = load_or_run_vep(base, sample)
    wanted_tx: list[str] = []
    for item in sample:
        rec = (
            vep_by_input.get(item["vep_input"])
            or vep_by_input.get(item["sample_id"])
            or vep_by_input.get(f"{item['chrom']}:{item['pos']}:{item['ref']}:{item['alt']}")
        )
        vep_tx = pick_vep_transcript(rec) if rec else None
        tid = (vep_tx or {}).get("transcript_id")
        if tid:
            wanted_tx.append(tid)
    fill_cds_from_fasta(wanted_tx)
    prefetch_transcripts(base, wanted_tx, live=rest_live)
    tx_cache: dict[str, Any] = {}
    rows: list[dict[str, Any]] = []
    for i, item in enumerate(sample):
        rec = (
            vep_by_input.get(item["vep_input"])
            or vep_by_input.get(item["sample_id"])
            or vep_by_input.get(f"{item['chrom']}:{item['pos']}:{item['ref']}:{item['alt']}")
        )
        vep_tx = pick_vep_transcript(rec) if rec else None
        fetch_error = None
        ours = None
        tid = (vep_tx or {}).get("transcript_id")
        if tid:
            try:
                if tid not in tx_cache:
                    tx_cache[tid] = fetch_transcript(base, tid, live=rest_live)
                tx = tx_cache[tid]
                if tx is None:
                    fetch_error = "transcript_incomplete"
                else:
                    ours = genomic_snv_to_consequence(tx, item["chrom"], item["pos"], item["ref"], item["alt"])
            except Exception as exc:  # noqa: BLE001
                fetch_error = f"{type(exc).__name__}: {exc}"
        cmp = attribute(ours=ours, vep_tx=vep_tx, vep_rec=rec, fetch_error=fetch_error)
        rows.append(
            {
                "sample_id": item["sample_id"],
                "chrom": item["chrom"],
                "pos": item["pos"],
                "ref": item["ref"],
                "alt": item["alt"],
                "gene": item.get("gene"),
                "class": item["class"],
                **cmp,
            }
        )
        if (i + 1) % 100 == 0:
            print(f"  compared {i + 1}/{len(sample)} transcripts_cached {len(tx_cache)}", flush=True)
    compared = [row for row in rows if not row.get("unevaluable")]
    concordant = [row for row in compared if row.get("concordant")]
    n_compared = len(compared)
    n_concordant = len(concordant)
    rate = (n_concordant / n_compared) if n_compared else None
    coding_rows = [row for row in compared if vep_coding_on_chosen(row.get("vep_so"))]
    coding_ok = [row for row in coding_rows if row.get("concordant")]
    n_coding = len(coding_rows)
    n_coding_ok = len(coding_ok)
    coding_rate = (n_coding_ok / n_coding) if n_coding else None
    vep_coding = {
        "definition": "VEP consequence on the chosen MANE/canonical transcript includes missense_variant or stop_gained",
        "n_compared": n_coding,
        "n_concordant": n_coding_ok,
        "concordance": None if coding_rate is None else round(coding_rate, 6),
        "target": 0.995,
        "pass": bool(coding_rate is not None and coding_rate >= 0.995 and n_coding >= 1000),
    }
    reason_counts: dict[str, int] = {}
    disagreements = []
    for row in compared:
        if row.get("concordant"):
            continue
        disagreements.append(
            {
                "sample_id": row["sample_id"],
                "variant": f"{row['chrom']}-{row['pos']}-{row['ref']}-{row['alt']}",
                "gene": row.get("gene"),
                "class": row.get("class"),
                "reasons": row.get("reasons"),
                "ours_so": row.get("ours_so"),
                "vep_so": row.get("vep_so"),
                "ours_hgvsc": row.get("ours_hgvsc"),
                "vep_hgvsc": row.get("vep_hgvsc"),
                "ours_hgvsp": row.get("ours_hgvsp"),
                "vep_hgvsp": row.get("vep_hgvsp"),
                "vep_transcript_id": row.get("vep_transcript_id"),
            }
        )
        for reason in row.get("reasons") or []:
            reason_counts[reason] = reason_counts.get(reason, 0) + 1
    summary = {
        "retrieved_at": utc_now(),
        "ensembl_rest": base,
        "vep_endpoint": "/vep/human/region",
        "clinvar": str(CLINVAR),
        "seed": SEED,
        "n_requested": N_MISSENSE + N_NONSENSE,
        "n_sampled": len(sample),
        "n_compared": n_compared,
        "n_unevaluable": len(rows) - n_compared,
        "n_concordant": n_concordant,
        "concordance": None if rate is None else round(rate, 6),
        "target": 0.995,
        "pass": bool(rate is not None and rate >= 0.995 and n_compared >= 2000),
        "rule": "All evaluable ClinVar missense/nonsense SNVs vs the VEP MANE/canonical transcript. Concordant if SO + HGVS c. + HGVS p. match after stripping transcript versions. Non-coding: missing HGVS on both sides counts as a match. VEP splice_region conjunction allowed if missense/stop_gained present.",
        "vep_coding": vep_coding,
        "scan": scan_meta,
        "n_transcripts_fetched": len(tx_cache),
        "counts_by_class": {
            "missense": sum(1 for row in compared if row.get("class") == "missense"),
            "nonsense": sum(1 for row in compared if row.get("class") == "nonsense"),
        },
        "disagreement_reasons": dict(sorted(reason_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
        "n_disagreements": len(disagreements),
        "disagreements": disagreements,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "consequence_vs_vep.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    public = {k: summary[k] for k in summary if k != "disagreements"}
    public["n_disagreements"] = len(disagreements)
    public["disagreement_examples"] = disagreements[:12]
    attach_summary(public)
    print(
        json.dumps(
            {
                "n_compared": n_compared,
                "n_concordant": n_concordant,
                "concordance": summary["concordance"],
                "pass": summary["pass"],
                "vep_coding": vep_coding,
                "n_disagreements": len(disagreements),
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
