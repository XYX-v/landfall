"""Swiss-Prot homolog columns for L1/L2/L3 proteins. Sequence-only; no labels."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import columns_from_homologs, columns_from_local_hits  # noqa: E402
from landfall.swiss_search import search_homologs  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.evo_proteins import with_sequence  # noqa: E402
from pipeline.net import download_file, get_bytes, utc_now  # noqa: E402
from pipeline.paths import CACHE, RAW, RESULTS, ensure_dirs  # noqa: E402

SPROT_URL = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"
SPROT_MD5_URL = SPROT_URL + ".md5"
SPROT_PATH = RAW / "uniprot_sprot.fasta.gz"
HIT_DIR = CACHE / "swiss_hits"
MSA_DIR = CACHE / "swiss_msa"
MAX_HOMOLOGS = 32


def _load_md5() -> str | None:
    try:
        payload, meta = get_bytes(SPROT_MD5_URL, timeout=60)
    except Exception as exc:  # noqa: BLE001
        print({"md5_probe": "fail", "error": str(exc)}, flush=True)
        return None
    text = payload.decode("utf-8", errors="replace").strip()
    token = text.split()[0] if text else ""
    print({"md5_probe": meta, "token": token[:32]}, flush=True)
    return token if len(token) == 32 else None


def ensure_sprot() -> dict:
    ensure_dirs()
    expected = _load_md5()
    rec = download_file(SPROT_URL, SPROT_PATH, timeout=1800, expected_md5=expected)
    (RESULTS / "swissprot_download.json").write_text(json.dumps(rec, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print({"sprot": rec.get("ok"), "bytes": rec.get("bytes"), "reused": rec.get("reused")}, flush=True)
    return rec


def _write_query_fasta(proteins: list[dict], dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for rec in proteins:
        lines.append(f">{rec['uniprot']}")
        seq = rec["seq"]
        for i in range(0, len(seq), 60):
            lines.append(seq[i : i + 60])
    dest.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _docker_mmseqs(query_fa: Path, sprot: Path, out_m8: Path) -> dict:
    import gzip

    work = Path(r"C:\Users\XYX-v.v\AppData\Local\Temp\landfall-mmseqs")
    work.mkdir(parents=True, exist_ok=True)
    q_copy = work / "query.fasta"
    db_copy = work / "sprot.fasta"
    shutil.copy2(query_fa, q_copy)
    if not db_copy.exists() or db_copy.stat().st_size < 1000:
        print({"decompress": str(sprot)}, flush=True)
        with gzip.open(sprot, "rb") as src, db_copy.open("wb") as dest:
            shutil.copyfileobj(src, dest)
    mount = str(work).replace("\\", "/")
    cmd = [
        "docker",
        "run",
        "--rm",
        "-v",
        f"{mount}:/mmseqs",
        "soedinglab/mmseqs2",
        "/usr/local/bin/mmseqs",
        "easy-search",
        "/mmseqs/query.fasta",
        "/mmseqs/sprot.fasta",
        "/mmseqs/hits.m8",
        "/mmseqs/tmp",
        "--threads",
        "8",
        "-s",
        "5.7",
        "--max-seqs",
        str(MAX_HOMOLOGS),
        "--min-seq-id",
        "0.2",
        "-e",
        "1e-5",
        "--format-output",
        "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,qaln,taln",
    ]
    print({"mmseqs_cmd": cmd}, flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    log = {
        "returncode": proc.returncode,
        "stdout_tail": (proc.stdout or "")[-2000:],
        "stderr_tail": (proc.stderr or "")[-2000:],
    }
    src = work / "hits.m8"
    if proc.returncode == 0 and src.exists():
        out_m8.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, out_m8)
        log["hits_path"] = str(out_m8)
        log["hits_bytes"] = out_m8.stat().st_size
    return log


def _m8_query_ids(path: Path) -> set[str]:
    ids: set[str] = set()
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip():
                continue
            ids.add(line.split("\t", 1)[0])
    return ids


def parse_mmseqs_aln(path: Path, queries: dict[str, str]) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {qid: [] for qid in queries}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 14:
                continue
            qid, tid = fields[0], fields[1]
            if "|" in tid:
                parts = tid.split("|")
                tid = parts[1] if len(parts) >= 2 else tid
            if qid not in out or tid == qid or len(out[qid]) >= MAX_HOMOLOGS:
                continue
            try:
                ident = float(fields[2])
                qstart = int(fields[6])
            except ValueError:
                continue
            out[qid].append(
                {
                    "acc": tid,
                    "ident": ident,
                    "qstart": qstart,
                    "qend": fields[7],
                    "qaln": fields[12],
                    "taln": fields[13],
                }
            )
    return out


def _align_one(rec: dict, hits: list[dict]) -> dict:
    if hits and hits[0].get("qaln"):
        doc = columns_from_local_hits(rec["seq"], hits, max_homologs=MAX_HOMOLOGS)
        method = "mmseqs_local"
        hit_acc = doc.get("hit_acc") or [h.get("acc") for h in hits[: doc["n_homologs"]]]
    else:
        seqs = [h["seq"] for h in hits if h.get("seq")]
        cap = 8 if len(rec["seq"]) > 900 else MAX_HOMOLOGS
        doc = columns_from_homologs(rec["seq"], seqs, max_homologs=cap)
        method = "swissprot_nw"
        hit_acc = [h.get("acc") for h in hits[: doc["n_homologs"]]]
    n_sites = len(rec["seq"])
    n_with = sum(1 for c in (doc.get("cons") or []) if c is not None)
    return {
        "uniprot": rec["uniprot"],
        "symbol": rec.get("symbol"),
        "length": n_sites,
        "n_homologs": doc["n_homologs"],
        "n_sites_with_cons": n_with,
        "coverage": None if n_sites == 0 else n_with / n_sites,
        "hit_acc": hit_acc,
        "cons": doc["cons"],
        "wt_freq": doc["wt_freq"],
        "depth": doc["depth"],
        "gap_frac": doc["gap_frac"],
        "columns": doc["columns"],
        "method": method,
    }


def main() -> int:
    ensure_dirs()
    HIT_DIR.mkdir(parents=True, exist_ok=True)
    MSA_DIR.mkdir(parents=True, exist_ok=True)
    sprot = ensure_sprot()
    if not sprot.get("ok"):
        payload = {"retrieved_at": utc_now(), "status": "download_fail", "sprot": sprot, "official_test_used": False}
        (RESULTS / "swiss_msa.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(payload, ensure_ascii=False, default=str), flush=True)
        return 1
    scope = sys.argv[1] if len(sys.argv) > 1 else "l1"
    proteins = with_sequence(scope)
    have = []
    need = []
    for rec in proteins:
        dest = MSA_DIR / f"{rec['uniprot']}.json"
        if dest.exists() and dest.stat().st_size > 100:
            have.append(rec)
        else:
            need.append(rec)
    print({"scope": scope, "n_proteins": len(proteins), "n_have": len(have), "n_need": len(need), "n_l1": sum("l1" in p["sources"] for p in proteins)}, flush=True)
    method = "reused"
    mmseqs_log = None
    hits_by: dict[str, list[dict]] = {}
    if need:
        query_fa = HIT_DIR / f"query_{scope}.fasta"
        _write_query_fasta(need, query_fa)
        queries = {p["uniprot"]: p["seq"] for p in need}
        skip = set(queries)
        m8 = HIT_DIR / f"hits_{scope}.m8"
        method = "kmer_min_containment"
        if m8.exists() and m8.stat().st_size > 0:
            need_ids = set(queries)
            m8_qids = _m8_query_ids(m8)
            overlap = need_ids & m8_qids
            n_need = len(need_ids)
            match = n_need > 0 and len(overlap) >= max(1, int(0.75 * n_need))
            print(
                {
                    "m8_need": n_need,
                    "m8_queries": len(m8_qids),
                    "m8_overlap": len(overlap),
                    "m8_match": match,
                },
                flush=True,
            )
            if match:
                hits_by = parse_mmseqs_aln(m8, queries)
                n_covered = sum(1 for rec in need if hits_by.get(rec["uniprot"]))
                if n_covered >= max(1, int(0.75 * len(need))):
                    method = "mmseqs2"
                    mmseqs_log = {
                        "reused_m8": True,
                        "hits_bytes": m8.stat().st_size,
                        "n_covered": n_covered,
                        "m8_queries": len(m8_qids),
                        "m8_overlap": len(overlap),
                    }
                    print({"method": method, "reused_m8": True, "n_with_hits": n_covered}, flush=True)
                else:
                    hits_by = {}
            else:
                hits_by = {}
                print({"method": "mmseqs2_rerun", "reason": "m8 query set != need"}, flush=True)
        if method != "mmseqs2":
            try:
                mmseqs_log = _docker_mmseqs(query_fa, SPROT_PATH, m8)
            except Exception as exc:  # noqa: BLE001
                mmseqs_log = {"error": f"{type(exc).__name__}: {exc}"}
            if mmseqs_log and mmseqs_log.get("returncode") == 0 and m8.exists() and m8.stat().st_size > 0:
                hits_by = parse_mmseqs_aln(m8, queries)
                method = "mmseqs2"
                print({"method": method, "n_with_hits": sum(1 for rec in need if hits_by.get(rec["uniprot"]))}, flush=True)
        if method != "mmseqs2" or sum(1 for rec in need if hits_by.get(rec["uniprot"])) < max(1, len(need) // 4):
            print({"method": "kmer_fallback_start"}, flush=True)
            hits_by = search_homologs(queries, SPROT_PATH, max_hits=MAX_HOMOLOGS, skip_acc=skip)
            method = "kmer_min_containment"
            print({"method": method, "n_with_hits": sum(1 for rec in need if hits_by.get(rec["uniprot"]))}, flush=True)
        for rec in need:
            dest = MSA_DIR / f"{rec['uniprot']}.json"
            doc = _align_one(rec, hits_by.get(rec["uniprot"]) or [])
            dest.write_text(json.dumps(doc, ensure_ascii=False) + "\n", encoding="utf-8")
            print({"aligned": rec["uniprot"], "n_homologs": doc["n_homologs"], "coverage": doc["coverage"]}, flush=True)
    summaries = []
    n_sites = 0
    n_with = 0
    for rec in proteins:
        dest = MSA_DIR / f"{rec['uniprot']}.json"
        doc = json.loads(dest.read_text(encoding="utf-8")) if dest.exists() else {"length": rec["length"], "n_homologs": 0, "n_sites_with_cons": 0, "coverage": 0.0, "uniprot": rec["uniprot"], "symbol": rec.get("symbol")}
        n_sites += int(doc.get("length") or 0)
        n_with += int(doc.get("n_sites_with_cons") or 0)
        summaries.append({k: doc.get(k) for k in ("uniprot", "symbol", "length", "n_homologs", "n_sites_with_cons", "coverage")})
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "status": "ok",
        "official_test_used": False,
        "library": "Swiss-Prot",
        "library_path": str(SPROT_PATH),
        "sprot": {k: sprot.get(k) for k in ("url", "bytes", "sha256", "md5", "ok", "reused")},
        "method": method,
        "max_homologs": MAX_HOMOLOGS,
        "scope": scope,
        "n_have": len(have),
        "n_need": len(need),
        "n_proteins": len(proteins),
        "n_sites": n_sites,
        "n_sites_with_cons": n_with,
        "site_coverage": None if n_sites == 0 else n_with / n_sites,
        "mmseqs": mmseqs_log,
        "proteins": summaries,
        "note": "Label-free. Existing per-protein caches are not overwritten. Query accessions and identical sequences excluded. Test-protein orthologs may be in Swiss-Prot.",
    }
    out_name = "swiss_msa.json" if scope == "l1" else f"swiss_msa_{scope}.json"
    (RESULTS / out_name).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "method", "n_proteins", "site_coverage")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
