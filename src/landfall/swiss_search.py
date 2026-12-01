"""Label-free homolog search against a FASTA library. Sequences only."""

from __future__ import annotations

import gzip
import heapq
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterator

from landfall.structure_features import kmer_set, min_containment

AA = set("ACDEFGHIKLMNPQRSTVWY")


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open(encoding="utf-8", errors="replace")


def parse_sp_acc(header: str) -> str:
    h = header[1:].strip() if header.startswith(">") else header.strip()
    parts = h.split("|")
    if len(parts) >= 2 and parts[0] in {"sp", "tr"}:
        return parts[1]
    return h.split()[0]


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    acc = ""
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if acc and chunks:
                    yield acc, "".join(chunks)
                acc = parse_sp_acc(line)
                chunks = []
            else:
                chunks.append(line.strip().upper().replace(" ", ""))
        if acc and chunks:
            yield acc, "".join(chunks)


def _clean(seq: str) -> str:
    return "".join(ch for ch in (seq or "").upper() if ch in AA)


def search_homologs(
    queries: dict[str, str],
    fasta: Path,
    *,
    seed_k: int = 5,
    min_seeds: int = 12,
    max_hits: int = 32,
    min_containment_k: float = 0.12,
    skip_acc: set[str] | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """One pass over FASTA. Keep the top hits per query by 4-mer min-containment."""
    skip_acc = skip_acc or set()
    q_ids = sorted(queries)
    q_seq = [_clean(queries[qid]) for qid in q_ids]
    q_kmers = [kmer_set(seq, 4) for seq in q_seq]
    seed_to_q: dict[str, set[int]] = defaultdict(set)
    for i, seq in enumerate(q_seq):
        if len(seq) < seed_k:
            continue
        for j in range(len(seq) - seed_k + 1):
            seed_to_q[seq[j : j + seed_k]].add(i)
    heaps: list[list[tuple[float, str, str]]] = [[] for _ in q_ids]
    n_lib = 0
    n_cand = 0
    for acc, raw in iter_fasta(fasta):
        n_lib += 1
        if acc in skip_acc or acc in queries:
            continue
        seq = _clean(raw)
        if len(seq) < seed_k:
            continue
        counts = [0] * len(q_ids)
        for j in range(len(seq) - seed_k + 1):
            for qi in seed_to_q.get(seq[j : j + seed_k], ()):
                counts[qi] += 1
        t_kmers = None
        for qi, n_seed in enumerate(counts):
            if n_seed < min_seeds:
                continue
            if q_seq[qi] == seq:
                continue
            n_cand += 1
            if t_kmers is None:
                t_kmers = kmer_set(seq, 4)
            score = min_containment(q_kmers[qi], t_kmers)
            if score < min_containment_k:
                continue
            heap = heaps[qi]
            item = (score, acc, seq)
            if len(heap) < max_hits:
                heapq.heappush(heap, item)
            elif score > heap[0][0]:
                heapq.heapreplace(heap, item)
        if n_lib % 50_000 == 0:
            filled = sum(1 for h in heaps if h)
            print({"scanned": n_lib, "queries_with_hits": filled, "candidates": n_cand}, flush=True)
    out: dict[str, list[dict[str, Any]]] = {}
    for qid, heap in zip(q_ids, heaps):
        hits = sorted(heap, key=lambda x: -x[0])
        out[qid] = [{"acc": acc, "containment": round(score, 6), "seq": seq} for score, acc, seq in hits]
    return out


def hits_from_mmseqs_m8(
    path: Path,
    queries: dict[str, str],
    library: dict[str, str],
    *,
    max_hits: int = 32,
    min_ident: float = 0.2,
) -> dict[str, list[dict[str, Any]]]:
    """Parse MMseqs2 / BLAST tab. `library` maps target accession to sequence."""
    buckets: dict[str, list[tuple[float, str]]] = {qid: [] for qid in queries}
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            qid, tid, ident_s = fields[0], fields[1], fields[2]
            if qid not in buckets or tid == qid:
                continue
            try:
                ident = float(ident_s)
            except ValueError:
                continue
            if ident < min_ident:
                continue
            seq = library.get(tid)
            if not seq or seq == queries.get(qid):
                continue
            buckets[qid].append((ident, tid))
    out: dict[str, list[dict[str, Any]]] = {}
    for qid, rows in buckets.items():
        rows.sort(key=lambda x: -x[0])
        seen: set[str] = set()
        hits: list[dict[str, Any]] = []
        for ident, tid in rows:
            if tid in seen:
                continue
            seen.add(tid)
            hits.append({"acc": tid, "ident": ident, "seq": library[tid]})
            if len(hits) >= max_hits:
                break
        out[qid] = hits
    return out


def library_subset(fasta: Path, wanted: set[str]) -> dict[str, str]:
    found: dict[str, str] = {}
    if not wanted:
        return found
    for acc, seq in iter_fasta(fasta):
        if acc in wanted:
            found[acc] = _clean(seq)
            if len(found) >= len(wanted):
                break
    return found
