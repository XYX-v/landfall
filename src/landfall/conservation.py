"""Site conservation from homologs. Never invent scores; missing homologs stay None."""

from __future__ import annotations

import math
import shutil
from typing import Any

import numpy as np

from landfall.structure_features import BLOSUM62, kmer_set, min_containment

GAP = -8
NW_LIMIT = 900
FULL_NW = 900
BAND_EXTRA = 400
NEG = -1_000_000
_AA = "ACDEFGHIKLMNPQRSTVWY"
_BLOSUM_TAB = np.full((256, 256), -4, dtype=np.int16)
for _a in _AA:
    for _b in _AA:
        _BLOSUM_TAB[ord(_a), ord(_b)] = int(BLOSUM62.get((_a, _b), -4))
    _BLOSUM_TAB[ord(_a), ord("-")] = GAP
    _BLOSUM_TAB[ord("-"), ord(_a)] = GAP
_BLOSUM_TAB[ord("-"), ord("-")] = GAP


def mmseqs_available() -> bool:
    return shutil.which("mmseqs") is not None or shutil.which("hmmsearch") is not None


def conservation_method() -> dict[str, Any]:
    if shutil.which("mmseqs"):
        return {"tool": "mmseqs", "available": True}
    if shutil.which("hmmsearch"):
        return {"tool": "hmmsearch", "available": True}
    return {
        "tool": "panel_cluster_nw",
        "available": True,
        "note": "MMseqs2/HMMER not on PATH. Conservation is Shannon occupancy from Needleman–Wunsch of 4-mer cluster homologs in the training panel. Sequences longer than 900 use a band of 400 plus the length difference so C-terminal columns are not dropped.",
    }


def _blosum(a: str, b: str) -> int:
    if a == "-" or b == "-":
        return GAP
    return int(BLOSUM62.get((a, b), -4))


def _band_width(n: int, m: int) -> int:
    if max(n, m) <= FULL_NW:
        return max(n, m)
    return BAND_EXTRA + abs(n - m)


def needleman_wunsch(a: str, b: str) -> tuple[str, str]:
    """Global alignment. Sequences longer than 900 use a band so C-terminal columns exist."""
    a = (a or "").replace("X", "").replace("*", "")
    b = (b or "").replace("X", "").replace("*", "")
    if not a or not b:
        return a, b
    n, m = len(a), len(b)
    w = _band_width(n, m)
    score = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    ptr = np.zeros((n + 1, m + 1), dtype=np.int8)
    score[0, 0] = 0
    for i in range(1, n + 1):
        if i <= w:
            score[i, 0] = i * GAP
            ptr[i, 0] = 1
    for j in range(1, m + 1):
        if j <= w:
            score[0, j] = j * GAP
            ptr[0, j] = 2
    aa = np.frombuffer(a.encode("ascii"), dtype=np.uint8)
    bb = np.frombuffer(b.encode("ascii"), dtype=np.uint8)
    for i in range(1, n + 1):
        j0 = max(1, i - w)
        j1 = min(m, i + w)
        ai = int(aa[i - 1])
        for j in range(j0, j1 + 1):
            diag = int(score[i - 1, j - 1]) + int(_BLOSUM_TAB[ai, int(bb[j - 1])])
            up = int(score[i - 1, j]) + GAP
            left = int(score[i, j - 1]) + GAP
            if diag >= up and diag >= left:
                score[i, j] = diag
                ptr[i, j] = 0
            elif up >= left:
                score[i, j] = up
                ptr[i, j] = 1
            else:
                score[i, j] = left
                ptr[i, j] = 2
    i, j = n, m
    oa: list[str] = []
    ob: list[str] = []
    guard = 0
    limit = n + m + 4
    while (i > 0 or j > 0) and guard < limit:
        guard += 1
        if i > 0 and j > 0 and ptr[i, j] == 0 and score[i, j] > NEG // 2:
            oa.append(a[i - 1])
            ob.append(b[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or ptr[i, j] == 1 or score[i, j - 1] <= NEG // 2):
            oa.append(a[i - 1])
            ob.append("-")
            i -= 1
        elif j > 0:
            oa.append("-")
            ob.append(b[j - 1])
            j -= 1
        else:
            break
    oa.reverse()
    ob.reverse()
    return "".join(oa), "".join(ob)


def shannon_occupancy(column: str) -> float:
    """1 - normalized Shannon entropy over amino acids (gaps ignored)."""
    counts: dict[str, int] = {}
    n = 0
    for ch in column:
        if ch in {"-", "X", "*", "."}:
            continue
        counts[ch] = counts.get(ch, 0) + 1
        n += 1
    if n < 2:
        return 0.0 if n == 0 else 1.0
    ent = 0.0
    for c in counts.values():
        p = c / n
        ent -= p * math.log(p, 2)
    return max(0.0, min(1.0, 1.0 - ent / math.log(20, 2)))


def wt_frequency(column: str, wt: str) -> float | None:
    n = 0
    k = 0
    for ch in column:
        if ch in {"-", "X", "*", "."}:
            continue
        n += 1
        if ch == wt:
            k += 1
    if n == 0:
        return None
    return k / n


def mut_logratio(column: str, wt: str, mut: str) -> float | None:
    """log((f_wt + eps) / (f_mut + eps)). Positive means the wild type is more common."""
    n = 0
    n_wt = 0
    n_mut = 0
    for ch in column:
        if ch in {"-", "X", "*", "."}:
            continue
        n += 1
        if ch == wt:
            n_wt += 1
        if ch == mut:
            n_mut += 1
    if n == 0:
        return None
    eps = 0.5 / n
    return math.log((n_wt / n + eps) / (n_mut / n + eps))


def cluster_homologs(seqs: dict[str, str], cluster_of: dict[str, str], *, min_containment_k: float = 0.12) -> dict[str, list[str]]:
    kmers = {sid: kmer_set(seq, 4) for sid, seq in seqs.items()}
    out: dict[str, list[str]] = {sid: [] for sid in seqs}
    ids = sorted(seqs)
    for i, a in enumerate(ids):
        ca = cluster_of.get(a)
        for b in ids[i + 1 :]:
            if cluster_of.get(b) != ca:
                continue
            if min_containment(kmers[a], kmers[b]) < min_containment_k:
                continue
            out[a].append(b)
            out[b].append(a)
    return out


def payload_from_columns(seq: str, cols: list[list[str]], n_hom: int) -> dict[str, Any]:
    cons: list[float | None] = []
    wt_freq: list[float | None] = []
    depth: list[int] = []
    gap_frac: list[float | None] = []
    length = len(seq)
    for i, col in enumerate(cols):
        text = "".join(col)
        n_gap = sum(1 for ch in text if ch in {"-", "X", "*", "."})
        n_aa = len(text) - n_gap
        n_other = max(0, len(col) - 1)
        if n_hom == 0 or n_other == 0:
            depth.append(0)
            gap_frac.append(None)
            cons.append(None)
            wt_freq.append(None)
        else:
            depth.append(n_aa)
            gap_frac.append(None if not text else round(n_gap / len(text), 6))
            cons.append(round(shannon_occupancy(text), 6))
            wt_freq.append(wt_frequency(text, seq[i] if i < length else "X"))
    return {
        "n_homologs": n_hom,
        "cons": cons,
        "wt_freq": wt_freq,
        "depth": depth,
        "gap_frac": gap_frac,
        "columns": None if n_hom == 0 else ["".join(c) for c in cols],
    }


def columns_from_local_hits(seq: str, hits: list[dict[str, Any]], *, max_homologs: int = 32) -> dict[str, Any]:
    """Fill query columns from MMseqs/BLAST local alignments (1-based qstart, qaln/taln)."""
    seq = seq or ""
    length = len(seq)
    cols = [[seq[i]] for i in range(length)]
    n_hom = 0
    used: list[str] = []
    for hit in hits:
        if n_hom >= max(0, int(max_homologs)):
            break
        qaln = hit.get("qaln") or ""
        taln = hit.get("taln") or ""
        if not qaln or not taln or len(qaln) != len(taln):
            continue
        try:
            qstart = int(hit.get("qstart") or 1)
        except (TypeError, ValueError):
            qstart = 1
        qi = qstart - 1
        for ca, cb in zip(qaln, taln):
            if ca == "-":
                continue
            if 0 <= qi < length:
                cols[qi].append(cb)
            qi += 1
        n_hom += 1
        used.append(str(hit.get("acc") or ""))
    out = payload_from_columns(seq, cols, n_hom)
    out["hit_acc"] = used
    return out


def columns_from_homologs(seq: str, homolog_seqs: list[str], *, max_homologs: int = 8) -> dict[str, Any]:
    """Query-centric pairwise alignments. Homologs identical to the query are skipped."""
    seq = seq or ""
    length = len(seq)
    cols = [[seq[i]] for i in range(length)]
    n_hom = 0
    used: list[int] = []
    for other in homolog_seqs:
        if n_hom >= max(0, int(max_homologs)):
            break
        other = (other or "").replace("X", "").replace("*", "")
        if not other or other == seq:
            continue
        qa, qb = needleman_wunsch(seq, other)
        qi = 0
        for ca, cb in zip(qa, qb):
            if ca == "-":
                continue
            if qi < length:
                cols[qi].append(cb)
            qi += 1
        n_hom += 1
        used.append(len(other))
    out = payload_from_columns(seq, cols, n_hom)
    out["homolog_lengths"] = used
    return out


def per_site_conservation(seqs: dict[str, str], cluster_of: dict[str, str], *, max_homologs: int = 8) -> dict[str, dict[str, Any]]:
    """Query-centric pairwise alignments against cluster homologs."""
    homologs = cluster_homologs(seqs, cluster_of)
    payload: dict[str, dict[str, Any]] = {}
    for sid, seq in seqs.items():
        others = [seqs.get(hid) or "" for hid in (homologs.get(sid) or [])]
        payload[sid] = columns_from_homologs(seq, others, max_homologs=max_homologs)
    return payload


def _empty_site() -> dict[str, float | None]:
    return {
        "cons": None,
        "wt_freq": None,
        "mut_logratio": None,
        "cons_missing": 1.0,
        "msa_depth": None,
        "msa_gap_frac": None,
    }


def site_scores(rec: dict[str, Any] | None, pos: int, wt: str, mut: str) -> dict[str, float | None]:
    if not rec:
        return _empty_site()
    idx = pos - 1
    cons = rec.get("cons") or []
    wt_freq = rec.get("wt_freq") or []
    columns = rec.get("columns")
    depth = rec.get("depth") or []
    gap_frac = rec.get("gap_frac") or []
    c = cons[idx] if 0 <= idx < len(cons) else None
    f = wt_freq[idx] if 0 <= idx < len(wt_freq) else None
    lr = None
    if c is not None and columns and 0 <= idx < len(columns):
        lr = mut_logratio(columns[idx], wt, mut)
    d = depth[idx] if 0 <= idx < len(depth) else None
    g = gap_frac[idx] if 0 <= idx < len(gap_frac) else None
    if d is None and columns and 0 <= idx < len(columns):
        col = columns[idx]
        d = sum(1 for ch in col if ch not in {"-", "X", "*", "."})
        g = None if not col else round(sum(1 for ch in col if ch in {"-", "X", "*", "."}) / len(col), 6)
    missing = 1.0 if c is None else 0.0
    return {
        "cons": c,
        "wt_freq": f,
        "mut_logratio": lr,
        "cons_missing": missing,
        "msa_depth": None if d is None else float(d),
        "msa_gap_frac": g,
    }
