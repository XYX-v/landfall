"""Minimal tabix (TBI) reader for HTTP Range slices. Never download a whole chromosome."""

from __future__ import annotations

import gzip
import io
import struct
from dataclasses import dataclass
from typing import Callable, Iterable

MAX_BGZF_BLOCK = 65536


def vo_coffset(virtual: int) -> int:
    return virtual >> 16


def vo_uoffset(virtual: int) -> int:
    return virtual & 0xFFFF


def virtual_offset(coffset: int, uoffset: int) -> int:
    return (coffset << 16) | (uoffset & 0xFFFF)


def gunzip_concat(data: bytes) -> bytes:
    """Decompress concatenated gzip/BGZF members (Python gzip.decompress keeps only the first)."""
    out = bytearray()
    bio = io.BytesIO(data)
    while bio.tell() < len(data):
        start = bio.tell()
        try:
            with gzip.GzipFile(fileobj=bio) as gf:
                chunk = gf.read()
        except (EOFError, OSError, gzip.BadGzipFile):
            break
        if not chunk and bio.tell() == start:
            break
        out.extend(chunk)
    return bytes(out)


def iter_bgzf_blocks(buf: bytes) -> Iterable[tuple[int, bytes]]:
    i = 0
    n = len(buf)
    while i + 18 <= n:
        if buf[i] != 0x1F or buf[i + 1] != 0x8B:
            raise ValueError(f"BGZF magic missing at {i}")
        flg = buf[i + 3]
        bsize = None
        if flg & 4:
            xlen = int.from_bytes(buf[i + 10 : i + 12], "little")
            extra = buf[i + 12 : i + 12 + xlen]
            j = 0
            while j + 4 <= len(extra):
                slen = int.from_bytes(extra[j + 2 : j + 4], "little")
                if extra[j] == 66 and extra[j + 1] == 67 and slen >= 2 and j + 4 + slen <= len(extra):
                    bsize = int.from_bytes(extra[j + 4 : j + 6], "little")
                    break
                j += 4 + slen
        if bsize is None:
            raise ValueError("BGZF BSIZE missing")
        blen = bsize + 1
        if i + blen > n:
            break
        yield i, gzip.decompress(buf[i : i + blen])
        i += blen


def reg2bins(beg: int, end: int) -> list[int]:
    """0-based half-open interval → TBI bin ids (BAM spec)."""
    if end <= beg:
        end = beg + 1
    end -= 1
    bins = [0]
    bins.extend(range(1 + (beg >> 26), 2 + (end >> 26)))
    bins.extend(range(9 + (beg >> 23), 10 + (end >> 23)))
    bins.extend(range(73 + (beg >> 20), 74 + (end >> 20)))
    bins.extend(range(585 + (beg >> 17), 586 + (end >> 17)))
    bins.extend(range(4681 + (beg >> 14), 4682 + (end >> 14)))
    return bins


@dataclass
class TabixRef:
    name: str
    bins: dict[int, list[tuple[int, int]]]
    ioff: list[int]


@dataclass
class TabixIndex:
    format: int
    col_seq: int
    col_beg: int
    col_end: int
    refs: list[TabixRef]
    by_name: dict[str, TabixRef]

    def chunks_for(self, contig: str, start_1based: int, end_1based: int) -> list[tuple[int, int]]:
        ref = self.by_name.get(contig) or self.by_name.get(contig.removeprefix("chr")) or self.by_name.get(f"chr{contig.removeprefix('chr')}")
        if ref is None:
            raise KeyError(f"contig {contig} not in TBI")
        beg = start_1based - 1
        end = end_1based
        wanted = set(reg2bins(beg, end))
        chunks: list[tuple[int, int]] = []
        for bin_id, pairs in ref.bins.items():
            if bin_id in wanted:
                chunks.extend(pairs)
        min_off = 0
        idx = beg >> 14
        if idx < len(ref.ioff):
            min_off = ref.ioff[idx]
        chunks = [(s, e) for s, e in chunks if e > min_off]
        chunks.sort()
        merged: list[list[int]] = []
        for s, e in chunks:
            if not merged or s > merged[-1][1]:
                merged.append([s, e])
            else:
                merged[-1][1] = max(merged[-1][1], e)
        return [(s, e) for s, e in merged]


def parse_tbi(data: bytes) -> TabixIndex:
    raw = gunzip_concat(data)
    if raw[:4] != b"TBI\x01":
        raise ValueError(f"not TBI: {raw[:4]!r}")
    n_ref, fmt, col_seq, col_beg, col_end, _meta, _skip, l_nm = struct.unpack_from("<8i", raw, 4)
    names_blob = raw[36 : 36 + l_nm]
    names = [n.decode("ascii") for n in names_blob.split(b"\x00") if n]
    off = 36 + l_nm
    refs: list[TabixRef] = []
    for i in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, off)[0]
        off += 4
        bins: dict[int, list[tuple[int, int]]] = {}
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, off)
            off += 8
            chunks = []
            for _ in range(n_chunk):
                beg, end = struct.unpack_from("<QQ", raw, off)
                off += 16
                chunks.append((beg, end))
            bins[bin_id] = chunks
        n_intv = struct.unpack_from("<i", raw, off)[0]
        off += 4
        ioff: list[int] = []
        if n_intv:
            ioff = list(struct.unpack_from(f"<{n_intv}Q", raw, off))
        off += 8 * n_intv
        name = names[i] if i < len(names) else str(i)
        refs.append(TabixRef(name=name, bins=bins, ioff=ioff))
    return TabixIndex(
        format=fmt,
        col_seq=col_seq,
        col_beg=col_beg,
        col_end=col_end,
        refs=refs,
        by_name={r.name: r for r in refs},
    )


def compressed_span(chunks: list[tuple[int, int]]) -> tuple[int, int]:
    if not chunks:
        return 0, 0
    start = vo_coffset(chunks[0][0])
    last_end = chunks[-1][1]
    stop = vo_coffset(last_end) + MAX_BGZF_BLOCK - 1
    return start, stop


def decode_region(buf: bytes, chunks: list[tuple[int, int]], *, file_start: int) -> str:
    """Decode BGZF bytes fetched from file_start into VCF text covering chunks."""
    blocks = list(iter_bgzf_blocks(buf))
    if not chunks:
        return ""
    vstart = chunks[0][0]
    vend = chunks[-1][1]
    text = bytearray()
    for rel_off, uncompressed in blocks:
        coffset = file_start + rel_off
        if coffset < vo_coffset(vstart):
            continue
        if coffset > vo_coffset(vend) or (coffset == vo_coffset(vend) and vo_uoffset(vend) == 0):
            break
        payload = uncompressed
        if coffset == vo_coffset(vstart):
            payload = payload[vo_uoffset(vstart) :]
        if coffset == vo_coffset(vend):
            keep = vo_uoffset(vend)
            if coffset == vo_coffset(vstart):
                keep -= vo_uoffset(vstart)
            payload = payload[: max(0, keep)]
        text.extend(payload)
    return text.decode("utf-8", errors="replace")


FetchRange = Callable[[int, int], bytes]


def fetch_region_text(
    index: TabixIndex,
    contig: str,
    start_1based: int,
    end_1based: int,
    fetch_range: FetchRange,
    *,
    max_bytes: int = 48 * 1024 * 1024,
) -> tuple[str, dict]:
    chunks = index.chunks_for(contig, start_1based, end_1based)
    if not chunks:
        return "", {"chunks": 0, "bytes_fetched": 0, "byte_start": None, "byte_end": None}
    byte_start, byte_end = compressed_span(chunks)
    span = byte_end - byte_start + 1
    if span > max_bytes:
        raise RuntimeError(f"tabix window {span} bytes exceeds cap {max_bytes}; refusing chromosome-scale fetch")
    buf = fetch_range(byte_start, byte_end)
    text = decode_region(buf, chunks, file_start=byte_start)
    meta = {
        "chunks": len(chunks),
        "bytes_fetched": len(buf),
        "byte_start": byte_start,
        "byte_end": byte_end,
        "span_requested": span,
    }
    return text, meta
