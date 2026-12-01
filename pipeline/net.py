"""HTTP helpers. Record what the network actually returned; never invent checksums."""

from __future__ import annotations

import hashlib
import json
import ssl
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

USER_AGENT = "Landfall/0.0.0 (research-teaching; +https://github.com/)"
TIMEOUT = 90


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _ctx() -> ssl.SSLContext:
    return ssl.create_default_context()


def _req(url: str, method: str = "GET", data: bytes | None = None, extra: dict[str, str] | None = None) -> urllib.request.Request:
    headers = {
        "User-Agent": USER_AGENT,
        "Accept": "*/*",
    }
    if extra:
        headers.update(extra)
    return urllib.request.Request(url, data=data, headers=headers, method=method)


def probe(url: str, timeout: int = 30) -> dict[str, Any]:
    """HEAD with GET fallback. Always returns a dict; never raises for HTTP errors."""
    out: dict[str, Any] = {
        "url": url,
        "probed_at": utc_now(),
        "ok": False,
        "status": None,
        "content_length": None,
        "content_type": None,
        "last_modified": None,
        "etag": None,
        "error": None,
        "method": "HEAD",
    }
    for method in ("HEAD", "GET"):
        out["method"] = method
        try:
            req = _req(url, method=method)
            if method == "GET":
                req.add_header("Range", "bytes=0-0")
            with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
                out["status"] = getattr(resp, "status", None) or resp.getcode()
                out["content_type"] = resp.headers.get("Content-Type")
                length = resp.headers.get("Content-Length")
                if method == "HEAD" and length:
                    out["content_length"] = int(length)
                cr = resp.headers.get("Content-Range")
                if cr and "/" in cr:
                    total = cr.split("/")[-1]
                    if total.isdigit():
                        out["content_length"] = int(total)
                out["last_modified"] = resp.headers.get("Last-Modified")
                out["etag"] = resp.headers.get("ETag")
                out["ok"] = 200 <= int(out["status"]) < 400
                if method == "GET":
                    resp.read(64)
                return out
        except urllib.error.HTTPError as exc:
            out["status"] = exc.code
            out["error"] = f"HTTP {exc.code}"
            out["content_type"] = exc.headers.get("Content-Type") if exc.headers else None
            if method == "HEAD" and exc.code in {403, 405, 501}:
                continue
            return out
        except Exception as exc:  # noqa: BLE001 — probe must not crash the pipeline
            out["error"] = f"{type(exc).__name__}: {exc}"
            if method == "HEAD":
                continue
            return out
    return out


def get_range(url: str, start: int, end: int, *, timeout: int = 180, retries: int = 3) -> tuple[bytes, dict[str, Any]]:
    """HTTP Range GET. Aborts if the server ignores Range and would send a chromosome-scale body."""
    if start < 0 or end < start:
        raise ValueError(f"invalid range {start}-{end}")
    want = end - start + 1
    extra = {"Range": f"bytes={start}-{end}"}
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = _req(url, extra=extra)
            with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
                status = getattr(resp, "status", None) or resp.getcode()
                length_hdr = resp.headers.get("Content-Length")
                if status == 200 and length_hdr and int(length_hdr) > want + 1024:
                    raise RuntimeError(f"server ignored Range on {url}: Content-Length={length_hdr}")
                chunks: list[bytes] = []
                remaining = want if status == 200 else want + 1024
                while remaining > 0:
                    block = resp.read(min(256 * 1024, remaining))
                    if not block:
                        break
                    chunks.append(block)
                    remaining -= len(block)
                payload = b"".join(chunks)
                if len(payload) > want + 65536:
                    raise RuntimeError(f"range body too large: {len(payload)} for {want} requested")
                meta = {
                    "url": url,
                    "status": status,
                    "content_type": resp.headers.get("Content-Type"),
                    "content_range": resp.headers.get("Content-Range"),
                    "retrieved_at": utc_now(),
                    "bytes": len(payload),
                    "range": f"{start}-{end}",
                }
                return payload, meta
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Range GET failed {url} bytes={start}-{end}: {last_err}") from last_err


def get_bytes(url: str, *, timeout: int = TIMEOUT, extra: dict[str, str] | None = None, retries: int = 3) -> tuple[bytes, dict[str, Any]]:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = _req(url, extra=extra)
            with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
                payload = resp.read()
                meta = {
                    "url": url,
                    "status": getattr(resp, "status", None) or resp.getcode(),
                    "content_type": resp.headers.get("Content-Type"),
                    "retrieved_at": utc_now(),
                    "bytes": len(payload),
                }
                return payload, meta
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed {url}: {last_err}") from last_err


def get_json(url: str, **kwargs: Any) -> tuple[Any, dict[str, Any]]:
    extra = dict(kwargs.pop("extra", None) or {})
    extra.setdefault("Accept", "application/json")
    payload, meta = get_bytes(url, extra=extra, **kwargs)
    return json.loads(payload.decode("utf-8")), meta


def post_json(url: str, body: dict[str, Any], *, timeout: int = TIMEOUT) -> tuple[Any, dict[str, Any]]:
    data = json.dumps(body).encode("utf-8")
    extra = {"Accept": "application/json", "Content-Type": "application/json"}
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            req = _req(url, method="POST", data=data, extra=extra)
            with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
                payload = resp.read()
                meta = {
                    "url": url,
                    "status": getattr(resp, "status", None) or resp.getcode(),
                    "content_type": resp.headers.get("Content-Type"),
                    "retrieved_at": utc_now(),
                    "bytes": len(payload),
                    "method": "POST",
                }
                return json.loads(payload.decode("utf-8")), meta
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"POST failed {url}: {last_err}") from last_err


def download_file(
    url: str,
    dest: Path,
    *,
    timeout: int = 300,
    expected_md5: str | None = None,
    expected_size: int | None = None,
) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    if dest.exists() and dest.stat().st_size > 0 and not part.exists():
        size = dest.stat().st_size
        complete = expected_size is None or size == expected_size
        if complete:
            sha = hashlib.sha256()
            md5 = hashlib.md5()
            with dest.open("rb") as already:
                while True:
                    chunk = already.read(1024 * 1024)
                    if not chunk:
                        break
                    sha.update(chunk)
                    md5.update(chunk)
            return {
                "url": url,
                "path": str(dest),
                "ok": True,
                "status": "reused",
                "bytes": size,
                "sha256": sha.hexdigest(),
                "md5": md5.hexdigest(),
                "md5_verified_against_provider": expected_md5.lower() == md5.hexdigest() if expected_md5 else None,
                "retrieved_at": utc_now(),
                "reused": True,
                "content_length": expected_size,
            }
        dest.replace(part)
    existing = part.stat().st_size if part.exists() else 0
    headers: dict[str, str] = {}
    if existing:
        headers["Range"] = f"bytes={existing}-"

    sha = hashlib.sha256()
    md5 = hashlib.md5()
    if existing:
        with part.open("rb") as already:
            while True:
                chunk = already.read(1024 * 1024)
                if not chunk:
                    break
                sha.update(chunk)
                md5.update(chunk)

    retrieved_at = utc_now()
    status = None
    content_length = None
    try:
        req = _req(url, extra=headers)
        with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
            status = getattr(resp, "status", None) or resp.getcode()
            if existing and status == 200:
                existing = 0
                sha = hashlib.sha256()
                md5 = hashlib.md5()
                mode = "wb"
            else:
                mode = "ab" if existing and status == 206 else "wb"
                if mode == "wb":
                    existing = 0
                    sha = hashlib.sha256()
                    md5 = hashlib.md5()
            length = resp.headers.get("Content-Length")
            if length:
                content_length = int(length) + (existing if status == 206 else 0)
            with part.open(mode) as handle:
                n = existing
                last_print = time.time()
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
                    sha.update(chunk)
                    md5.update(chunk)
                    n += len(chunk)
                    now = time.time()
                    if now - last_print > 2:
                        mb = n / (1024 * 1024)
                        total = f"/{content_length / (1024 * 1024):.1f}" if content_length else ""
                        print(f"  {dest.name}: {mb:.1f}{total} MB", flush=True)
                        last_print = now
    except Exception as exc:  # noqa: BLE001
        return {
            "url": url,
            "path": str(dest),
            "ok": False,
            "status": status,
            "error": f"{type(exc).__name__}: {exc}",
            "bytes": part.stat().st_size if part.exists() else 0,
            "retrieved_at": retrieved_at,
        }

    digest_sha = sha.hexdigest()
    digest_md5 = md5.hexdigest()
    size = part.stat().st_size
    md5_ok = expected_md5.lower() == digest_md5 if expected_md5 else None
    want = expected_size if expected_size is not None else content_length
    if want is not None and size != want:
        return {
            "url": url,
            "path": str(part),
            "ok": False,
            "status": status,
            "error": "incomplete_download",
            "bytes": size,
            "sha256": digest_sha,
            "md5": digest_md5,
            "retrieved_at": retrieved_at,
            "content_length": want,
        }
    if expected_md5 and not md5_ok:
        return {
            "url": url,
            "path": str(part),
            "ok": False,
            "status": status,
            "error": "md5_mismatch",
            "expected_md5": expected_md5.lower(),
            "md5": digest_md5,
            "sha256": digest_sha,
            "bytes": size,
            "retrieved_at": retrieved_at,
            "content_length": content_length,
        }
    moved = False
    for attempt in range(6):
        try:
            part.replace(dest)
            moved = True
            break
        except PermissionError:
            time.sleep(0.4 * (attempt + 1))
            if dest.exists() and dest.stat().st_size > 0:
                try:
                    part.unlink()
                except OSError:
                    pass
                moved = True
                break
    if not moved:
        if dest.exists() and dest.stat().st_size > 0:
            try:
                part.unlink()
            except OSError:
                pass
        else:
            return {
                "url": url,
                "path": str(part),
                "ok": False,
                "status": status,
                "error": "replace_locked",
                "bytes": size,
                "sha256": digest_sha,
                "md5": digest_md5,
                "retrieved_at": retrieved_at,
                "content_length": content_length,
            }
    return {
        "url": url,
        "path": str(dest),
        "ok": True,
        "status": status,
        "bytes": size,
        "sha256": digest_sha,
        "md5": digest_md5,
        "md5_verified_against_provider": md5_ok,
        "retrieved_at": retrieved_at,
        "content_length": content_length,
    }
