"""gnomAD v4 site AF for already-labelled L1 missense SNVs.

Orientation is chosen on train clusters only. The frozen test file is not rewritten.
A variant GraphQL does not return is left missing. It is never stored as AF=0.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.gnomad import from_graphql_variant, variant_id  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RAW, RESULTS, ensure_dirs  # noqa: E402

URL = "https://gnomad.broadinstitute.org/api"
DATASET = "gnomad_r4"
VCF = RAW / "clinvar.vcf.gz"
BATCH = 10
SLEEP_S = 6.2
RETRIES = 6
RETRY_S = 60.0


class RateLimit(RuntimeError):
    pass


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _coords(rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    wanted = {str(r["clinvar_id"]) for r in rows if r.get("clinvar_id")}
    found: dict[str, dict[str, Any]] = {}
    with gzip.open(VCF, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            chrom, pos, vid, ref, alt, _rest = (line.split("\t", 5) + [""] * 6)[:6]
            if vid not in wanted:
                continue
            alts = alt.upper().split(",")
            if len(alts) != 1 or len(ref) != 1 or len(alts[0]) != 1:
                found[vid] = {"status": "not_snv"}
            else:
                found[vid] = {
                    "status": "snv",
                    "variant_id": variant_id(chrom, int(pos), ref, alts[0]),
                    "chrom": str(chrom).removeprefix("chr"),
                    "pos": int(pos),
                    "ref": ref.upper(),
                    "alt": alts[0],
                }
            if len(found) == len(wanted):
                break
    return found


def _query(ids: list[str]) -> dict[str, Any]:
    fields = "variant_id exome { ac an } genome { ac an }"
    lines = [f'v{i}: variant(variantId: "{vid}", dataset: gnomad_r4) {{ {fields} }}' for i, vid in enumerate(ids)]
    body = json.dumps({"query": "query {\n" + "\n".join(lines) + "\n}"}).encode("utf-8")
    req = urllib.request.Request(
        URL,
        data=body,
        headers={"Accept": "application/json", "Content-Type": "application/json", "User-Agent": "Landfall/0.0.0 (research-teaching)"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            status = getattr(resp, "status", None) or resp.getcode()
            payload = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="replace")[:300]
        if exc.code == 429 or exc.code >= 500:
            raise RateLimit(f"HTTP {exc.code} {detail}") from exc
        if exc.code == 400 and len(ids) > 1:
            mid = len(ids) // 2
            left = _query(ids[:mid])
            right = _query(ids[mid:])
            return {**left, **right}
        if exc.code == 400 and len(ids) == 1:
            return {
                ids[0]: {
                    "variant_id": ids[0],
                    "found": False,
                    "af": None,
                    "ac": None,
                    "an": None,
                    "chosen": None,
                    "error": f"HTTP 400 {detail}",
                }
            }
        raise
    if int(status) == 429:
        raise RateLimit("HTTP 429")
    errors = payload.get("errors") or []
    blob = " ".join(str(err.get("message") or "") for err in errors).lower()
    if "rate" in blob or "429" in blob or "too many" in blob or "complexity" in blob or "overload" in blob:
        raise RateLimit(blob[:240] or "rate limit")
    data = payload.get("data") or {}
    out: dict[str, Any] = {}
    for i, vid in enumerate(ids):
        returned_id = str((data.get(f"v{i}") or {}).get("variant_id") or "")
        if returned_id and returned_id != vid:
            out[vid] = {
                "variant_id": vid,
                "found": False,
                "af": None,
                "ac": None,
                "an": None,
                "chosen": None,
                "error": f"id_mismatch:{returned_id}",
            }
            continue
        wrapped = {"data": {"variant": data.get(f"v{i}")}, "errors": [e for e in errors if (e.get("path") or [None])[0] == f"v{i}"]}
        parsed = from_graphql_variant(wrapped, variant_id_query=vid, dataset=DATASET)
        chosen = parsed.get("chosen")
        block = parsed.get(chosen) if chosen else None
        af = None if not block else block.get("af")
        # found with no allele number is not an observed frequency.
        if parsed.get("found") and (not block or block.get("an") in (None, 0)):
            parsed = {**parsed, "found": False, "error": "no allele number", "chosen": None}
            af = None
        out[vid] = {
            "variant_id": vid,
            "found": bool(parsed.get("found")) and af is not None,
            "af": af,
            "ac": None if not block else block.get("ac"),
            "an": None if not block else block.get("an"),
            "chosen": parsed.get("chosen") if af is not None else None,
            "error": parsed.get("error"),
        }
    return out


def _score(af: float | None, *, invert: bool) -> float | None:
    if af is None:
        return None
    raw = max(0.0, 1.0 - math.log10(float(af) + 1e-8) / math.log10(1e-8))
    return (1.0 - raw) if invert else raw


def _orient(train_rows: list[dict[str, Any]]) -> dict[str, Any]:
    y = [r["y"] for r in train_rows]
    fwd = auroc_auprc(y, [_score(r.get("af"), invert=False) for r in train_rows])
    rev = auroc_auprc(y, [_score(r.get("af"), invert=True) for r in train_rows])
    fa, ra = fwd.get("auroc"), rev.get("auroc")
    invert = False
    if fa is None and ra is not None:
        invert = True
    elif fa is not None and ra is not None and ra > fa:
        invert = True
    return {"invert": invert, "train_forward": fwd, "train_reverse": rev}


def run() -> dict[str, Any]:
    ensure_dirs()
    rows = _load(RESULTS / "models" / "l1" / "rows.json")
    coords = _coords(rows)
    cache = CACHE / "gnomad_af_rule"
    cache.mkdir(parents=True, exist_ok=True)
    by_id: dict[str, dict[str, Any]] = {}
    test_pending: list[str] = []
    train_pending: list[str] = []
    n_not_snv = 0
    n_no_coord = 0
    for row in rows:
        vid_key = str(row.get("clinvar_id") or "")
        loc = coords.get(vid_key)
        if loc is None:
            n_no_coord += 1
            continue
        if loc.get("status") != "snv":
            n_not_snv += 1
            continue
        gvid = loc["variant_id"]
        dest = cache / f"{gvid}.json"
        if dest.exists():
            by_id[gvid] = _load(dest)
            continue
        bucket = test_pending if row.get("split") == "test" else train_pending
        if gvid not in bucket:
            bucket.append(gvid)
    pending = test_pending + train_pending
    stopped = None
    queried = 0
    report_only = os.environ.get("LANDFALL_AF_REPORT_ONLY") == "1"
    if report_only:
        stopped = "report_only"
    else:
        try:
            for start in range(0, len(pending), BATCH):
                chunk = pending[start : start + BATCH]
                got = None
                for attempt in range(1, RETRIES + 1):
                    try:
                        got = _query(chunk)
                        break
                    except (RateLimit, urllib.error.URLError, TimeoutError) as exc:
                        if attempt == RETRIES:
                            raise
                        wait = RETRY_S * attempt
                        print(
                            json.dumps(
                                {"retry": attempt, "wait_s": wait, "reason": str(exc)[:120], "queried": queried},
                                ensure_ascii=False,
                            ),
                            flush=True,
                        )
                        time.sleep(wait)
                for vid, rec in (got or {}).items():
                    _write(cache / f"{vid}.json", rec)
                    by_id[vid] = rec
                queried += len(chunk)
                print(json.dumps({"queried": queried, "pending": len(pending)}, ensure_ascii=False), flush=True)
                time.sleep(SLEEP_S)
        except (RateLimit, urllib.error.URLError, TimeoutError) as exc:
            stopped = str(exc)[:300]
            print(json.dumps({"stopped": stopped, "queried": queried}, ensure_ascii=False), flush=True)

    joined = []
    for row in rows:
        loc = coords.get(str(row.get("clinvar_id") or ""))
        gvid = None if loc is None or loc.get("status") != "snv" else loc.get("variant_id")
        rec = by_id.get(gvid) if gvid else None
        af = None if not rec or not rec.get("found") else rec.get("af")
        joined.append({**row, "variant_id": gvid, "af": af, "af_found": bool(rec and rec.get("found"))})
    train = [r for r in joined if r.get("split") == "train"]
    test = [r for r in joined if r.get("split") == "test"]
    train_known = [r for r in train if r.get("af") is not None]
    orient = _orient(train_known) if train_known else {"invert": None, "train_forward": None, "train_reverse": None, "status": "no_train_af"}
    invert = bool(orient.get("invert"))
    test_scores = [_score(r.get("af"), invert=invert) for r in test]
    test_metrics = auroc_auprc([r["y"] for r in test], test_scores) if orient.get("invert") is not None else {"n": 0, "auroc": None, "auprc": None}
    payload = {
        "retrieved_at": utc_now(),
        "dataset": DATASET,
        "url": URL,
        "model_version_unchanged": "l1-small-0.3",
        "test_file_rewritten": False,
        "n_labelled": len(rows),
        "n_no_coord": n_no_coord,
        "n_not_snv": n_not_snv,
        "n_queried_this_run": queried,
        "n_cached": len(by_id),
        "stopped": stopped,
        "orientation": orient,
        "train_with_af": sum(1 for r in train if r.get("af") is not None),
        "train_not_found": sum(1 for r in train if r.get("variant_id") and r.get("af") is None and r.get("variant_id") in by_id),
        "test_with_af": sum(1 for r in test if r.get("af") is not None),
        "test_not_found": sum(1 for r in test if r.get("variant_id") and r.get("af") is None and r.get("variant_id") in by_id),
        "test_not_queried": sum(1 for r in test if r.get("variant_id") and r.get("variant_id") not in by_id),
        "test": test_metrics,
        "note": "Missing GraphQL variants stay missing and are dropped by the metric. They are not filled with AF=0. Orientation uses train rows that returned an allele number. A rate-limit stop means the test metric covers only the variants queried, not the full frozen test set, and does not replace l1-small-0.3.",
    }
    _write(RESULTS / "l1_af_rule.json", payload)
    print(json.dumps({k: payload[k] for k in ("stopped", "train_with_af", "test_with_af", "test", "orientation")}, ensure_ascii=False, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
