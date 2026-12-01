"""Sequential overnight download of remaining whitelist files. Resume-safe. Never genome VCF / 64GB GFA."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.download_whitelist import first_ok, sources  # noqa: E402
from pipeline.manifest import upsert  # noqa: E402
from pipeline.net import download_file, utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402

OVERNIGHT = Path(r"E:\生物信息学\overnight_raw")
STATUS = OVERNIGHT / "STATUS.txt"
LOG = RESULTS / "overnight_download.json"

JOBS = [
    {
        "id": "alphafold_human_proteome",
        "dest": RAW / "UP000005640_9606_HUMAN_v6.tar",
        "why": "Landfall 250 genes / L2 structures",
    },
    {
        "id": "gtex_v8_transcript_tpm",
        "dest": RAW / "GTEx_Analysis_2017-06-05_v8_RSEMv1.3.0_transcript_tpm.gct.gz",
        "why": "Landfall isoform median TPM (open bulk file)",
    },
    {
        "id": "hprc_mc_grch38_wave_vcf",
        "dest": OVERNIGHT / "hprc" / "hprc-v2.1-mc-grch38.wave.vcf.gz",
        "why": "PanLoom later linear contrast (same graph, not independent short-read VCF)",
        "tbi": True,
    },
    {
        "id": "hprc_mc_grch38_sv_gfa",
        "dest": OVERNIGHT / "hprc" / "hprc-v2.1-mc-grch38.sv.gfa.gz",
        "why": "PanLoom default SV rGFA, not 64GB base GFA",
    },
    {
        "id": "gnomad_v4_1_constraint_tsv",
        "dest": RAW / "gnomad.v4.1.constraint_metrics.tsv",
        "why": "Landfall gene constraint table, not a VCF",
    },
    {
        "id": "gencode_v47_gtf",
        "dest": OVERNIGHT / "gencode" / "gencode.v47.annotation.gtf.gz",
        "why": "PanLoom gene-on-graph later",
    },
    {
        "id": "gtex_v8_sample_attributes",
        "dest": RAW / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
        "why": "Needed to compute GTEx tissue medians from transcript TPM",
    },
    {
        "id": "sifts_pdb_chain_uniprot",
        "dest": RAW / "pdb_chain_uniprot.tsv.gz",
        "why": "Landfall PDB↔UniProt residue mapping",
    },
]


def write_status(rows: list[dict[str, Any]], current: str | None) -> None:
    OVERNIGHT.mkdir(parents=True, exist_ok=True)
    lines = [
        "Landfall / PanLoom overnight whitelist download",
        f"updated: {utc_now()}",
        f"current: {current or 'idle'}",
        "",
        "NOT downloading: gnomAD genome VCF (~742 GB), HPRC base-level GFA (~64 GB), GTEx dbGaP restricted data.",
        "",
    ]
    for row in rows:
        flag = "ok" if row.get("ok") else ("failed" if row.get("error") else "queued")
        extra = row.get("bytes") or ""
        lines.append(f"- [{flag}] {row['id']}  {extra}  {row.get('error') or row.get('path') or ''}")
    STATUS.write_text("\n".join(lines) + "\n", encoding="utf-8")
    RESULTS.mkdir(parents=True, exist_ok=True)
    LOG.write_text(json.dumps({"retrieved_at": utc_now(), "current": current, "jobs": rows}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def pull(job: dict[str, Any]) -> dict[str, Any]:
    cfg = sources()[job["id"]]
    probed = first_ok(cfg["urls"])
    dest: Path = job["dest"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not probed.get("ok"):
        entry = {"id": job["id"], "ok": False, "error": "probe_failed", "probe": probed, "why": job["why"]}
        upsert({"id": job["id"], "status": "unverified", "probe": probed})
        return entry
    expected = cfg.get("bytes") or probed.get("content_length")
    got: dict[str, Any] = {}
    for attempt in range(8):
        got = download_file(
            probed["url"],
            dest,
            timeout=3600,
            expected_size=expected,
            expected_md5=cfg.get("md5"),
        )
        if got.get("ok") or got.get("error") != "incomplete_download":
            break
        print(f"  resume {job['id']} {got.get('bytes')}/{expected} attempt {attempt + 1}", flush=True)
    tbi = None
    if job.get("tbi") and got.get("ok"):
        tbi_urls = cfg.get("tbi_urls") or [str(cfg["urls"][0]) + ".tbi"]
        tbi_probe = first_ok(tbi_urls)
        if tbi_probe.get("ok"):
            tbi = download_file(tbi_probe["url"], dest.with_name(dest.name + ".tbi"), timeout=300)
    upsert(
        {
            "id": job["id"],
            "status": "ok" if got.get("ok") else "failed",
            "probe": {k: probed[k] for k in probed if k != "tried"},
            "download": got,
            "tbi": tbi,
            "why": job["why"],
        }
    )
    return {
        "id": job["id"],
        "ok": bool(got.get("ok")),
        "bytes": got.get("bytes"),
        "md5": got.get("md5"),
        "path": got.get("path"),
        "error": got.get("error"),
        "why": job["why"],
        "tbi_ok": None if tbi is None else tbi.get("ok"),
    }


def prevent_sleep(enable: bool) -> None:
    """Keep the machine awake while this process runs. Windows only."""
    if sys.platform != "win32":
        return
    import ctypes

    es_continuous = 0x80000000
    es_system_required = 0x00000001
    flags = es_continuous | es_system_required if enable else es_continuous
    ctypes.windll.kernel32.SetThreadExecutionState(flags)


def main() -> int:
    ensure_dirs()
    OVERNIGHT.mkdir(parents=True, exist_ok=True)
    (OVERNIGHT / "hprc").mkdir(exist_ok=True)
    (OVERNIGHT / "gencode").mkdir(exist_ok=True)
    prevent_sleep(True)
    try:
        rows: list[dict[str, Any]] = [{"id": j["id"], "ok": False, "why": j["why"]} for j in JOBS]
        write_status(rows, "starting")
        failed = 0
        for i, job in enumerate(JOBS):
            print(f"== {job['id']} ==", flush=True)
            write_status(rows, job["id"])
            try:
                rows[i] = pull(job)
            except Exception as exc:  # noqa: BLE001
                rows[i] = {"id": job["id"], "ok": False, "error": f"{type(exc).__name__}: {exc}", "why": job["why"]}
                failed += 1
                print(json.dumps(rows[i], ensure_ascii=False), flush=True)
                write_status(rows, job["id"])
                continue
            if not rows[i].get("ok"):
                failed += 1
            print(json.dumps(rows[i], ensure_ascii=False), flush=True)
            write_status(rows, job["id"])
        write_status(rows, "done")
        print(json.dumps({"failed": failed, "n": len(JOBS)}, ensure_ascii=False), flush=True)
        return 0 if failed == 0 else 1
    finally:
        prevent_sleep(False)


if __name__ == "__main__":
    raise SystemExit(main())
