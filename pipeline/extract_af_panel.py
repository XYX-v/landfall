"""Extract AlphaFold F1 mmCIF files for the training panel from the human proteome tar."""

from __future__ import annotations

import json
import sys
import tarfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.net import download_file, utc_now  # noqa: E402
from pipeline.paths import CONFIG, RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402

AF_FILE_URLS = [
    "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v6.cif.gz",
    "https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v4.cif.gz",
]


def panel_config() -> dict[str, Any]:
    return json.loads((CONFIG / "train_panel.json").read_text(encoding="utf-8"))


def l2_panel_config() -> dict[str, Any]:
    path = CONFIG / "l2_panel.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return panel_config()


def human_af_accessions(tar_path: Path) -> set[str]:
    """UniProt accessions present as F1 models in the local human AF proteome tar."""
    cache = RESULTS / "af_human_accessions.json"
    if cache.exists() and cache.stat().st_size > 1000:
        doc = json.loads(cache.read_text(encoding="utf-8"))
        accs = {str(a) for a in doc.get("accessions") or []}
        if len(accs) > 1000:
            return accs
    accs: set[str] = []
    accs_set: set[str] = set()
    scanned = 0
    print(f"indexing AF accessions from {tar_path}", flush=True)
    with tarfile.open(tar_path, "r") as tf:
        for member in tf:
            scanned += 1
            base = Path(member.name).name
            if not (base.startswith("AF-") and base.endswith("-F1-model_v6.cif.gz")):
                continue
            parts = base.split("-")
            if len(parts) >= 3:
                accs_set.add(parts[1])
            if scanned % 5000 == 0:
                print(f"  scanned {scanned} tar members, accessions={len(accs_set)}", flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    cache.write_text(
        json.dumps({"retrieved_at": utc_now(), "tar": str(tar_path), "n": len(accs_set), "accessions": sorted(accs_set)}) + "\n",
        encoding="utf-8",
    )
    print(f"  indexed {len(accs_set)} AF accessions", flush=True)
    return accs_set


def ensure_af_models(
    accessions: list[str],
    *,
    tar_path: Path | None = None,
    result_name: str = "af_l2_extract.json",
) -> dict[str, Any]:
    """Local files, then human-proteome tar (one pass), then short EBI fetches for leftovers."""
    ensure_dirs()
    dest = SLICES / "af_models"
    dest.mkdir(parents=True, exist_ok=True)
    found: dict[str, str] = {}
    reused = 0
    missing: list[str] = []
    for acc in accessions:
        gz = dest / f"AF-{acc}-F1-model_v6.cif.gz"
        gz4 = dest / f"AF-{acc}-F1-model_v4.cif.gz"
        raw = RAW / "alphafold" / f"AF-{acc}-F1-model_v6.cif"
        raw_gz = RAW / "alphafold" / f"AF-{acc}-F1-model_v6.cif.gz"
        hits = [p for p in (gz, gz4, raw, raw_gz) if p.exists() and p.stat().st_size > 0]
        if hits:
            found[acc] = str(hits[0])
            reused += 1
        else:
            missing.append(acc)
    print(f"  local AF reused={reused} missing={len(missing)}", flush=True)
    scanned = 0
    if missing and tar_path and tar_path.exists():
        wanted = {f"AF-{acc}-F1-model_v6.cif.gz": acc for acc in missing}
        print(f"extracting up to {len(wanted)} AF models from {tar_path}", flush=True)
        with tarfile.open(tar_path, "r") as tf:
            for member in tf:
                scanned += 1
                base = Path(member.name).name
                if base not in wanted:
                    continue
                acc = wanted.pop(base)
                dest_path = dest / base
                src = tf.extractfile(member)
                if src is None:
                    continue
                dest_path.write_bytes(src.read())
                found[acc] = str(dest_path)
                print(f"  extracted {base} ({len(found)}/{len(accessions)})", flush=True)
                if not wanted:
                    break
                if scanned % 5000 == 0:
                    print(f"  scanned {scanned} tar members, remaining={len(wanted)}", flush=True)
        missing = [acc for acc in missing if acc not in found]
    downloaded = 0
    leftover: list[str] = []
    if len(missing) > 30:
        print(f"  skip EBI fetch for {len(missing)} missing (not in human tar)", flush=True)
        leftover = list(missing)
        missing = []
    for acc in missing:
        ok = False
        for tmpl in AF_FILE_URLS:
            url = tmpl.format(accession=acc)
            dest_path = dest / Path(url.split("?")[0]).name
            rec = download_file(url, dest_path, timeout=45)
            if rec.get("ok") and dest_path.exists() and dest_path.stat().st_size > 500:
                found[acc] = str(dest_path)
                downloaded += 1
                ok = True
                print(f"  downloaded AF {acc}", flush=True)
                break
            if dest_path.exists() and dest_path.stat().st_size == 0:
                dest_path.unlink()
        if not ok:
            leftover.append(acc)
            print(f"  missing AF {acc}", flush=True)
    payload = {
        "retrieved_at": utc_now(),
        "n_wanted": len(accessions),
        "n_found": len(found),
        "n_reused": reused,
        "n_downloaded": downloaded,
        "scanned_members": scanned,
        "paths": found,
        "missing": [a for a in accessions if a not in found],
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / result_name).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def extract_af_panel() -> dict[str, Any]:
    ensure_dirs()
    cfg = panel_config()
    tar_path = ROOT / cfg["af_proteome_tar"] if not Path(cfg["af_proteome_tar"]).is_absolute() else Path(cfg["af_proteome_tar"])
    dest = SLICES / "af_models"
    dest.mkdir(parents=True, exist_ok=True)
    wanted = {}
    for gene in cfg["genes"]:
        acc = gene["uniprot"]
        wanted[f"AF-{acc}-F1-model_v6.cif.gz"] = gene
    found: dict[str, str] = {}
    reused = 0
    for name, gene in wanted.items():
        existing = dest / name
        raw_existing = RAW / "alphafold" / name.replace(".cif.gz", ".cif")
        if existing.exists() and existing.stat().st_size > 0:
            found[gene["uniprot"]] = str(existing)
            reused += 1
        elif raw_existing.exists() and raw_existing.stat().st_size > 0:
            found[gene["uniprot"]] = str(raw_existing)
            reused += 1
    still = {k: v for k, v in wanted.items() if v["uniprot"] not in found}
    scanned = 0
    if still:
        print(f"extracting {len(still)} AF models from {tar_path}", flush=True)
        with tarfile.open(tar_path, "r") as tf:
            for member in tf:
                scanned += 1
                base = Path(member.name).name
                if base not in still:
                    continue
                gene = still[base]
                dest_path = dest / base
                src = tf.extractfile(member)
                if src is None:
                    continue
                dest_path.write_bytes(src.read())
                found[gene["uniprot"]] = str(dest_path)
                print(f"  extracted {base}", flush=True)
                if len(found) == len(wanted):
                    break
                if scanned % 5000 == 0:
                    print(f"  scanned {scanned} tar members, found {len(found)}/{len(wanted)}", flush=True)
    missing = [g["uniprot"] for g in cfg["genes"] if g["uniprot"] not in found]
    payload = {
        "retrieved_at": utc_now(),
        "tar": str(tar_path),
        "n_wanted": len(wanted),
        "n_found": len(found),
        "n_reused": reused,
        "scanned_members": scanned,
        "paths": found,
        "missing": missing,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "af_panel_extract.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def main() -> int:
    payload = extract_af_panel()
    print(json.dumps({"n_found": payload["n_found"], "missing": payload["missing"]}, ensure_ascii=False), flush=True)
    return 0 if not payload["missing"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
