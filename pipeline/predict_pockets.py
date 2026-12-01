"""Run fpocket and P2Rank on AlphaFold models via Docker. Do not invent pockets."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.mmcif import read_atoms, write_pdb  # noqa: E402
from landfall.pockets import (  # noqa: E402
    attach_mutation,
    ca_coords,
    parse_fpocket_dir,
    parse_p2rank_csv,
    residue_overlap,
)
from pipeline.manifest import upsert  # noqa: E402
from pipeline.net import download_file, utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402

FPOCKET_IMAGES = [
    "fpocket/fpocket:latest",
    "ezequieljsosa/fpocket:latest",
]
P2RANK_URLS = [
    "https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz",
    "https://ghfast.top/https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz",
]
JAVA_IMAGE = "eclipse-temurin:17-jre-jammy"
VENDOR = ROOT / "vendor"
WORKDIR = SLICES / "pockets"


def _genes() -> list[dict[str, str]]:
    return json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))["demo_genes"]


def _docker(*args: str, timeout: int = 300) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["docker", *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        cwd=str(ROOT),
    )


def _ensure_image(images: list[str]) -> str | None:
    for image in images:
        probed = _docker("image", "inspect", image, timeout=30)
        if probed.returncode == 0:
            return image
        print(f"docker pull {image}", flush=True)
        pulled = _docker("pull", image, timeout=600)
        print((pulled.stdout or "")[-400:], (pulled.stderr or "")[-400:], flush=True)
        if pulled.returncode == 0:
            return image
    return None


def _linux(path: Path) -> str:
    rel = path.resolve().relative_to(ROOT.resolve()).as_posix()
    return f"/work/{rel}"


def docker_exec(image: str, command: list[str], *, timeout: int = 300) -> subprocess.CompletedProcess[str]:
    extra_mounts: list[str] = ["-v", f"{ROOT}:/work", "-w", "/work"]
    return _docker("run", "--rm", *extra_mounts, image, *command, timeout=timeout)


def ensure_p2rank() -> Path:
    dest = RAW / "p2rank_2.5.1.tar.gz"
    unpack = VENDOR / "p2rank_2.5.1"
    marker = unpack / "prank"
    if marker.exists():
        return unpack
    last_err = None
    for url in P2RANK_URLS:
        print(f"download P2Rank {url}", flush=True)
        rec = download_file(url, dest, timeout=300)
        if rec.get("ok"):
            last_err = None
            break
        last_err = rec.get("error")
        print(f"  urllib failed {last_err}; curl", flush=True)
        curl = subprocess.run(
            ["curl.exe", "-L", "--fail", "--retry", "3", "--max-time", "300", "-o", str(dest), url],
            check=False,
        )
        if curl.returncode == 0 and dest.exists() and dest.stat().st_size > 1_000_000:
            last_err = None
            break
    if last_err:
        raise RuntimeError(f"P2Rank download failed: {last_err}")
    unpack.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(dest, "r:gz") as tar:
        tar.extractall(VENDOR, filter="data")
    if not marker.exists():
        found = next(VENDOR.glob("p2rank*/prank"), None)
        if found:
            return found.parent
        raise RuntimeError("P2Rank archive unpacked but prank script missing")
    return unpack


def cif_to_pdb(cif: Path, pdb: Path) -> int:
    n = write_pdb(read_atoms(cif), pdb)
    print(f"  pdb {pdb.name} atoms {n}", flush=True)
    return n


def run_fpocket(image: str, pdb: Path) -> tuple[Path, dict[str, Any]]:
    out_dir = pdb.parent / f"{pdb.stem}_out"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    linux_pdb = _linux(pdb)
    proc = docker_exec(image, ["fpocket", "-f", linux_pdb], timeout=180)
    if proc.returncode != 0:
        proc = docker_exec(image, ["-f", linux_pdb], timeout=180)
    log = {"returncode": proc.returncode, "stdout": (proc.stdout or "")[-800:], "stderr": (proc.stderr or "")[-800:]}
    return out_dir, log


def run_p2rank(p2rank_dir: Path, java_image: str, pdb: Path, out_dir: Path) -> dict[str, Any]:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    linux_pdb = _linux(pdb)
    linux_out = _linux(out_dir)
    linux_prank = "/work/vendor/" + p2rank_dir.name + "/prank"
    proc = docker_exec(
        java_image,
        ["bash", linux_prank, "predict", "-f", linux_pdb, "-o", linux_out],
        timeout=300,
    )
    return {"returncode": proc.returncode, "stdout": (proc.stdout or "")[-800:], "stderr": (proc.stderr or "")[-800:]}


def experimental_positions(gene_doc: dict[str, Any]) -> set[int]:
    pockets = (((gene_doc.get("structure") or {}).get("experimental") or {}).get("pockets") or {}).get("pockets") or []
    out: set[int] = set()
    for pocket in pockets:
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            if pos is not None:
                out.add(int(pos))
    return out


def mutation_pos(gene_doc: dict[str, Any]) -> int | None:
    residues = (gene_doc.get("structure") or {}).get("residues") or []
    if residues and residues[0].get("uniprot_pos") is not None:
        return int(residues[0]["uniprot_pos"])
    return None


def attach_to_gene(path: Path, payload: dict[str, Any]) -> None:
    doc = json.loads(path.read_text(encoding="utf-8"))
    structure = doc.setdefault("structure", {})
    structure["predicted"] = payload
    path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    dest = WEB_DEMO / "genes" / path.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, dest)


def main() -> int:
    ensure_dirs()
    WORKDIR.mkdir(parents=True, exist_ok=True)
    fpocket_image = _ensure_image(FPOCKET_IMAGES)
    java_image = _ensure_image([JAVA_IMAGE])
    p2rank_dir = None
    p2rank_err = None
    try:
        p2rank_dir = ensure_p2rank()
    except Exception as exc:  # noqa: BLE001
        p2rank_err = f"{type(exc).__name__}: {exc}"
        print(f"P2Rank download failed: {p2rank_err}", flush=True)

    upsert(
        {
            "id": "fpocket_image",
            "status": "ok" if fpocket_image else "unverified",
            "image": fpocket_image,
            "retrieved_at": utc_now(),
        }
    )
    upsert(
        {
            "id": "p2rank_2.5.1",
            "status": "ok" if p2rank_dir else "unverified",
            "url": P2RANK_URLS[0],
            "path": str(p2rank_dir) if p2rank_dir else None,
            "error": p2rank_err,
            "java_image": java_image,
            "retrieved_at": utc_now(),
        }
    )

    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "fpocket_image": fpocket_image,
        "p2rank": str(p2rank_dir) if p2rank_dir else None,
        "java_image": java_image,
        "genes": [],
    }
    for gene in _genes():
        symbol, acc = gene["symbol"], gene["uniprot"]
        gene_path = DEMO / "genes" / f"{symbol}.json"
        row: dict[str, Any] = {"symbol": symbol, "accession": acc}
        if not gene_path.exists():
            row["status"] = "no_gene_json"
            summary["genes"].append(row)
            continue
        doc = json.loads(gene_path.read_text(encoding="utf-8"))
        already = (doc.get("structure") or {}).get("predicted") or {}
        if (already.get("fpocket") or {}).get("status") == "ok" and (already.get("p2rank") or {}).get("status") == "ok":
            row["status"] = "already_present"
            summary["genes"].append(row)
            print(json.dumps(row, ensure_ascii=False), flush=True)
            continue
        cif = Path(str((doc.get("structure") or {}).get("alphafold", {}).get("cif_path") or ""))
        if not cif.is_file():
            from pipeline.close_spec_reports import _af_path

            alt = _af_path(acc)
            if alt is not None:
                cif = alt
        if not cif.is_file():
            row["status"] = "no_af_cif"
            summary["genes"].append(row)
            print(json.dumps(row, ensure_ascii=False), flush=True)
            continue
        pdb = WORKDIR / f"{acc}.pdb"
        n_atoms = cif_to_pdb(cif, pdb)
        atoms = read_atoms(cif)
        ca = ca_coords(atoms)
        mut = mutation_pos(doc)
        exp_pos = experimental_positions(doc)
        predicted: dict[str, Any] = {
            "model": cif.name,
            "n_atoms_written": n_atoms,
            "mutation_uniprot": mut,
            "fpocket": None,
            "p2rank": None,
            "landfall": {"status": "not_trained", "note": "L2 model pockets are not computed in this slice"},
        }
        if fpocket_image:
            out_dir, log = run_fpocket(fpocket_image, pdb)
            pockets = parse_fpocket_dir(out_dir) if out_dir.exists() else []
            attach_mutation(pockets, mutation_uniprot=mut, ca=ca)
            predicted["fpocket"] = {
                "status": "ok" if pockets else "unverified",
                "image": fpocket_image,
                "n_pockets": len(pockets),
                "overlap_top3": residue_overlap(pockets, exp_pos, top_n=3),
                "log": log,
                "pockets": pockets,
            }
            row["fpocket_n"] = len(pockets)
            row["fpocket_recall"] = predicted["fpocket"]["overlap_top3"].get("recall")
        else:
            predicted["fpocket"] = {"status": "unverified", "error": "no fpocket docker image"}
        if p2rank_dir and java_image:
            out_dir = WORKDIR / "p2rank" / acc
            log = run_p2rank(p2rank_dir, java_image, pdb, out_dir)
            csvs = list(out_dir.glob("*predictions.csv")) + list(out_dir.glob("**/*predictions.csv"))
            pockets = parse_p2rank_csv(csvs[0]) if csvs else []
            attach_mutation(pockets, mutation_uniprot=mut, ca=ca)
            predicted["p2rank"] = {
                "status": "ok" if pockets else "unverified",
                "n_pockets": len(pockets),
                "overlap_top3": residue_overlap(pockets, exp_pos, top_n=3),
                "log": log,
                "pockets": pockets,
            }
            row["p2rank_n"] = len(pockets)
            row["p2rank_recall"] = predicted["p2rank"]["overlap_top3"].get("recall")
        else:
            predicted["p2rank"] = {"status": "unverified", "error": p2rank_err or "no java image"}
        attach_to_gene(gene_path, predicted)
        row["status"] = "ok"
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)

    RESULTS.mkdir(parents=True, exist_ok=True)
    public = json.loads(json.dumps(summary))
    (RESULTS / "predicted_pockets.json").write_text(json.dumps(public, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    for folder in (DEMO, WEB_DEMO):
        index_path = folder / "index.json"
        if index_path.exists():
            index = json.loads(index_path.read_text(encoding="utf-8"))
            index["predicted_pockets"] = {
                "fpocket_image": fpocket_image,
                "p2rank": bool(p2rank_dir),
                "genes": [{k: g[k] for k in g if k != "log"} for g in summary["genes"]],
            }
            index_path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n_genes": len(summary["genes"]), "fpocket_image": fpocket_image, "p2rank": bool(p2rank_dir)}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
