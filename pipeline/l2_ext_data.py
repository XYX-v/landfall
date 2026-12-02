"""Build an L2 external set from COACH420 (BioLiP_nr fallback). Labels match training. No scoring."""

from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ligands import classify_comp  # noqa: E402
from landfall.pockets import RADIUS as LIGAND_RADIUS  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    MAX_GEOMETRY_LEN,
    add_geometry,
    cluster_sequences,
    read_ca_trace,
    sequence_from_trace,
)
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.evo_proteins import SEQ_DIR, catalog  # noqa: E402
from pipeline.extract_af_panel import ensure_af_models, human_af_accessions  # noqa: E402
from pipeline.fetch_structures import fetch_pdb_mmcif  # noqa: E402
from pipeline.manifest import load as load_manifest  # noqa: E402
from pipeline.manifest import save as save_manifest  # noqa: E402
from pipeline.net import download_file, get_bytes, utc_now  # noqa: E402
from pipeline.paths import CACHE, RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _cif_path, _labels_from_cif, _ligand_centers_af  # noqa: E402

COACH420_URL = "https://raw.githubusercontent.com/rdk/p2rank-datasets/master/coach420.ds"
BIOLIP_NR_URL = "https://zhanggroup.org/BioLiP/download/BioLiP_nr.txt.gz"
BIOLIP_README_URL = "https://zhanggroup.org/BioLiP/download/readme.txt"
CLUSTER_K = 4
CLUSTER_THRESHOLD = 0.12
MIN_POS = 8
MIN_ROWS = 60
MAX_LEN = MAX_GEOMETRY_LEN
TARGET_N = 30
ATTEMPT_CAP = 80
BIOLIP_CAND_CAP = 250
SP_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$")
PANEL_PATH = RESULTS / "l2_ext_panel.json"
COACH_PATH = RAW / "p2rank_coach420.ds"
BIOLIP_PATH = RAW / "BioLiP_nr.txt.gz"


def append_manifest_entry(entry: dict[str, Any]) -> bool:
    """Append a new id only. Existing entries are not rewritten in place."""
    doc = load_manifest()
    entries = list(doc.get("entries") or [])
    if any(e.get("id") == entry.get("id") for e in entries):
        return False
    entries.append(entry)
    doc["entries"] = entries
    save_manifest(doc)
    return True


def parse_coach420_ds(text: str) -> list[dict[str, str]]:
    """Parse P2Rank coach420.ds lines like coach420/148lE.pdb -> pdb + chain."""
    out: list[dict[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        stem = Path(line.replace("\\", "/")).stem
        if len(stem) < 5:
            continue
        pdb_id, chain = stem[:4].lower(), stem[4:]
        key = (pdb_id, chain)
        if key in seen:
            continue
        seen.add(key)
        out.append({"pdb_id": pdb_id, "chain": chain, "source_line": line})
    return out


def parse_sifts_pdb_chain(path: Path) -> dict[tuple[str, str], tuple[str, int]]:
    """(pdb, chain) -> (swiss-prot acc, coverage). Largest coverage wins."""
    recs: dict[tuple[str, str], tuple[str, int]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("PDB"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            pdb_id, chain, acc = parts[0].lower(), parts[1], parts[2]
            if "-" in acc or not SP_RE.match(acc):
                continue
            try:
                cover = int(parts[8]) - int(parts[7]) + 1
            except ValueError:
                continue
            key = (pdb_id, chain)
            prev = recs.get(key)
            if prev is None or cover > prev[1]:
                recs[key] = (acc, cover)
    return recs


def lookup_sifts(sifts: dict[tuple[str, str], tuple[str, int]], pdb_id: str, chain: str) -> tuple[str, int] | None:
    pdb_id = pdb_id.lower()
    for cand in (chain, chain.upper(), chain.lower()):
        hit = sifts.get((pdb_id, cand))
        if hit:
            return hit
    return None


def parse_fasta(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    acc = None
    chunks: list[str] = []
    for line in (text or "").splitlines():
        if line.startswith(">"):
            if acc and chunks:
                out[acc] = "".join(chunks)
            header = line[1:].strip()
            token = header.split()[0] if header else ""
            if "|" in token:
                parts = token.split("|")
                token = parts[1] if len(parts) >= 2 else token
            acc = token
            chunks = []
        else:
            chunks.append(line.strip())
    if acc and chunks:
        out[acc] = "".join(chunks)
    return out


def used_accessions() -> dict[str, dict[str, Any]]:
    by_acc: dict[str, dict[str, Any]] = {}
    for rec in catalog(scope="all"):
        acc = str(rec.get("uniprot") or "").strip()
        if not acc:
            continue
        by_acc[acc] = rec
    return by_acc


def exclude_uniprot_and_clusters(
    candidates: list[dict[str, Any]],
    used: dict[str, dict[str, Any]],
    cand_seqs: dict[str, str],
    *,
    k: int = CLUSTER_K,
    threshold: float = CLUSTER_THRESHOLD,
) -> dict[str, Any]:
    """Drop same UniProt or same 4-mer cluster as any used protein. Does not change k/threshold."""
    used_accs = set(used)
    n_in = len({c["uniprot"] for c in candidates})
    after_uniprot: list[dict[str, Any]] = []
    n_uniprot_excl = 0
    seen: set[str] = set()
    for rec in candidates:
        acc = rec["uniprot"]
        if acc in used_accs or acc in seen:
            if acc in used_accs and acc not in seen:
                n_uniprot_excl += 1
            continue
        seen.add(acc)
        after_uniprot.append(rec)
    used_seqs = {acc: str(rec.get("seq") or "") for acc, rec in used.items() if rec.get("seq")}
    seqs: dict[str, str] = dict(used_seqs)
    missing_seq = 0
    with_seq: list[dict[str, Any]] = []
    for rec in after_uniprot:
        seq = cand_seqs.get(rec["uniprot"]) or ""
        if len(seq) < k:
            missing_seq += 1
            rec = {**rec, "skip": "no_seq"}
            continue
        seqs[f"cand:{rec['uniprot']}"] = seq
        with_seq.append(rec)
    cluster_of = cluster_sequences(seqs, k=k, threshold=threshold) if seqs else {}
    used_clusters = {cluster_of[acc] for acc in used_seqs if acc in cluster_of}
    kept: list[dict[str, Any]] = []
    n_cluster_excl = 0
    for rec in with_seq:
        cid = cluster_of.get(f"cand:{rec['uniprot']}")
        if cid is None or cid in used_clusters:
            n_cluster_excl += 1
            continue
        kept.append({**rec, "cluster": cid, "seq": cand_seqs[rec["uniprot"]]})
    return {
        "k": k,
        "threshold": threshold,
        "n_input_uniprot": n_in,
        "n_uniprot_excluded": n_uniprot_excl,
        "n_missing_seq": missing_seq,
        "n_cluster_excluded": n_cluster_excl,
        "n_kept": len(kept),
        "kept": kept,
    }


def fetch_uniprot_fastas(accs: list[str]) -> dict[str, str]:
    dest_dir = CACHE / "uniprot_fasta"
    dest_dir.mkdir(parents=True, exist_ok=True)
    SEQ_DIR.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}
    pending: list[str] = []
    for acc in accs:
        cached = dest_dir / f"{acc}.fasta"
        seq_txt = SEQ_DIR / f"{acc}.txt"
        if seq_txt.exists() and seq_txt.stat().st_size > 10:
            seq = seq_txt.read_text(encoding="utf-8").strip().splitlines()[0].strip()
            if seq:
                out[acc] = seq
                continue
        if cached.exists() and cached.stat().st_size > 10:
            parsed = parse_fasta(cached.read_text(encoding="utf-8", errors="replace"))
            seq = parsed.get(acc) or (next(iter(parsed.values())) if parsed else "")
            if seq:
                out[acc] = seq
                seq_txt.write_text(seq + "\n", encoding="utf-8")
                continue
        pending.append(acc)
    for i in range(0, len(pending), 20):
        batch = pending[i : i + 20]
        query = "+OR+".join(f"(accession:{a})" for a in batch)
        url = f"https://rest.uniprot.org/uniprotkb/search?query={query}&format=fasta&size=500"
        try:
            payload, _meta = get_bytes(url, timeout=90)
        except Exception as exc:  # noqa: BLE001
            print({"fasta_batch_fail": str(exc)[:200], "n": len(batch)}, flush=True)
            payload = b""
        parsed = parse_fasta(payload.decode("utf-8", errors="replace")) if payload else {}
        for acc in batch:
            seq = parsed.get(acc) or ""
            if not seq:
                try:
                    one, _m = get_bytes(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=45)
                    parsed_one = parse_fasta(one.decode("utf-8", errors="replace"))
                    seq = parsed_one.get(acc) or (next(iter(parsed_one.values())) if parsed_one else "")
                except Exception as exc:  # noqa: BLE001
                    print({"fasta_fail": acc, "error": str(exc)[:160]}, flush=True)
                    continue
            if not seq:
                continue
            out[acc] = seq
            (dest_dir / f"{acc}.fasta").write_text(f">{acc}\n{seq}\n", encoding="utf-8")
            (SEQ_DIR / f"{acc}.txt").write_text(seq + "\n", encoding="utf-8")
        print({"fasta": "batch", "got": len(out), "pending_left": max(0, len(pending) - i - 20)}, flush=True)
    return out


def map_coach420(items: list[dict[str, str]], sifts: dict[tuple[str, str], tuple[str, int]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    n_unmapped = 0
    for rec in items:
        hit = lookup_sifts(sifts, rec["pdb_id"], rec["chain"])
        if hit is None:
            n_unmapped += 1
            continue
        out.append(
            {
                "uniprot": hit[0],
                "pdb_id": rec["pdb_id"],
                "chain": rec["chain"],
                "sifts_cover": hit[1],
                "source": "coach420",
                "source_line": rec["source_line"],
            }
        )
    return out


def parse_biolip_nr_rows(
    path: Path,
    *,
    limit_unique: int | None = None,
    allowed_accs: set[str] | None = None,
) -> list[dict[str, Any]]:
    """File-order unique Swiss-Prot UniProt, first PDB kept. Does not use BioLiP residue numbers as labels."""
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 19:
                continue
            acc = (parts[17] or "").strip()
            pdb_id = (parts[0] or "").strip().lower()
            chain = (parts[1] or "").strip()
            lig = (parts[4] or "").strip().upper()
            if not acc or acc in seen or not SP_RE.match(acc) or len(pdb_id) != 4:
                continue
            if allowed_accs is not None and acc not in allowed_accs:
                continue
            kind = classify_comp(lig)
            if kind in {"ignore", "sugar", "metal"}:
                continue
            seen.add(acc)
            out.append(
                {
                    "uniprot": acc,
                    "pdb_id": pdb_id,
                    "chain": chain,
                    "ligand_id": lig,
                    "source": "biolip_nr",
                }
            )
            if limit_unique is not None and len(out) >= int(limit_unique):
                break
    return out


def _ensure_sources() -> dict[str, Any]:
    ensure_dirs()
    coach = download_file(COACH420_URL, COACH_PATH, timeout=60)
    biolip = download_file(BIOLIP_NR_URL, BIOLIP_PATH, timeout=600)
    readme_text = ""
    readme_meta: dict[str, Any] = {}
    try:
        payload, readme_meta = get_bytes(BIOLIP_README_URL, timeout=30)
        readme_text = payload.decode("utf-8", errors="replace")
        (RAW / "BioLiP_readme.txt").write_bytes(payload)
    except Exception as exc:  # noqa: BLE001
        readme_meta = {"error": f"{type(exc).__name__}: {exc}"}
    append_manifest_entry(
        {
            "id": "p2rank_coach420_ds",
            "status": "ok" if coach.get("ok") else "unverified",
            "license": "P2Rank datasets GitHub; no LICENSE file in repo. COACH420 from Yang/Zhang COACH. Research/teaching citation use.",
            "note": "PDB+chain list only. Structures fetched per-entry from PDBe/RCSB.",
            "probe_ok": True,
            "download": coach,
        }
    )
    append_manifest_entry(
        {
            "id": "biolip2_nr_txt_gz",
            "status": "ok" if biolip.get("ok") else "unverified",
            "license": "BioLiP academic use; cite Yang, Roy, Zhang, Nucleic Acids Research 2013.",
            "note": "Non-redundant annotation table only. Receptor/ligand PDB bundles not downloaded.",
            "readme_url": BIOLIP_README_URL,
            "readme_meta": readme_meta,
            "readme_excerpt": (readme_text[:400] if readme_text else None),
            "download": biolip,
        }
    )
    return {"coach": coach, "biolip": biolip}


def _existing_af_path(acc: str) -> Path | None:
    local = _af_path(acc)
    if local is not None and local.is_file() and local.stat().st_size > 0:
        return local
    return None


def _af_chunked(accs: list[str]) -> dict[str, str]:
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    paths: dict[str, str] = {}
    remaining = [a for a in accs if a]
    while remaining:
        need = []
        for acc in remaining:
            local = _existing_af_path(acc)
            if local is not None:
                paths[acc] = str(local)
            else:
                need.append(acc)
        remaining = need
        if not remaining:
            break
        chunk = remaining[:25]
        rec = ensure_af_models(chunk, tar_path=tar if tar.exists() else None, result_name="l2_ext_af.json")
        for acc, path in (rec.get("paths") or {}).items():
            p = Path(path)
            if p.is_file() and p.stat().st_size > 0:
                paths[acc] = str(p)
        leftover = [a for a in chunk if a not in paths]
        print({"af_missing": leftover[:8], "n": len(leftover)}, flush=True)
        remaining = remaining[len(chunk) :]
    return paths


def label_benchmark_pdb(acc: str, pdb_id: str, af_trace: list[dict[str, Any]]) -> dict[str, Any]:
    """Recompute 5 A druglike/cofactor contacts from the benchmark mmCIF. Not BioLiP site numbers."""
    got = fetch_pdb_mmcif(pdb_id)
    if not got.get("ok"):
        return {"ok": False, "skip": "fetch_failed", "pdb_id": pdb_id, "download": got.get("download")}
    path = Path(got["path"])
    if not path.exists():
        path2 = _cif_path(pdb_id)
        if path2 is None:
            return {"ok": False, "skip": "missing_cif", "pdb_id": pdb_id}
        path = path2
    parsed = _labels_from_cif(path, acc)
    pos = parsed.get("positives") or {}
    n_pos = len(pos.get("all") or [])
    centers = []
    if af_trace and parsed.get("has_ligand"):
        try:
            centers = _ligand_centers_af(path, acc, af_trace, parsed)
        except Exception as exc:  # noqa: BLE001
            centers = []
            parsed["center_error"] = f"{type(exc).__name__}: {exc}"
    parsed.pop("atoms", None)
    parsed.pop("pockets", None)
    return {
        "ok": bool(parsed.get("has_ligand") and n_pos >= MIN_POS),
        "schema": "druglike-v1",
        "pdb_id": pdb_id,
        "pdb_ids": [pdb_id],
        "positives": {k: list(v) for k, v in pos.items()},
        "positive_positions": list(pos.get("all") or []),
        "ligand_positions": list(pos.get("ligand") or []),
        "cofactor_positions": list(pos.get("cofactor") or []),
        "construct": list(parsed.get("construct") or []),
        "ligand_centers_af": centers,
        "n_pockets": parsed.get("n_pockets"),
        "n_pos": n_pos,
        "skip": None if (parsed.get("has_ligand") and n_pos >= MIN_POS) else ("few_pos" if parsed.get("has_ligand") else "no_mapped_ligand"),
        "label_radius_angstrom": LIGAND_RADIUS,
        "label_note": "Polymer atoms within 5 A of drug-like ligand or organic cofactor; sugars/metals/solvent excluded. Same as train_l2 druglike-v1.",
    }


def _qualify(rec: dict[str, Any], af_paths: dict[str, str]) -> dict[str, Any]:
    acc = rec["uniprot"]
    raw_path = af_paths.get(acc)
    path = Path(raw_path) if raw_path else None
    if path is None or not path.is_file():
        local = _existing_af_path(acc)
        if local is None:
            return {**rec, "ok": False, "skip": "missing_af"}
        path = local
    try:
        raw = read_ca_trace(path, keep_heavy=False)
    except Exception as exc:  # noqa: BLE001
        return {**rec, "ok": False, "skip": f"af_read:{type(exc).__name__}: {exc}"}
    if len(raw) < MIN_ROWS or len(raw) > MAX_LEN:
        return {**rec, "ok": False, "skip": f"length_{len(raw)}", "n_af": len(raw)}
    trace = add_geometry(raw)
    seq = sequence_from_trace(trace)
    labels = label_benchmark_pdb(acc, rec["pdb_id"], trace)
    n_pos = int(labels.get("n_pos") or 0)
    construct = labels.get("construct") or []
    n_rows = len(construct) if construct else len(trace)
    if not labels.get("ok") or n_rows < MIN_ROWS:
        return {
            **rec,
            "ok": False,
            "skip": labels.get("skip") or "few_rows",
            "n_af": len(trace),
            "n_pos": n_pos,
            "n_rows": n_rows,
            "labels": labels,
        }
    gene = {
        **rec,
        "ok": True,
        "symbol": acc,
        "seq": seq,
        "n_af": len(trace),
        "n_pos": n_pos,
        "n_rows": n_rows,
        "af_path": str(path),
        "schema": "druglike-v1",
        "positive_positions": labels.get("positive_positions") or [],
        "ligand_positions": labels.get("ligand_positions") or [],
        "cofactor_positions": labels.get("cofactor_positions") or [],
        "construct": labels.get("construct") or [],
        "ligand_centers_af": labels.get("ligand_centers_af") or [],
        "pdb_ids": labels.get("pdb_ids") or [rec["pdb_id"]],
        "label_radius_angstrom": LIGAND_RADIUS,
    }
    return gene


def _dedup_source(rows: list[dict[str, Any]], used: dict[str, dict[str, Any]]) -> dict[str, Any]:
    accs = [r["uniprot"] for r in rows]
    seqs = fetch_uniprot_fastas(accs)
    return exclude_uniprot_and_clusters(rows, used, seqs)


def run() -> dict[str, Any]:
    ensure_dirs()
    if PANEL_PATH.exists() and "--rebuild" not in sys.argv:
        try:
            prev = json.loads(PANEL_PATH.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            prev = {}
        n_prev = len([g for g in (prev.get("genes") or []) if g.get("ok")])
        if n_prev >= TARGET_N:
            print(json.dumps({"status": "skipped", "reason": "panel exists", "n_kept": n_prev}, ensure_ascii=False), flush=True)
            return prev
    src = _ensure_sources()
    used = used_accessions()
    sifts_path = RAW / "pdb_chain_uniprot.tsv.gz"
    if not sifts_path.exists():
        raise FileNotFoundError(sifts_path)
    sifts = parse_sifts_pdb_chain(sifts_path)
    coach_items = parse_coach420_ds(COACH_PATH.read_text(encoding="utf-8"))
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    human_af = human_af_accessions(tar) if tar.exists() else set()
    coach_mapped = map_coach420(coach_items, sifts)
    coach_with_af = [r for r in coach_mapped if r["uniprot"] in human_af]
    coach_filt = _dedup_source(coach_with_af, used)
    print(
        {
            "coach420": len(coach_items),
            "mapped": len(coach_mapped),
            "with_local_af": len(coach_with_af),
            "after_dedup": coach_filt["n_kept"],
            "uniprot_excl": coach_filt["n_uniprot_excluded"],
            "cluster_excl": coach_filt["n_cluster_excluded"],
            "n_human_af": len(human_af),
        },
        flush=True,
    )
    pool = list(coach_filt["kept"])
    source_used = "coach420"
    expansion: dict[str, Any] | None = None
    labelled: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    cursor = 0

    def _fill(from_pool: list[dict[str, Any]]) -> None:
        slice_ = from_pool[:ATTEMPT_CAP]
        print({"stage": "af", "n": len(slice_), "labelled": len(labelled)}, flush=True)
        paths = _af_chunked([r["uniprot"] for r in slice_])
        for rec in slice_:
            if len(labelled) >= TARGET_N:
                break
            gene = _qualify(rec, paths)
            if gene.get("ok"):
                labelled.append(gene)
                print({"keep": gene["uniprot"], "n_pos": gene["n_pos"], "n_rows": gene["n_rows"]}, flush=True)
            else:
                skipped.append({"uniprot": rec["uniprot"], "pdb_id": rec.get("pdb_id"), "skip": gene.get("skip")})
                print({"skip": rec["uniprot"], "reason": gene.get("skip")}, flush=True)

    _fill(pool)
    if len(labelled) < TARGET_N:
        source_used = "coach420+biolip_nr"
        extra = parse_biolip_nr_rows(BIOLIP_PATH, limit_unique=BIOLIP_CAND_CAP, allowed_accs=human_af)
        have = {g["uniprot"] for g in labelled} | {r["uniprot"] for r in pool} | set(used)
        extra = [r for r in extra if r["uniprot"] not in have]
        extra_filt = _dedup_source(extra, used)
        expansion = {k: extra_filt[k] for k in extra_filt if k != "kept"}
        print({"biolip_expand": expansion, "n_pool": extra_filt["n_kept"]}, flush=True)
        cursor = 0
        _fill(extra_filt["kept"])
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "preregistered_at": "2026-12-02T16:54:00+08:00",
        "official_test_used": False,
        "source": source_used,
        "sources": src,
        "cluster": {"k": CLUSTER_K, "threshold": CLUSTER_THRESHOLD},
        "label_rule": {
            "radius_angstrom": LIGAND_RADIUS,
            "schema": "druglike-v1",
            "min_positives": MIN_POS,
            "min_rows": MIN_ROWS,
            "max_residues": MAX_LEN,
            "note": "Recomputed from mmCIF. COACH/BioLiP site residue lists are not used as labels.",
        },
        "used_n": len(used),
        "coach420": {
            "n_lines": len(coach_items),
            "n_mapped": len(coach_mapped),
            "n_with_local_af": len(coach_with_af),
            "n_uniprot_excluded": coach_filt["n_uniprot_excluded"],
            "n_cluster_excluded": coach_filt["n_cluster_excluded"],
            "n_missing_seq": coach_filt["n_missing_seq"],
            "n_after_dedup": coach_filt["n_kept"],
        },
        "n_human_af": len(human_af),
        "biolip_expansion": expansion,
        "n_kept": len(labelled),
        "n_skipped": len(skipped),
        "skipped": skipped[:200],
        "target_n": TARGET_N,
        "below_target": len(labelled) < TARGET_N,
        "genes": labelled,
        "note": "External independent proteins. Frozen 32 not scored. Missing AF recorded. Cluster threshold not relaxed.",
    }
    PANEL_PATH.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"status": "ok", "n_kept": len(labelled), "source": source_used, "below_target": payload["below_target"]}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
