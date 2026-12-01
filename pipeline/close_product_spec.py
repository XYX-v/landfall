"""Gold-standard table, superposition, and drug-pocket recall from local files."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.consequence import protein_change_to_snv  # noqa: E402
from landfall.gtf_transcripts import build_transcripts  # noqa: E402
from landfall.mmcif import read_atoms  # noqa: E402
from landfall.pockets import experimental_pockets  # noqa: E402
from landfall.structure_features import apply_rt, kabsch, read_ca_trace  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _cif_path  # noqa: E402

GTF = Path(r"E:/生物信息学/overnight_raw/gencode/gencode.v47.annotation.gtf.gz")
CDS = RAW / "Homo_sapiens.GRCh38.cds.all.fa.gz"

GOLD_QUERIES = [
    ("BRAF", "V600E"),
    ("BRAF", "V600K"),
    ("EGFR", "L858R"),
    ("EGFR", "T790M"),
    ("KRAS", "G12C"),
    ("KRAS", "G12D"),
    ("KRAS", "G12V"),
    ("TP53", "R175H"),
    ("TP53", "R248Q"),
    ("TP53", "R273H"),
    ("PIK3CA", "H1047R"),
    ("PIK3CA", "E545K"),
    ("ABL1", "T315I"),
    ("IDH1", "R132H"),
    ("IDH1", "R132C"),
    ("CFTR", "G551D"),
    ("HRAS", "G12V"),
    ("MET", "Y1230C"),
    ("ALK", "L1196M"),
    ("PTEN", "R130G"),
    ("PTEN", "R130Q"),
    ("EGFR", "G719S"),
]

GOLD_ACCESSIONS = {
    "P15056",
    "P00533",
    "P01116",
    "P04637",
    "P42336",
    "P00519",
    "P13569",
    "P01112",
    "P08581",
    "Q9UM73",
    "P60484",
    "O75874",
}


def local_pairs() -> dict[str, list[str]]:
    """Two local mmCIFs per gold protein, taken from L2 labels. No guessed PDB ids."""
    path = RESULTS / "l2_labels.json"
    if not path.exists():
        return {}
    pairs: dict[str, list[str]] = {}
    for gene in _load(path).get("genes") or []:
        acc = gene.get("uniprot")
        if acc not in GOLD_ACCESSIONS:
            continue
        have = []
        for pdb_id in gene.get("pdb_ids") or []:
            if _cif_path(str(pdb_id)) is not None:
                have.append(str(pdb_id))
            if len(have) == 2:
                break
        if len(have) == 2:
            pairs[str(acc)] = have
    return pairs


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _aa1(token: str) -> tuple[str, int, str]:
    return token[0], int(token[1:-1]), token[-1]


def gold_table() -> dict[str, Any]:
    symbols = sorted({s for s, _ in GOLD_QUERIES})
    txs = build_transcripts(GTF, CDS, symbols) if GTF.exists() and CDS.exists() else {}
    chembl_drugs: dict[str, list[str]] = {}
    for symbol in ("BRAF", "EGFR", "KRAS"):
        path = DEMO / "genes" / f"{symbol}.json"
        if not path.exists():
            continue
        doc = _load(path)
        ids = []
        for row in (doc.get("chembl") or {}).get("activities") or []:
            name = row.get("pref_name") or row.get("chembl_id")
            if name and name not in ids:
                ids.append(str(name))
            if len(ids) >= 5:
                break
        chembl_drugs[symbol] = ids
    rows = []
    for symbol, mut in GOLD_QUERIES:
        ref, pos, alt = _aa1(mut)
        tx = txs.get(symbol)
        rec: dict[str, Any] = {
            "symbol": symbol,
            "mutation": mut,
            "transcript": None if tx is None else tx.transcript_id,
            "drugs_in_local_chembl_slice": chembl_drugs.get(symbol) or [],
            "drug_note": "names only when present in demo-data chembl activities; otherwise empty",
        }
        if tx is None:
            rec["status"] = "no_mane_transcript"
            rows.append(rec)
            continue
        try:
            hits = protein_change_to_snv(tx, pos, ref, alt)
        except ValueError as exc:
            rec["status"] = "no_single_snv"
            rec["note"] = str(exc)
            rows.append(rec)
            continue
        hit = hits[0] if hits else None
        if hit is None or not hit.in_cds or hit.ref == "N":
            rec["status"] = "not_on_mane"
            rec["note"] = None if hit is None else hit.note
            rec["protein_observed"] = tx.protein[pos - 1] if 0 < pos <= len(tx.protein) else None
            rows.append(rec)
            continue
        rec.update(
            {
                "status": "mapped",
                "chrom": hit.chrom,
                "pos": hit.pos,
                "ref": hit.ref,
                "alt": hit.alt,
                "hgvs_c": hit.hgvs_c,
                "hgvs_p": hit.hgvs_p,
                "protein_pos": hit.protein_pos,
                "so_term": hit.so_term,
            }
        )
        rows.append(rec)
    payload = {
        "retrieved_at": utc_now(),
        "gtf": str(GTF),
        "cds": str(CDS),
        "n_queries": len(rows),
        "n_mapped": sum(1 for r in rows if r.get("status") == "mapped"),
        "rows": rows,
        "note": "Coordinates come from GENCODE MANE + Ensembl CDS. Unmapped rows are kept.",
    }
    _write(RESULTS / "gold_standard.json", payload)
    return payload


def _ca_by_uniprot(cif: Path, accession: str) -> dict[int, dict[str, float]]:
    out: dict[int, dict[str, float]] = {}
    for atom in read_atoms(cif):
        if atom.group != "ATOM" or atom.atom_id.strip() != "CA":
            continue
        if atom.sifts_num is None or not atom.sifts_acc:
            continue
        if accession not in str(atom.sifts_acc):
            continue
        out[int(atom.sifts_num)] = {"x": atom.x, "y": atom.y, "z": atom.z, "plddt": None}
    return out


def _fit_trimmed(
    p: list[list[float]], q: list[list[float]]
) -> tuple[list[list[float]], list[float], float, int] | None:
    """Kabsch with up to three rounds that drop residues farther than max(5 Å, 3× median)."""
    cur_p, cur_q = p, q
    dropped = 0
    last: tuple[list[list[float]], list[float], float, int] | None = None
    for _ in range(3):
        rt = kabsch(cur_p, cur_q)
        if rt is None:
            return None
        moved = [[apply_rt(pt, rt[0], rt[1])[k] for k in ("x", "y", "z")] for pt in cur_p]
        dists = [sum((m[i] - b[i]) ** 2 for i in range(3)) ** 0.5 for m, b in zip(moved, cur_q)]
        rmsd = _rmsd(moved, cur_q)
        if rmsd is None:
            return None
        last = (rt[0], rt[1], rmsd, len(cur_p))
        ordered = sorted(dists)
        median = ordered[len(ordered) // 2]
        cutoff = max(5.0, 3 * median)
        keep = [i for i, dist in enumerate(dists) if dist <= cutoff]
        if len(keep) == len(cur_p) or len(keep) < 8:
            break
        dropped += len(cur_p) - len(keep)
        cur_p = [cur_p[i] for i in keep]
        cur_q = [cur_q[i] for i in keep]
    if last is None:
        return None
    return last[0], last[1], last[2], last[3]


def _rmsd(a: list[list[float]], b: list[list[float]]) -> float | None:
    if len(a) < 8 or len(a) != len(b):
        return None
    acc = 0.0
    for p, q in zip(a, b):
        acc += sum((p[i] - q[i]) ** 2 for i in range(3))
    return (acc / len(a)) ** 0.5


def _superpose_pair(acc: str, pdb_a: str, pdb_b: str) -> dict[str, Any]:
    pa, pb = _cif_path(pdb_a), _cif_path(pdb_b)
    rec: dict[str, Any] = {"accession": acc, "pdb_a": pdb_a, "pdb_b": pdb_b}
    if pa is None or pb is None:
        rec["status"] = "missing_cif"
        return rec
    ca_a = _ca_by_uniprot(pa, acc)
    ca_b = _ca_by_uniprot(pb, acc)
    shared = sorted(set(ca_a) & set(ca_b))
    if len(shared) < 8:
        rec["status"] = "too_few_pairs"
        rec["n_pairs"] = len(shared)
        return rec
    p = [[ca_a[i]["x"], ca_a[i]["y"], ca_a[i]["z"]] for i in shared]
    q = [[ca_b[i]["x"], ca_b[i]["y"], ca_b[i]["z"]] for i in shared]
    fit = _fit_trimmed(p, q)
    if fit is None:
        rec["status"] = "kabsch_failed"
        return rec
    _rot, _trans, rmsd, n_kept = fit
    rec.update({"status": "ok", "n_pairs": len(shared), "n_kept": n_kept, "rmsd_ca": rmsd})
    return rec


def _ligand_onto_af(acc: str, pdb_id: str) -> dict[str, Any]:
    cif = _cif_path(pdb_id)
    af = _af_path(acc)
    rec: dict[str, Any] = {"accession": acc, "pdb_id": pdb_id, "af": None if af is None else af.name}
    if cif is None or af is None:
        rec["status"] = "missing_structure"
        return rec
    af_ca = {int(t["pos"]): t for t in read_ca_trace(af)}
    pdb_ca = _ca_by_uniprot(cif, acc)
    shared = [i for i in sorted(set(af_ca) & set(pdb_ca)) if (af_ca[i].get("plddt") or 100) >= 70]
    if len(shared) < 8:
        shared = sorted(set(af_ca) & set(pdb_ca))
    if len(shared) < 8:
        rec["status"] = "too_few_pairs"
        rec["n_pairs"] = len(shared)
        return rec
    p = [[pdb_ca[i]["x"], pdb_ca[i]["y"], pdb_ca[i]["z"]] for i in shared]
    q = [[af_ca[i]["x"], af_ca[i]["y"], af_ca[i]["z"]] for i in shared]
    fit = _fit_trimmed(p, q)
    if fit is None:
        rec["status"] = "kabsch_failed"
        return rec
    rot, trans, rmsd, n_kept = fit
    plddt = [float(af_ca[i].get("plddt") or 0) for i in shared]
    mean_plddt = sum(plddt) / len(plddt)
    grade = "A" if mean_plddt >= 90 and len(shared) >= 50 else "B" if mean_plddt >= 70 else "C"
    pockets = experimental_pockets(cif, mutation_uniprot=None, uniprot_acc=acc, max_residues=None, druglike=True)
    clashes = 0
    lig_n = 0
    af_pts = [(t["x"], t["y"], t["z"]) for t in af_ca.values()]
    for pocket in pockets.get("pockets") or []:
        center = pocket.get("center")
        if not center:
            continue
        xyz = apply_rt([center["x"], center["y"], center["z"]], rot, trans)
        lig_n += 1
        for ax, ay, az in af_pts:
            if (xyz["x"] - ax) ** 2 + (xyz["y"] - ay) ** 2 + (xyz["z"] - az) ** 2 < 4.0:
                clashes += 1
                break
    rec.update(
        {
            "status": "ok",
            "n_pairs": len(shared),
            "n_kept": n_kept,
            "rmsd_ca": rmsd,
            "mean_plddt": mean_plddt,
            "confidence": grade,
            "n_ligand_centers": lig_n,
            "n_centers_within_2A_of_af_ca": clashes,
        }
    )
    return rec


def superposition() -> dict[str, Any]:
    pair_rows = []
    af_rows = []
    for acc, pdbs in local_pairs().items():
        if len(pdbs) >= 2:
            pair_rows.append(_superpose_pair(acc, pdbs[0], pdbs[1]))
        af_rows.append(_ligand_onto_af(acc, pdbs[0]))
    ok = [r["rmsd_ca"] for r in pair_rows if r.get("rmsd_ca") is not None]
    payload = {
        "retrieved_at": utc_now(),
        "experimental_vs_experimental": pair_rows,
        "ligand_onto_alphafold": af_rows,
        "experimental_rmsd_mean": None if not ok else sum(ok) / len(ok),
        "note": "Kabsch on SIFTS-shared Cα. AlphaFold side drops pLDDT<70, then up to three outlier trims. A pair that stays above 10 Å is left in the mean.",
    }
    _write(RESULTS / "superposition.json", payload)
    return payload


def pocket_recall() -> dict[str, Any]:
    ext = _load(RESULTS / "l2_external_baselines.json")
    chosen = []
    for gene in ext.get("genes") or []:
        pr = ((gene.get("p2rank") or {}).get("overlap_top3") or {}).get("recall")
        fp = ((gene.get("fpocket") or {}).get("overlap_top3") or {}).get("recall")
        if pr is None and fp is None:
            continue
        chosen.append(
            {
                "symbol": gene.get("symbol"),
                "uniprot": gene.get("uniprot"),
                "n_experimental_residues": (gene.get("p2rank") or {}).get("overlap_top3", {}).get("n_experimental_residues")
                or (gene.get("fpocket") or {}).get("overlap_top3", {}).get("n_experimental_residues"),
                "p2rank_recall_top3": pr,
                "fpocket_recall_top3": fp,
            }
        )
        if len(chosen) >= 8:
            break
    payload = {
        "retrieved_at": utc_now(),
        "n": len(chosen),
        "pockets": chosen,
        "source": "results/l2_external_baselines.json overlap_top3",
        "note": "Experimental pocket is the drug-like/cofactor 5 Å residue union. Tools are external.",
    }
    _write(RESULTS / "pocket_recall_drugs.json", payload)
    return payload


def patch_index(gold: dict[str, Any], sup: dict[str, Any], pockets: dict[str, Any]) -> None:
    l1 = _load(RESULTS / "models" / "l1" / "metrics.json")
    test = l1.get("test") or {}
    cal = (test.get("calibration_C_gbdt") or [])[:8]
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        if not path.exists():
            continue
        index = _load(path)
        index["gold_standard"] = {"n_mapped": gold.get("n_mapped"), "n_queries": gold.get("n_queries")}
        af_rows = sup.get("ligand_onto_alphafold") or []
        index["superposition"] = {
            "experimental_rmsd_mean": sup.get("experimental_rmsd_mean"),
            "n_af": sum(1 for r in af_rows if r.get("status") == "ok"),
            "experimental": [
                {
                    "accession": r.get("accession"),
                    "rmsd_ca": r.get("rmsd_ca"),
                    "n_pairs": r.get("n_pairs"),
                    "status": r.get("status"),
                }
                for r in (sup.get("experimental_vs_experimental") or [])
            ],
            "alphafold": [
                {
                    "accession": r.get("accession"),
                    "pdb_id": r.get("pdb_id"),
                    "rmsd_ca": r.get("rmsd_ca"),
                    "n_pairs": r.get("n_pairs"),
                    "confidence": r.get("confidence"),
                    "n_centers_within_2A_of_af_ca": r.get("n_centers_within_2A_of_af_ca"),
                    "status": r.get("status"),
                }
                for r in af_rows
            ],
        }
        index["pocket_recall_drugs"] = pockets.get("pockets")
        block = dict(index.get("l1") or {})
        block["calibration_gbdt"] = cal
        index["l1"] = block
        _write(path, index)


def write_panel_accessions() -> int:
    panel = _load(CONFIG / "train_panel.json")
    genes = panel.get("genes") or []
    lines = [
        "panel_n: " + str(len(genes)),
        "panel_accessions:",
    ]
    for gene in genes:
        lines.append(f"  - {{symbol: {gene['symbol']}, uniprot: {gene['uniprot']}}}")
    path = CONFIG / "gene_selection.yaml"
    text = path.read_text(encoding="utf-8")
    marker = "panel_file:"
    head = text.split("panel_accessions:")[0]
    if marker not in head:
        head = text
    if not head.endswith("\n"):
        head += "\n"
    # Keep the rule header; replace from panel_file downward so the list is not duplicated.
    kept = []
    for line in head.splitlines():
        if line.startswith("panel_file:"):
            break
        kept.append(line)
    body = "\n".join(kept) + "\npanel_file: config/train_panel.json\n" + "\n".join(lines) + "\n"
    path.write_text(body, encoding="utf-8")
    return len(genes)


def run() -> dict[str, Any]:
    ensure_dirs()
    n_panel = write_panel_accessions()
    gold = gold_table()
    sup = superposition()
    pockets = pocket_recall()
    patch_index(gold, sup, pockets)
    summary = {
        "gold_mapped": gold.get("n_mapped"),
        "gold_n": gold.get("n_queries"),
        "superposition_rmsd_mean": sup.get("experimental_rmsd_mean"),
        "af_ok": sum(1 for r in sup.get("ligand_onto_alphafold") or [] if r.get("status") == "ok"),
        "pockets": pockets.get("n"),
        "panel_n": n_panel,
    }
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
