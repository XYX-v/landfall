"""Build demo-data JSON from cached Ensembl/UniProt + local slices."""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path
from typing import Any

from landfall.consequence import (
    Exon,
    Transcript,
    consequence_as_dict,
    genomic_snv_to_consequence,
    protein_change_to_snv,
)
from landfall.genetic_code import translate
from landfall.parse import parse_query
from pipeline.fetch_genes import fetch_ensembl_gene, fetch_uniprot, map_translation
from pipeline.fetch_structures import structure_bundle
from pipeline.net import utc_now
from pipeline.paths import APP_DEMO, DEMO, RESULTS, SLICES, WEB_DEMO, ensure_dirs
from pipeline.slice import gtex_rows, iter_clinvar_records

FEATURE_KEEP = {
    "Domain",
    "Region",
    "Motif",
    "Repeat",
    "Zinc finger",
    "Transmembrane",
    "Binding site",
    "Active site",
    "Site",
    "Coiled coil",
    "Topological domain",
}


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _tx_from_ensembl(symbol: str, blob: dict[str, Any], *, allow_noncoding: bool = False) -> Transcript | None:
    raw = blob["raw"]
    translation = blob.get("translation") or {}
    cds_seq = ((blob.get("cds") or {}).get("seq") or "").upper().replace("U", "T")
    if not cds_seq or not translation.get("id"):
        if not allow_noncoding:
            return None
        cds_seq = ""
    chrom = str(raw.get("seq_region_name") or "")
    strand = 1 if int(raw.get("strand") or 1) > 0 else -1
    t0 = translation.get("start")
    t1 = translation.get("end")
    exons: list[Exon] = []
    for ex in blob.get("exons") or []:
        cds_s = cds_e = None
        if t0 is not None and t1 is not None:
            lo = max(int(ex["start"]), int(t0))
            hi = min(int(ex["end"]), int(t1))
            if lo <= hi:
                cds_s, cds_e = lo, hi
        exons.append(
            Exon(
                chrom=str(ex.get("seq_region_name") or chrom),
                start=int(ex["start"]),
                end=int(ex["end"]),
                strand=strand,
                cds_start=cds_s,
                cds_end=cds_e,
            )
        )
    protein = translate(cds_seq)
    return Transcript(
        transcript_id=raw["id"],
        gene_symbol=symbol,
        chrom=chrom,
        strand=strand,
        is_mane=bool(blob.get("is_mane_select")),
        protein_id=translation.get("id"),
        cds=cds_seq,
        protein=protein,
        exons=exons,
    )


def _uniprot_features(payload: dict[str, Any]) -> list[dict[str, Any]]:
    out = []
    for feat in payload.get("features") or []:
        ftype = feat.get("type")
        if ftype not in FEATURE_KEEP:
            continue
        loc = feat.get("location") or {}
        begin = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        if begin is None or end is None:
            continue
        out.append(
            {
                "type": ftype,
                "begin": int(begin),
                "end": int(end),
                "description": feat.get("description") or feat.get("ligand", {}).get("name"),
            }
        )
    return out


def _gtex_for_gene(rows: list[dict[str, Any]], symbol: str, ensembl_id: str | None) -> dict[str, Any] | None:
    symbol_u = symbol.upper()
    ens = (ensembl_id or "").split(".")[0].upper()
    for row in rows:
        desc = (row.get("description") or "").upper()
        name = (row.get("name") or "").split(".")[0].upper()
        if desc == symbol_u or name == ens:
            return row
    return None


def _pick_active(txs: list[Transcript], uniprot_seq: str) -> Transcript | None:
    if not txs:
        return None
    up = uniprot_seq.upper()
    mane = [t for t in txs if t.is_mane]
    if mane:
        return mane[0]
    matched = [t for t in txs if t.protein.rstrip("*") == up]
    if matched:
        return matched[0]
    return txs[0]


def build_gene_bundle(
    *,
    symbol: str,
    uniprot_acc: str,
    ensembl: dict[str, Any],
    uniprot: dict[str, Any],
    clinvar_records: list[dict[str, Any]],
    gtex: dict[str, Any] | None,
) -> dict[str, Any]:
    lookup = ensembl["lookup"]
    up = uniprot["payload"]
    up_seq = ((up.get("sequence") or {}).get("value") or "").upper()
    transcripts: list[Transcript] = []
    skipped = []
    for blob in ensembl["transcripts"]:
        tx = _tx_from_ensembl(symbol, blob)
        if tx is None:
            skipped.append({"id": (blob.get("raw") or {}).get("id"), "reason": "no_cds_or_translation"})
            continue
        coding_len = sum((e.cds_end - e.cds_start + 1) for e in tx.exons if e.cds_start and e.cds_end)
        if coding_len != len(tx.cds):
            skipped.append(
                {
                    "id": tx.transcript_id,
                    "reason": "cds_length_mismatch",
                    "cds_seq_len": len(tx.cds),
                    "exon_cds_len": coding_len,
                }
            )
            continue
        transcripts.append(tx)

    gene_records = [
        r
        for r in clinvar_records
        if symbol.upper() in (r.get("geneinfo") or "").upper()
        and str(r.get("chrom", "")).replace("chr", "") == str(lookup.get("seq_region_name"))
    ]

    lollipops = []
    active = _pick_active(transcripts, up_seq)
    if active:
        for rec in gene_records:
            alts = [a for a in rec["alt"].split(",") if a]
            if len(rec["ref"]) != 1:
                continue
            for alt in alts:
                if len(alt) != 1:
                    continue
                hit = genomic_snv_to_consequence(active, rec["chrom"], rec["pos"], rec["ref"], alt)
                if not hit.in_cds or hit.protein_pos is None:
                    continue
                lollipops.append(
                    {
                        "clinvar_id": rec["id"],
                        "chrom": rec["chrom"],
                        "pos": rec["pos"],
                        "ref": rec["ref"],
                        "alt": alt,
                        "clnsig": rec.get("clnsig"),
                        "stars": rec.get("stars"),
                        "protein_pos": hit.protein_pos,
                        "aa_ref": hit.aa_ref,
                        "aa_alt": hit.aa_alt,
                        "so_term": hit.so_term,
                        "hgvs_p": hit.hgvs_p,
                    }
                )

    return {
        "symbol": symbol,
        "assembly": "GRCh38",
        "retrieved_at": utc_now(),
        "sources": {
            "ensembl": {
                "base": ensembl.get("ensembl_base"),
                "lookup_url": (ensembl.get("lookup_meta") or {}).get("url"),
                "info": ensembl.get("info"),
            },
            "uniprot": {
                "accession": uniprot_acc,
                "url": (uniprot.get("meta") or {}).get("url"),
                "retrieved_at": (uniprot.get("meta") or {}).get("retrieved_at"),
            },
        },
        "gene": {
            "id": lookup.get("id"),
            "chrom": str(lookup.get("seq_region_name")),
            "start": lookup.get("start"),
            "end": lookup.get("end"),
            "strand": lookup.get("strand"),
            "biotype": lookup.get("biotype"),
        },
        "uniprot": {
            "accession": uniprot_acc,
            "id": up.get("uniProtkbId"),
            "length": (up.get("sequence") or {}).get("length"),
            "sequence_sha256": _sha(up_seq) if up_seq else None,
            "features": _uniprot_features(up),
        },
        "transcripts": [
            {
                "transcript_id": t.transcript_id,
                "protein_id": t.protein_id,
                "is_mane_select": t.is_mane,
                "matches_uniprot_sequence": t.protein.rstrip("*") == up_seq,
                "chrom": t.chrom,
                "strand": t.strand,
                "cds_length": len(t.cds),
                "protein_length": len(t.protein.rstrip("*")),
                "exons": [
                    {
                        "chrom": e.chrom,
                        "start": e.start,
                        "end": e.end,
                        "strand": e.strand,
                        "cds_start": e.cds_start,
                        "cds_end": e.cds_end,
                    }
                    for e in t.exons
                ],
                "cds": t.cds,
                "protein": t.protein,
            }
            for t in transcripts
        ],
        "transcripts_skipped": skipped,
        "clinvar": {
            "n_records_in_geneinfo": len(gene_records),
            "n_snv_mapped_to_active_isoform": len(lollipops),
            "lollipops": lollipops[:400],
            "sites": {
                f"{row['chrom']}:{row['pos']}:{row['ref']}>{row['alt']}": {
                    "clinvar_id": row["clinvar_id"],
                    "clnsig": row.get("clnsig"),
                    "stars": row.get("stars"),
                    "pos": row["pos"],
                    "ref": row["ref"],
                    "alt": row["alt"],
                }
                for row in lollipops
            },
        },
        "gtex": gtex,
        "active_transcript_id": None if active is None else active.transcript_id,
    }


def _coord_lock(hit: dict[str, Any], uniprot_acc: str, structure: str | None = None) -> dict[str, str]:
    genome = f"chr{hit['chrom']}:{hit['pos']} {hit['ref']}>{hit['alt']}"
    cdna = hit.get("hgvs_c") or "—"
    if hit.get("aa_ref") and hit.get("protein_pos") and hit.get("aa_alt"):
        protein = f"{uniprot_acc} p.{hit['aa_ref']}{hit['protein_pos']}{hit['aa_alt']}"
    else:
        protein = uniprot_acc
    return {
        "genome": genome,
        "cdna": cdna,
        "uniprot": protein,
        "structure": structure or "pending SIFTS",
    }


def build_query(
    raw: str,
    bundles: dict[str, dict[str, Any]],
    ensembl_base: str,
) -> dict[str, Any]:
    parsed = parse_query(raw)
    doc: dict[str, Any] = {
        "query": raw,
        "parsed": parsed.__dict__,
        "status": "unresolved",
    }
    if parsed.kind != "gene_aa" or not parsed.gene:
        doc["error"] = f"M1 demo resolver only handles gene+AA queries, got {parsed.kind}"
        return doc
    bundle = bundles.get(parsed.gene)
    if not bundle:
        doc["error"] = f"no demo bundle for {parsed.gene}"
        return doc
    txs = []
    for item in bundle["transcripts"]:
        txs.append(
            Transcript(
                transcript_id=item["transcript_id"],
                gene_symbol=parsed.gene,
                chrom=item["chrom"],
                strand=item["strand"],
                is_mane=item["is_mane_select"],
                protein_id=item.get("protein_id"),
                cds=item["cds"],
                protein=item["protein"],
                exons=[Exon(**ex) for ex in item["exons"]],
            )
        )
    consequences = []
    for tx in txs:
        try:
            hits = protein_change_to_snv(tx, parsed.aa_pos or 0, parsed.aa_ref or "", parsed.aa_alt or "")
        except ValueError as exc:
            consequences.append(
                {
                    "transcript_id": tx.transcript_id,
                    "is_mane": tx.is_mane,
                    "so_term": "unmappable",
                    "note": str(exc),
                    "in_cds": False,
                    "chrom": tx.chrom,
                    "pos": 0,
                    "ref": "N",
                    "alt": "N",
                }
            )
            continue
        consequences.extend(consequence_as_dict(h) for h in hits)

    active_id = bundle.get("active_transcript_id")
    active_hits = [c for c in consequences if c.get("transcript_id") == active_id and c.get("in_cds")]
    if not active_hits:
        active_hits = [c for c in consequences if c.get("is_mane") and c.get("in_cds")]
    if not active_hits:
        active_hits = [c for c in consequences if c.get("in_cds")]
    site = active_hits[0] if active_hits else None
    ensembl_map = None
    mapping_note = None
    active_tx = next((t for t in txs if t.transcript_id == (site or {}).get("transcript_id")), None)
    if active_tx and active_tx.protein_id and parsed.aa_pos:
        try:
            mapped, map_meta = map_translation(ensembl_base, active_tx.protein_id, parsed.aa_pos)
            ensembl_map = {"payload": mapped, "meta": map_meta}
            mappings = mapped.get("mappings") if isinstance(mapped, dict) else None
            if site and mappings:
                m0 = mappings[0]
                same_chrom = str(m0.get("seq_region_name")) == str(site["chrom"])
                g0 = int(m0.get("start") or 0)
                g1 = int(m0.get("end") or 0)
                if g1 < g0:
                    g0, g1 = g1, g0
                in_codon = g0 <= int(site["pos"]) <= g1
                mapping_note = "ensembl_map_codon_contains_snv" if same_chrom and in_codon else "ensembl_map_differs"
        except Exception as exc:  # noqa: BLE001
            mapping_note = f"ensembl_map_failed: {type(exc).__name__}: {exc}"

    clinvar_at_site = []
    if site:
        key = f"{site['chrom']}:{site['pos']}:{site['ref']}>{site['alt']}"
        hit_site = (bundle.get("clinvar") or {}).get("sites") or {}
        if key in hit_site:
            clinvar_at_site = [hit_site[key]]
        else:
            for rec in bundle.get("clinvar", {}).get("lollipops") or []:
                if rec.get("pos") == site["pos"] and rec.get("ref") == site["ref"] and rec.get("alt") == site["alt"]:
                    clinvar_at_site.append(rec)

    doc.update(
        {
            "status": "resolved" if site else "ambiguous_or_unmapped",
            "gene": parsed.gene,
            "active_transcript_id": None if not site else site.get("transcript_id"),
            "consequences": consequences,
            "coord_lock": None
            if not site
            else _coord_lock(
                site,
                bundle["uniprot"]["accession"],
                ((bundle.get("structure") or {}).get("locks") or {}).get(str(site.get("protein_pos"))),
            ),
            "residue_hit": next(
                (
                    r
                    for r in ((bundle.get("structure") or {}).get("residues") or [])
                    if r.get("uniprot_pos") == site.get("protein_pos")
                ),
                None,
            )
            if site
            else None,
            "ensembl_map_check": ensembl_map,
            "mapping_note": mapping_note,
            "clinvar_at_site": clinvar_at_site,
        }
    )
    return doc


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def publish_demo() -> None:
    from pipeline.paths import RAW

    struct_dir = DEMO / "structures"
    struct_dir.mkdir(parents=True, exist_ok=True)
    af_dir = RAW / "alphafold"
    if af_dir.exists():
        for cif in af_dir.glob("*.cif"):
            shutil.copy2(cif, struct_dir / cif.name)
    if WEB_DEMO.exists():
        shutil.copytree(DEMO, WEB_DEMO, dirs_exist_ok=True)
    else:
        shutil.copytree(DEMO, WEB_DEMO)
    if APP_DEMO.exists():
        shutil.copytree(DEMO, APP_DEMO, dirs_exist_ok=True)
    else:
        shutil.copytree(DEMO, APP_DEMO)


def build_all(
    *,
    gene_cfgs: list[dict[str, str]],
    queries: list[str],
    ensembl_docs: dict[str, dict[str, Any]],
    uniprot_docs: dict[str, dict[str, Any]],
    clinvar_slice: Path | None,
    gtex_slice: Path | None,
    ensembl_base: str,
) -> dict[str, Any]:
    ensure_dirs()
    clinvar_records = list(iter_clinvar_records(clinvar_slice)) if clinvar_slice and clinvar_slice.exists() else []
    gtex = gtex_rows(gtex_slice) if gtex_slice and gtex_slice.exists() else []
    bundles: dict[str, dict[str, Any]] = {}
    for cfg in gene_cfgs:
        symbol = cfg["symbol"]
        ensembl_id = (ensembl_docs[symbol]["lookup"] or {}).get("id")
        gtex_row = _gtex_for_gene(gtex, symbol, ensembl_id)
        bundle = build_gene_bundle(
            symbol=symbol,
            uniprot_acc=cfg["uniprot"],
            ensembl=ensembl_docs[symbol],
            uniprot=uniprot_docs[cfg["uniprot"]],
            clinvar_records=clinvar_records,
            gtex=gtex_row,
        )
        demo_pos = []
        for q in queries:
            parsed = parse_query(q)
            if parsed.gene == symbol and parsed.aa_pos:
                demo_pos.append(parsed.aa_pos)
        structure = structure_bundle(cfg["uniprot"], bundle["uniprot"].get("length"), sorted(set(demo_pos)) or [1])
        bundle["structure"] = structure
        bundles[symbol] = bundle
        write_json(DEMO / "genes" / f"{symbol}.json", bundle)

    query_docs = [build_query(q, bundles, ensembl_base) for q in queries]
    index = {
        "assembly": "GRCh38",
        "built_at": utc_now(),
        "genes": [cfg["symbol"] for cfg in gene_cfgs],
        "queries": [q["query"] for q in query_docs],
    }
    write_json(DEMO / "index.json", index)
    write_json(DEMO / "queries.json", {"queries": query_docs})
    write_json(RESULTS / "m1_query_resolution.json", {"queries": query_docs})
    mapping_rows = [
        {
            "query": q["query"],
            "status": q["status"],
            "mapping_note": q.get("mapping_note"),
            "coord_lock": q.get("coord_lock"),
            "n_consequences": len(q.get("consequences") or []),
        }
        for q in query_docs
    ]
    write_json(RESULTS / "mapping_check.json", {"rows": mapping_rows})
    publish_demo()
    return {"index": index, "queries": query_docs, "n_clinvar_slice": len(clinvar_records)}
