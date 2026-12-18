import type { GeneBundle, QueryRecord } from "./types";
import { activeConsequence, findQuery, mutationOf } from "./query";

export type LockNumbers = {
  query: string;
  gene: string;
  mut: string;
  genome: string | null;
  cdna: string | null;
  codonRef: string | null;
  codonAlt: string | null;
  hgvsP: string | null;
  uniprot: string | null;
  uniprotPos: number | null;
  afId: string | null;
  afRes: number | null;
  pdbId: string | null;
  pdbChain: string | null;
  authSeq: number | null;
  labelSeq: number | null;
  residueHitRecorded: boolean;
  structureLock: string | null;
  mappingNote: string | null;
  ensemblStatus: number | null;
  ensemblUrl: string | null;
  ensemblPayload: unknown | null;
};

export type LengthSplit = {
  transcriptId: string;
  maneLength: number;
  uniprotLength: number;
  uniprotAcc: string;
};

export function lockHref(gene: string, mut: string): string {
  return `#/lock/${encodeURIComponent(gene)}/${encodeURIComponent(mut)}`;
}

export function resolveLockAlias(raw: string, queries: QueryRecord[]): { gene: string; mut: string } | null {
  const text = raw.trim();
  if (!text) return null;
  const m = text.match(/^([A-Za-z0-9]+)\s+([A-Za-z]\d+[A-Za-z])$/);
  if (m) {
    const hit = findQuery(queries, m[1], m[2]);
    if (hit) return { gene: hit.gene, mut: mutationOf(hit) };
  }
  const q = queries.find((row) => row.query.toUpperCase() === text.toUpperCase());
  if (q) return { gene: q.gene, mut: mutationOf(q) };
  return null;
}

export function lockCase(q: QueryRecord): LockNumbers {
  const c = activeConsequence(q);
  const hit = q.residue_hit ?? null;
  const recorded = hit != null;
  return {
    query: q.query,
    gene: q.gene,
    mut: mutationOf(q),
    genome: q.coord_lock?.genome ?? null,
    cdna: q.coord_lock?.cdna ?? c?.hgvs_c ?? null,
    codonRef: c?.codon_ref ?? null,
    codonAlt: c?.codon_alt ?? null,
    hgvsP: c?.hgvs_p ?? null,
    uniprot: q.coord_lock?.uniprot ?? null,
    uniprotPos: recorded ? hit.uniprot_pos ?? c?.protein_pos ?? null : c?.protein_pos ?? null,
    afId: recorded ? hit.alphafold_id ?? null : null,
    afRes: recorded ? hit.alphafold_resnum ?? null : null,
    pdbId: recorded ? hit.pdb_id ?? null : null,
    pdbChain: recorded ? hit.chain_id ?? null : null,
    authSeq: recorded ? hit.auth_seq_id ?? null : null,
    labelSeq: recorded ? hit.label_seq_id ?? null : null,
    residueHitRecorded: recorded,
    structureLock: q.coord_lock?.structure ?? null,
    mappingNote: q.mapping_note ?? null,
    ensemblStatus: q.ensembl_map_check?.meta?.status ?? null,
    ensemblUrl: q.ensembl_map_check?.meta?.url ?? null,
    ensemblPayload: q.ensembl_map_check?.payload ?? null,
  };
}

export function lengthSplit(gene: GeneBundle | null, q: QueryRecord | null): LengthSplit | null {
  if (!gene || !q) return null;
  const mane =
    gene.transcripts.find((tr) => tr.transcript_id === q.active_transcript_id && tr.is_mane_select) ??
    gene.transcripts.find((tr) => tr.is_mane_select) ??
    null;
  const uni = gene.uniprot?.length;
  if (!mane || uni == null || mane.protein_length === uni) return null;
  return {
    transcriptId: mane.transcript_id,
    maneLength: mane.protein_length,
    uniprotLength: uni,
    uniprotAcc: gene.uniprot.accession,
  };
}

export function codonArrow(ref: string | null, alt: string | null): string | null {
  if (!ref || !alt) return null;
  return `${ref} → ${alt}`;
}
