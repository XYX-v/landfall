import { clinvarAt, type ClinvarRow } from "./clinvar";
import type { GeneBundle, L1ScoreFile, L2ScoreFile } from "./types";

export type LookupGene = {
  symbol: string;
  uniprot: string | null;
  length: number;
  wt: string | null;
  wt_source: string | null;
  mane_transcript: string | null;
  mane_protein_length: number | null;
  mane_matches_uniprot: boolean | null;
  l1_model: string | null;
  l1_n: number;
  l1_positions: number[][];
  l2_model: string | null;
  l2_positions: number[][];
  alphamissense: boolean;
  pocket_residues: number[][];
  full_records: number;
};

export type LookupFile = {
  built_at: string;
  amino_acids: string;
  n_genes: number;
  n_full_records: number;
  genes: LookupGene[];
};

export const AA_ORDER = "ACDEFGHIKLMNPQRSTVWY";

export function inRanges(ranges: number[][] | undefined, pos: number): boolean {
  if (!ranges) return false;
  for (const r of ranges) {
    const lo = r[0];
    const hi = r.length > 1 ? r[1] : r[0];
    if (pos >= lo && pos <= hi) return true;
  }
  return false;
}

export function countRanges(ranges: number[][] | undefined): number {
  if (!ranges) return 0;
  let n = 0;
  for (const r of ranges) n += (r.length > 1 ? r[1] : r[0]) - r[0] + 1;
  return n;
}

export function geneOf(lookup: LookupFile | null, symbol: string | null | undefined): LookupGene | null {
  if (!lookup || !symbol) return null;
  const up = symbol.toUpperCase();
  return lookup.genes.find((g) => g.symbol.toUpperCase() === up) ?? null;
}

export type Resolution =
  | { ok: true; gene: LookupGene; pos: number; wt: string; alt: string; mutation: string }
  | { ok: false; reason: "no-gene" | "no-sequence" | "out-of-range" | "wrong-wt" | "same-aa" | "bad-alt"; gene: LookupGene | null; pos?: number; expectedWt?: string };

/**
 * Check a substitution against the bundled reference sequence. The input is
 * rejected rather than silently corrected: a wrong wild-type letter usually
 * means a different isoform numbering, which the page must say out loud.
 */
export function resolveMutation(
  lookup: LookupFile | null,
  symbol: string | null | undefined,
  mut: string | null | undefined,
): Resolution {
  const gene = geneOf(lookup, symbol);
  if (!gene) return { ok: false, reason: "no-gene", gene: null };
  const m = (mut ?? "").toUpperCase().replace(/^P\./, "").trim();
  const parts = m.match(/^([A-Z])(\d{1,5})([A-Z])$/);
  if (!parts) return { ok: false, reason: "bad-alt", gene };
  const wtLetter = parts[1];
  const pos = Number(parts[2]);
  const alt = parts[3];
  if (!AA_ORDER.includes(alt)) return { ok: false, reason: "bad-alt", gene, pos };
  if (!gene.wt) return { ok: false, reason: "no-sequence", gene, pos };
  if (pos < 1 || pos > gene.wt.length) return { ok: false, reason: "out-of-range", gene, pos };
  const expected = gene.wt[pos - 1];
  if (expected !== wtLetter) return { ok: false, reason: "wrong-wt", gene, pos, expectedWt: expected };
  if (alt === wtLetter) return { ok: false, reason: "same-aa", gene, pos, expectedWt: expected };
  return { ok: true, gene, pos, wt: wtLetter, alt, mutation: `${wtLetter}${pos}${alt}` };
}

/** Substitutions at one residue, ordered by L1 score when the bundle has one. */
export type AltOption = { alt: string; l1: number | null };

export function altsAt(l1: L1ScoreFile | null, pos: number, wt: string | null): AltOption[] {
  const out: AltOption[] = [];
  for (const alt of AA_ORDER) {
    if (wt && alt === wt) continue;
    const cell = l1?.cells.find((c) => c.pos === pos && c.alt === alt) ?? null;
    out.push({ alt, l1: cell?.p_gbdt ?? null });
  }
  return out;
}

export type DerivedRecord = {
  symbol: string;
  mutation: string;
  pos: number;
  wt: string;
  alt: string;
  uniprot: string | null;
  transcript: string | null;
  l1: number | null;
  l1Model: string | null;
  l2: number | null;
  l2Model: string | null;
  am: number | null;
  amClass: string | null;
  clinvarAtResidue: ClinvarRow[];
  clinvarExact: ClinvarRow | null;
  domain: { type: string; begin: number; end: number; description?: string | null } | null;
  inExperimentalPocket: boolean;
  pocketLigands: string[];
  structureAvailable: boolean;
};

/**
 * Assemble what the bundles already hold for one substitution. Anything absent
 * stays null; the caller renders those as "not recorded", never as zero.
 */
export function deriveRecord(
  gene: GeneBundle | null,
  l1: L1ScoreFile | null,
  l2: L2ScoreFile | null,
  res: Extract<Resolution, { ok: true }>,
): DerivedRecord | null {
  if (!gene) return null;
  const { pos, wt, alt } = res;

  const l1Cell = l1?.cells.find((c) => c.pos === pos && c.alt === alt) ?? null;
  const l2Cell = l2?.residues.find((r) => r.pos === pos) ?? null;

  const sat = gene.alphamissense?.saturation ?? null;
  let am: number | null = null;
  let amClass: string | null = null;
  if (sat?.scores && sat.amino_acids) {
    const col = sat.amino_acids.indexOf(alt);
    const row = sat.scores[pos - 1];
    if (col >= 0 && row) {
      const v = row[col];
      am = v === null || v === undefined ? null : v;
      const klass = sat.classes?.[pos - 1]?.[col];
      amClass = klass ?? null;
    }
  }

  const atResidue = clinvarAt(gene, pos).filter((r) => r.aa_ref === wt);
  const exact = atResidue.find((r) => r.aa_alt === alt);

  const feats = (gene.uniprot?.features ?? []).filter((f) => f.begin <= pos && f.end >= pos);
  const narrow = [...feats].sort((a, b) => a.end - a.begin - (b.end - b.begin));
  const domain = narrow.find((f) => f.type === "Domain") ?? narrow[0] ?? null;

  const pockets = gene.structure?.experimental?.pockets?.pockets ?? [];
  const ligands: string[] = [];
  for (const p of pockets) {
    if ((p.residues ?? []).some((r) => r.uniprot_pos === pos)) {
      if (p.comp_id) ligands.push(p.comp_id);
    }
  }

  return {
    symbol: gene.symbol,
    mutation: res.mutation,
    pos,
    wt,
    alt,
    uniprot: gene.uniprot?.accession ?? null,
    transcript: gene.active_transcript_id ?? null,
    l1: l1Cell?.p_gbdt ?? null,
    l1Model: l1?.model_version ?? null,
    l2: l2Cell?.p_gbdt ?? null,
    l2Model: l2?.model_version ?? null,
    am,
    amClass,
    clinvarAtResidue: atResidue,
    clinvarExact: exact ?? null,
    domain,
    inExperimentalPocket: ligands.length > 0,
    pocketLigands: [...new Set(ligands)],
    structureAvailable: gene.structure?.alphafold?.ok === true || !!gene.structure?.experimental?.pdb_id,
  };
}

export type Suggestion = {
  symbol: string;
  mutation: string;
  pos: number;
  wt: string;
  alt: string;
  full: boolean;
};

/**
 * Offer substitutions for a half-typed query such as "BRAF V600" or "TP53 R175".
 * Only positions that exist in the reference sequence are suggested.
 */
export function suggestAlts(
  lookup: LookupFile | null,
  symbol: string,
  pos: number,
  wt: string | null,
  fullSet: Set<string>,
  limit = 8,
): Suggestion[] {
  const gene = geneOf(lookup, symbol);
  if (!gene?.wt || pos < 1 || pos > gene.wt.length) return [];
  const ref = gene.wt[pos - 1];
  if (wt && wt !== ref) return [];
  const out: Suggestion[] = [];
  for (const alt of AA_ORDER) {
    if (alt === ref) continue;
    const mutation = `${ref}${pos}${alt}`;
    out.push({ symbol: gene.symbol, mutation, pos, wt: ref, alt, full: fullSet.has(`${gene.symbol} ${mutation}`) });
  }
  out.sort((a, b) => Number(b.full) - Number(a.full));
  return out.slice(0, limit);
}
