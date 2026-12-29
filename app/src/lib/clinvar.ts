import type { GeneBundle } from "./types";

/**
 * `clinvar.lollipops` stops at 400 rows per gene, so counting it by residue
 * reports false zeros (TP53 R175 has several records but none in the sample).
 * `clinvar.sites` is complete but only has genomic coordinates. This places
 * each site on its residue with the bundle's own active transcript.
 * clinvar.test.ts checks the result against every annotated lollipop row.
 */
export type ClinvarRow = {
  clinvar_id: string | null;
  clnsig: string | null;
  stars: number | null;
  protein_pos: number;
  aa_ref: string;
  aa_alt: string | null;
};

const COMP: Record<string, string> = { A: "T", C: "G", G: "C", T: "A" };
const BASES = "TCAG";
const AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

export function translateCodon(codon: string): string | null {
  const [i, j, k] = [...codon].map((b) => BASES.indexOf(b));
  if (codon.length !== 3 || i < 0 || j < 0 || k < 0) return null;
  return AMINO[16 * i + 4 * j + k];
}

const cache = new WeakMap<GeneBundle, ClinvarRow[]>();

export function clinvarRows(gene: GeneBundle): ClinvarRow[] {
  const hit = cache.get(gene);
  if (hit) return hit;
  const rows = build(gene);
  cache.set(gene, rows);
  return rows;
}

function build(gene: GeneBundle): ClinvarRow[] {
  const sites = Object.values(gene.clinvar?.sites ?? {});
  const tx = gene.transcripts?.find((t) => t.transcript_id === gene.active_transcript_id);
  if (!sites.length || !tx) return (gene.clinvar?.lollipops ?? []) as ClinvarRow[];

  const reverse = tx.strand < 0;
  const spans = tx.exons
    .filter((e) => e.cds_start !== null && e.cds_end !== null)
    .map((e) => [Math.min(e.cds_start!, e.cds_end!), Math.max(e.cds_start!, e.cds_end!)])
    .sort((a, b) => (reverse ? b[0] - a[0] : a[0] - b[0]));

  const offsetOf = (pos: number): number | null => {
    let before = 0;
    for (const [lo, hi] of spans) {
      if (pos >= lo && pos <= hi) return before + (reverse ? hi - pos : pos - lo);
      before += hi - lo + 1;
    }
    return null;
  };

  const out: ClinvarRow[] = [];
  for (const s of sites) {
    const off = offsetOf(s.pos);
    if (off === null) continue;
    const ref = reverse ? COMP[s.ref] : s.ref;
    if (!ref || tx.cds[off] !== ref) continue;
    const start = off - (off % 3);
    const codon = tx.cds.slice(start, start + 3);
    const aaRef = translateCodon(codon);
    if (!aaRef) continue;
    // ClinVar writes "." when no alternate base is given: keep the row, leave the residue open.
    const alt = COMP[s.alt] ? (reverse ? COMP[s.alt] : s.alt) : null;
    out.push({
      clinvar_id: s.clinvar_id ?? null,
      clnsig: s.clnsig ?? null,
      stars: s.stars ?? null,
      protein_pos: start / 3 + 1,
      aa_ref: aaRef,
      aa_alt: alt ? translateCodon(codon.slice(0, off % 3) + alt + codon.slice((off % 3) + 1)) : null,
    });
  }
  return out;
}

export function clinvarAt(gene: GeneBundle, pos: number): ClinvarRow[] {
  return clinvarRows(gene)
    .filter((r) => r.protein_pos === pos)
    .sort((a, b) => (b.stars ?? -1) - (a.stars ?? -1));
}
