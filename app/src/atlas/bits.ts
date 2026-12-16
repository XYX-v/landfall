import { clnsigShort, fmt } from "../lib/format";
import { activeConsequence } from "../lib/query";
import type { QueryRecord } from "../lib/types";

export function bitsOf(q: QueryRecord, lang: "zh" | "en"): string[] {
  const c = activeConsequence(q);
  const genome =
    q.coord_lock?.genome && !/pending/i.test(q.coord_lock.genome)
      ? q.coord_lock.genome
      : c?.chrom && c.pos && c.pos > 0 && c.ref && c.alt
        ? `${c.chrom}:${c.pos} ${c.ref}>${c.alt}`
        : null;
  const cv = q.clinvar_at_site?.[0] ?? null;
  const am = q.alphamissense_at_site?.am_pathogenicity ?? null;
  const out: string[] = [];
  if (genome) out.push(genome);
  if (cv) {
    const stars = cv.stars == null ? "" : ` ${cv.stars}★`;
    out.push(`ClinVar ${clnsigShort(cv.clnsig, lang)}${stars}`);
  }
  if (am !== null) out.push(`AM ${fmt(am, 3)}`);
  return out;
}
