import type { DemoQuery } from "./types";
import { findQuery } from "./select";

export type ParseHit = {
  query: string;
  gene?: string;
  status: string;
  reason: string;
};

export type ParseResult =
  | { kind: "empty" }
  | { kind: "exact"; hit: ParseHit }
  | { kind: "candidates"; hits: ParseHit[]; reason: string }
  | { kind: "none"; reason: string };

const AA3: Record<string, string> = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G",
  HIS: "H", ILE: "I", LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S",
  THR: "T", TRP: "W", TYR: "Y", VAL: "V", TER: "*", STOP: "*",
};

function compactAa(text: string): string {
  return text
    .toUpperCase()
    .replace(/P\./g, "")
    .replace(/\s+/g, "")
    .replace(/[A-Z]{3}(?=\d)/g, (m) => AA3[m] ?? m);
}

function toHit(q: DemoQuery, reason: string): ParseHit {
  return { query: q.query, gene: q.gene, status: q.status, reason };
}

function unique(hits: ParseHit[]): ParseHit[] {
  const seen = new Set<string>();
  const out: ParseHit[] = [];
  for (const hit of hits) {
    const key = hit.query.toUpperCase();
    if (seen.has(key)) continue;
    seen.add(key);
    out.push(hit);
  }
  return out;
}

export function parseOmnibox(text: string, queries: DemoQuery[]): ParseResult {
  const raw = text.trim();
  if (!raw) return { kind: "empty" };

  const exact = findQuery(queries, raw);
  if (exact) return { kind: "exact", hit: toHit(exact, "exact") };

  const upper = raw.toUpperCase();
  const hits: ParseHit[] = [];

  const rs = upper.match(/^RS\d+$/);
  if (rs) {
    for (const q of queries) {
      const id = q.parsed?.rsid?.toUpperCase();
      if (id === upper) hits.push(toHit(q, "rsid"));
      if (q.query.toUpperCase() === upper) hits.push(toHit(q, "rsid"));
    }
  }

  const hgvsC = raw.match(/(?:^|[:\s])(c\.\d+[ACGT]>[ACGT])/i);
  const hgvsP = raw.match(/(?:p\.)?([A-Z]{1,3}\d+[A-Z]{1,3}|\*)/i);
  const geneAa = raw.match(/^([A-Z0-9]{2,8})[\s:_-]+(?:P\.)?([A-Z]{1,3}\d+[A-Z*]{1,4})$/i);
  const aaOnly = raw.match(/^(?:P\.)?([A-Z]{1,3}\d+[A-Z*]{1,4})$/i);
  const geneOnly = raw.match(/^([A-Z0-9]{2,8})$/i);

  for (const q of queries) {
    const qU = q.query.toUpperCase();
    if (geneAa) {
      const gene = geneAa[1].toUpperCase();
      const aa = compactAa(geneAa[2]);
      if (q.gene?.toUpperCase() === gene && compactAa(qU).includes(aa)) {
        hits.push(toHit(q, "gene+aa"));
      }
    }
    if (aaOnly) {
      const aa = compactAa(aaOnly[1]);
      if (compactAa(qU).endsWith(aa) || compactAa(qU).includes(` ${aa}`)) {
        hits.push(toHit(q, "aa"));
      }
    }
    if (geneOnly && q.gene?.toUpperCase() === geneOnly[1].toUpperCase()) {
      hits.push(toHit(q, "gene"));
    }
    if (hgvsC) {
      const needle = hgvsC[1].toUpperCase();
      if ((q.consequences ?? []).some((c) => (c.hgvs_c ?? "").toUpperCase().includes(needle))) {
        hits.push(toHit(q, "hgvs_c"));
      }
    }
    if (hgvsP) {
      const compact = compactAa(hgvsP[1]);
      if ((q.consequences ?? []).some((c) => c.hgvs_p && compactAa(c.hgvs_p).includes(compact))) {
        hits.push(toHit(q, "hgvs_p"));
      }
    }
    if (qU.includes(upper) || upper.includes(qU)) {
      hits.push(toHit(q, "contains"));
    }
  }

  const uniq = unique(hits);
  if (uniq.length === 1) return { kind: "exact", hit: uniq[0] };
  if (uniq.length > 1) return { kind: "candidates", hits: uniq, reason: "ambiguous" };
  return { kind: "none", reason: "no match in demo slice" };
}

export function reportPath(query: string): string {
  const parts = query.trim().split(/\s+/);
  if (parts.length >= 2) return `/m/${encodeURIComponent(parts[0])}/${encodeURIComponent(parts.slice(1).join(""))}`;
  return `/explore?q=${encodeURIComponent(query)}`;
}

export function queryFromRoute(gene?: string, variant?: string): string | null {
  if (!gene || !variant) return null;
  return `${gene} ${variant}`.replace(/\+/g, " ");
}
