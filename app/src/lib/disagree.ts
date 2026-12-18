import { atQueryMatches } from "./landing";
import type { GraphRow } from "./graph";
import type { GeneBundle } from "./types";

export type DisagreeRow = {
  query: string;
  gene: string;
  mutation: string;
  href: string;
  l1: number | null;
  gnn: number | null;
  am: number | null;
  pocketDist: number | null;
  inPocket: boolean | null;
  gnnOrigin: string | null;
  missing: { gnn: boolean; am: boolean; pocket: boolean };
};

function parseMut(mutation: string): { pos: number; alt: string } | null {
  const m = mutation.match(/^([A-Z])(\d+)([A-Z])$/i);
  if (!m) return null;
  return { pos: Number(m[2]), alt: m[3].toUpperCase() };
}

export function disagreeRow(graph: GraphRow, gene: GeneBundle | null): DisagreeRow {
  const parsed = parseMut(graph.mutation);
  const at = gene?.models?.l1?.at_query ?? null;
  const hit = parsed ? atQueryMatches(at, parsed.pos, parsed.alt) : false;
  const gnn = hit ? at?.p_gnn ?? null : null;
  const am = graph.am ?? null;
  const pocketDist = graph.ligand_dist ?? null;
  const inPocket = graph.in_pocket ?? null;
  return {
    query: graph.query,
    gene: graph.gene,
    mutation: graph.mutation,
    href: graph.href,
    l1: graph.l1 ?? null,
    gnn,
    am,
    pocketDist,
    inPocket,
    gnnOrigin: hit ? at?.origin ?? null : null,
    missing: {
      gnn: gnn == null,
      am: am == null,
      pocket: pocketDist == null && inPocket == null,
    },
  };
}

export function missingCounts(rows: DisagreeRow[]): { n: number; gnn: number; am: number; pocket: number; gnnPresent: number } {
  return {
    n: rows.length,
    gnn: rows.filter((r) => r.missing.gnn).length,
    am: rows.filter((r) => r.missing.am).length,
    pocket: rows.filter((r) => r.missing.pocket).length,
    gnnPresent: rows.filter((r) => !r.missing.gnn).length,
  };
}
