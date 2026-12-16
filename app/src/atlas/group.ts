import type { QueryRecord } from "../lib/types";

export type GeneGroup = { gene: string; items: QueryRecord[] };

export function groupQueries(list: QueryRecord[]): GeneGroup[] {
  const order: string[] = [];
  const map = new Map<string, QueryRecord[]>();
  for (const q of list) {
    if (!map.has(q.gene)) {
      order.push(q.gene);
      map.set(q.gene, []);
    }
    map.get(q.gene)!.push(q);
  }
  return order.map((gene) => ({ gene, items: map.get(gene)! }));
}

/** Keep genes that have a bundle but no demo query (GBA). Do not invent rows. */
export function withEmptyGenes(groups: GeneGroup[], genes: string[]): GeneGroup[] {
  const seen = new Set(groups.map((g) => g.gene));
  const extra = genes.filter((gene) => !seen.has(gene)).map((gene) => ({ gene, items: [] as QueryRecord[] }));
  return extra.length ? [...groups, ...extra] : groups;
}
