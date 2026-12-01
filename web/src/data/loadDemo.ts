import type { DemoBundle, DemoIndex, DemoQuery, GeneBundle } from "./types";

export async function loadDemo(): Promise<DemoBundle | null> {
  const indexRes = await fetch("/demo-data/index.json");
  if (!indexRes.ok) return null;
  const index = (await indexRes.json()) as DemoIndex;
  if (!index.genes?.length) return null;
  const queriesRes = await fetch("/demo-data/queries.json");
  if (!queriesRes.ok) return null;
  const queriesDoc = (await queriesRes.json()) as { queries: DemoQuery[] };
  const genes: Record<string, GeneBundle> = {};
  for (const symbol of index.genes) {
    const res = await fetch(`/demo-data/genes/${symbol}.json`);
    if (!res.ok) continue;
    genes[symbol] = (await res.json()) as GeneBundle;
  }
  if (!Object.keys(genes).length) return null;
  return { index, queries: queriesDoc.queries || [], genes };
}
