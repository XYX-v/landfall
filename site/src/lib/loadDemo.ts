import { demoUrl } from "./assets";
import type { DemoBundle, DemoIndex, DemoQuery, GeneBundle } from "./types";

async function getJson<T>(path: string): Promise<T | null> {
  const res = await fetch(demoUrl(path));
  if (!res.ok) return null;
  return (await res.json()) as T;
}

export async function loadIndex(): Promise<DemoIndex | null> {
  return getJson<DemoIndex>("demo-data/index.json");
}

export async function loadQueries(): Promise<DemoQuery[]> {
  const doc = await getJson<{ queries: DemoQuery[] }>("demo-data/queries.json");
  return doc?.queries ?? [];
}

export async function loadGene(symbol: string): Promise<GeneBundle | null> {
  return getJson<GeneBundle>(`demo-data/genes/${symbol}.json`);
}

export async function loadDemo(): Promise<DemoBundle | null> {
  const index = await loadIndex();
  if (!index?.genes?.length) return null;
  const queries = await loadQueries();
  const genes: Record<string, GeneBundle> = {};
  await Promise.all(
    index.genes.map(async (symbol) => {
      const gene = await loadGene(symbol);
      if (gene) genes[symbol] = gene;
    }),
  );
  if (!Object.keys(genes).length) return null;
  return { index, queries, genes };
}
