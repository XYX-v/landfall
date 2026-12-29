import type { ChemblImpact, DemoIndex, GeneBundle } from "./types";

export type ChemblPairRow = NonNullable<NonNullable<GeneBundle["chembl"]>["pairs"]>[number];

export const PAIR_SCOPE = [
  { gene: "BRAF", mut: "V600E", source: "bundle" as const },
  { gene: "EGFR", mut: "L858R", source: "bundle" as const },
  { gene: "KRAS", mut: "G12C", source: "bundle" as const },
  { gene: "ABL1", mut: "T315I", source: "l3_examples" as const },
  { gene: "EGFR", mut: "T790M", source: "l3_examples" as const },
];

export type PairScopeRow = (typeof PAIR_SCOPE)[number];

export type CollapsedImpact = ChemblImpact & { n_assays: number };

export type PairRecord = {
  gene: string;
  mut: string;
  source: PairScopeRow["source"];
  chemblId: string;
  name: string | null;
  pair: ChemblPairRow | null;
  impacts: CollapsedImpact[];
  nPairs: number;
  nImpacts: number;
  nExperiment: number;
  nPrediction: number;
  nPosAll: number | null;
  nPairsAll: number | null;
  split: string | null;
  pairMethod: string | null;
  dataSource: string;
  dataField: string;
};

export function pairHref(gene: string, mut: string, chembl?: string | null): string {
  const base = `#/pair/${encodeURIComponent(gene)}/${encodeURIComponent(mut)}`;
  return chembl ? `${base}/${encodeURIComponent(chembl)}` : base;
}

export function inPairScope(gene: string, mut: string): PairScopeRow | null {
  return PAIR_SCOPE.find((s) => s.gene === gene.toUpperCase() && s.mut === mut.toUpperCase()) ?? null;
}

export function collapseImpacts(impacts: ChemblImpact[]): CollapsedImpact[] {
  const map = new Map<string, CollapsedImpact>();
  for (const i of impacts) {
    const key = `${i.chembl_id ?? ""}|${i.source ?? ""}|${i.mutation ?? ""}|${i.standard_type ?? ""}`;
    const prev = map.get(key);
    if (prev) prev.n_assays += 1;
    else map.set(key, { ...i, n_assays: 1 });
  }
  return [...map.values()];
}

export function impactsForMutation(impacts: ChemblImpact[] | undefined, mutation: string): ChemblImpact[] {
  return (impacts ?? []).filter((i) => i.mutation === mutation);
}

export function pairPack(
  gene: GeneBundle | null,
  index: DemoIndex | null,
  symbol: string,
  mut: string,
): {
  scope: PairScopeRow;
  pairs: NonNullable<NonNullable<GeneBundle["chembl"]>["pairs"]>;
  impacts: ChemblImpact[];
  nPairsAll: number | null;
  nPosAll: number | null;
  split: string | null;
  method: string | null;
  dataSource: string;
  dataField: string;
} | null {
  const scope = inPairScope(symbol, mut);
  if (!scope) return null;
  if (scope.source === "bundle") {
    const chembl = gene?.chembl;
    if (!chembl || chembl.mutation !== mut) return null;
    const impacts = impactsForMutation(chembl.impacts, mut);
    return {
      scope,
      pairs: chembl.pairs ?? [],
      impacts,
      nPairsAll: chembl.pairs?.length ?? null,
      nPosAll: impacts.filter((i) => i.source === "experiment" && i.y === 1).length,
      split: null,
      method: chembl.method ?? chembl.pairs?.[0]?.method ?? null,
      dataSource: `demo-data/genes/${symbol}.json`,
      dataField: "chembl.pairs / chembl.impacts",
    };
  }
  const ex = index?.l3_examples?.find((e) => e.symbol === symbol && e.mutation === mut);
  if (!ex) return null;
  return {
    scope,
    pairs: [],
    impacts: ex.impacts ?? [],
    nPairsAll: ex.n_pairs_all ?? null,
    nPosAll: ex.n_pos_all ?? null,
    split: ex.split ?? null,
    method: null,
    dataSource: "demo-data/index.json",
    dataField: "l3_examples[].impacts",
  };
}

export function buildPair(
  pack: NonNullable<ReturnType<typeof pairPack>>,
  chemblId: string,
): PairRecord | null {
  const id = chemblId.toUpperCase();
  const pair = pack.pairs.find((p) => (p.chembl_id ?? "").toUpperCase() === id) ?? null;
  const impacts = collapseImpacts(pack.impacts.filter((i) => (i.chembl_id ?? "").toUpperCase() === id));
  if (!pair && impacts.length === 0) return null;
  const name = pair?.pref_name ?? impacts.find((i) => i.pref_name)?.pref_name ?? null;
  return {
    gene: pack.scope.gene,
    mut: pack.scope.mut,
    source: pack.scope.source,
    chemblId: pair?.chembl_id ?? impacts[0]?.chembl_id ?? chemblId,
    name,
    pair,
    impacts,
    nPairs: pack.pairs.length,
    nImpacts: pack.impacts.length,
    nExperiment: pack.impacts.filter((i) => i.source === "experiment").length,
    nPrediction: pack.impacts.filter((i) => i.source !== "experiment").length,
    nPosAll: pack.nPosAll,
    nPairsAll: pack.nPairsAll,
    split: pack.split,
    pairMethod: pair?.method ?? pack.method,
    dataSource: pack.dataSource,
    dataField: pack.dataField,
  };
}
