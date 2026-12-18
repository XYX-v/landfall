export type FiveWayPocket = {
  inPocket: boolean | null;
  dist: number | null;
};

export type FiveWayChembl = {
  drop: number;
  n: number;
};

export type FiveWay = {
  gbdt: number | null;
  gnn: number | null;
  am: number | null;
  pocket: FiveWayPocket | null;
  chembl: FiveWayChembl | null;
};

export function fiveWay(input: {
  gbdt: number | null | undefined;
  gnn: number | null | undefined;
  am: number | null | undefined;
  inPocket?: boolean | null;
  ligandDist?: number | null;
  chemblDrop?: number | null;
  chemblN?: number | null;
}): FiveWay {
  const pocketRecorded = input.inPocket != null || (input.ligandDist != null && Number.isFinite(input.ligandDist));
  const n = input.chemblN;
  return {
    gbdt: input.gbdt ?? null,
    gnn: input.gnn ?? null,
    am: input.am ?? null,
    pocket: pocketRecorded
      ? { inPocket: input.inPocket ?? null, dist: input.ligandDist ?? null }
      : null,
    chembl: n != null && n > 0 ? { drop: input.chemblDrop ?? 0, n } : null,
  };
}

export function atQueryMatches(
  at: { protein_pos?: number | null; aa_alt?: string | null } | null | undefined,
  pos: number | null,
  aaAlt: string | null,
): boolean {
  if (!at || pos == null || at.protein_pos !== pos) return false;
  if (aaAlt && at.aa_alt && at.aa_alt !== aaAlt) return false;
  return true;
}

export function neighborResidues(neighbors: number[] | null | undefined, pos: number | null): number[] {
  if (!neighbors?.length) return [];
  return neighbors.filter((p) => p !== pos);
}
