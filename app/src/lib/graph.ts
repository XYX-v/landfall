export type GraphCompound = {
  chembl_id?: string | null;
  pref_name?: string | null;
  delta_pchembl?: number | null;
  standard_type?: string | null;
};

export type GraphRow = {
  query: string;
  gene: string;
  mutation: string;
  href: string;
  clinvar_id?: string | null;
  clnsig?: string | null;
  stars?: number | null;
  pathogenic?: boolean;
  l1?: number | null;
  am?: number | null;
  l1_am_delta?: number | null;
  pdb_id?: string | null;
  af_id?: string | null;
  in_pocket?: boolean | null;
  ligand_dist?: number | null;
  l3_n_pos?: number | null;
  l3_n_pairs?: number | null;
  l3_compounds?: GraphCompound[];
};

export type GraphFilters = {
  gene?: string;
  in_pocket?: boolean;
  l3_drop?: boolean;
  clinvar?: "pathogenic";
  am_missing?: boolean;
  am_and_l1?: boolean;
  no_structure?: boolean;
  drug?: string;
};

export type GraphPack = {
  schema: string;
  release: string;
  disclaimer: string;
  n: number;
  rows: GraphRow[];
  presets?: Record<string, GraphFilters & { id?: string; note?: string }>;
  note?: string;
};

export const GRAPH_PRESETS: Record<string, GraphFilters & { note?: string }> = {
  "egfr-intersect": {
    gene: "EGFR",
    in_pocket: true,
    l3_drop: true,
    clinvar: "pathogenic",
    am_and_l1: true,
    note: "EGFR ∩ in-pocket ∩ ≥10× drop ∩ ClinVar pathogenic ∩ L1+AM. The 26-record set has no such row.",
  },
  "in-pocket": { in_pocket: true },
  "l3-drop": { l3_drop: true },
  "am-missing": { am_missing: true },
  "l1-am-both": { am_and_l1: true },
  "no-structure": { no_structure: true },
};

export const GATE_ORDER = ["clinvar", "in_pocket", "l3_drop", "am_and_l1"] as const;
export type GateId = (typeof GATE_ORDER)[number];

export function activeGates(spec: GraphFilters): GateId[] {
  const out: GateId[] = [];
  if (spec.clinvar === "pathogenic") out.push("clinvar");
  if (spec.in_pocket) out.push("in_pocket");
  if (spec.l3_drop) out.push("l3_drop");
  if (spec.am_and_l1) out.push("am_and_l1");
  return out;
}

export function geneScoped(rows: GraphRow[], gene?: string): GraphRow[] {
  const key = (gene || "").trim().toUpperCase();
  if (!key) return rows;
  return rows.filter((row) => row.gene.toUpperCase() === key);
}

export function gatePass(row: GraphRow, gate: GateId): boolean {
  if (gate === "clinvar") return row.pathogenic === true;
  if (gate === "in_pocket") return row.in_pocket === true;
  if (gate === "l3_drop") return (row.l3_n_pos || 0) > 0;
  return row.am != null && row.l1 != null;
}

export function gateMissing(row: GraphRow, gate: GateId): boolean {
  if (gate === "clinvar") return !row.clnsig && row.stars == null;
  if (gate === "in_pocket") return row.in_pocket == null && row.ligand_dist == null;
  if (gate === "l3_drop") return row.l3_n_pos == null && row.l3_n_pairs == null;
  return row.am == null || row.l1 == null;
}

export function filterGraph(rows: GraphRow[], spec: GraphFilters): GraphRow[] {
  const drug = (spec.drug || "").trim().toUpperCase();
  return rows.filter((row) => {
    if (spec.gene && row.gene.toUpperCase() !== spec.gene.toUpperCase()) return false;
    if (spec.in_pocket && row.in_pocket !== true) return false;
    if (spec.l3_drop && !(row.l3_n_pos || 0)) return false;
    if (spec.clinvar === "pathogenic" && !row.pathogenic) return false;
    if (spec.am_missing && row.am != null) return false;
    if (spec.am_and_l1 && (row.am == null || row.l1 == null)) return false;
    if (spec.no_structure && (row.pdb_id || row.af_id)) return false;
    if (drug) {
      const names = (row.l3_compounds || []).flatMap((item) => [item.chembl_id, item.pref_name]);
      if (!names.some((name) => String(name || "").toUpperCase() === drug)) return false;
    }
    return true;
  });
}

export function graphCsv(rows: GraphRow[]): string {
  const head = [
    "query",
    "gene",
    "mutation",
    "clnsig",
    "stars",
    "l1",
    "am",
    "l1_am_delta",
    "in_pocket",
    "ligand_dist",
    "l3_n_pos",
    "pdb_id",
    "href",
  ];
  const lines = [head.join(",")];
  for (const row of rows) {
    const cells = [
      row.query,
      row.gene,
      row.mutation,
      row.clnsig ?? "",
      row.stars ?? "",
      row.l1 ?? "",
      row.am ?? "",
      row.l1_am_delta ?? "",
      row.in_pocket == null ? "" : String(row.in_pocket),
      row.ligand_dist ?? "",
      row.l3_n_pos ?? "",
      row.pdb_id ?? "",
      row.href,
    ];
    lines.push(cells.map((v) => `"${String(v).replaceAll('"', '""')}"`).join(","));
  }
  return lines.join("\n") + "\n";
}
