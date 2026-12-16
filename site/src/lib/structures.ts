export type HeroProtein = {
  gene: "BRAF" | "EGFR" | "ABL1";
  variant: string;
  query: string;
  uniprot: string;
  file: string;
  pos: number;
  label: string;
  modelId: string;
};

export const HERO_PROTEINS: HeroProtein[] = [
  {
    gene: "BRAF",
    variant: "V600E",
    query: "BRAF V600E",
    uniprot: "P15056",
    file: "structures/AF-P15056-F1-model_v6.cif",
    pos: 600,
    label: "V600E",
    modelId: "AF-P15056-F1",
  },
  {
    gene: "EGFR",
    variant: "T790M",
    query: "EGFR T790M",
    uniprot: "P00533",
    file: "structures/AF-P00533-F1-model_v6.cif",
    pos: 790,
    label: "T790M",
    modelId: "AF-P00533-F1",
  },
  {
    gene: "ABL1",
    variant: "T315I",
    query: "ABL1 T315I",
    uniprot: "P00519",
    file: "structures/AF-P00519-F1-model_v6.cif",
    pos: 315,
    label: "T315I",
    modelId: "AF-P00519-F1",
  },
];

export function heroByQuery(query: string): HeroProtein | undefined {
  const want = query.trim().toUpperCase();
  return HERO_PROTEINS.find((p) => p.query.toUpperCase() === want || `${p.gene} ${p.variant}`.toUpperCase() === want);
}

export function heroByGene(gene: string): HeroProtein | undefined {
  return HERO_PROTEINS.find((p) => p.gene.toUpperCase() === gene.trim().toUpperCase());
}

export const PANEL_CANDIDATE_PATHS = ["demo-data/gene_panel_250.json", "demo-data/panel_250.json"];
