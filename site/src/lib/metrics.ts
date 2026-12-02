import type { DemoIndex } from "./types";

export type MetricCard = {
  id: string;
  labelZh: string;
  labelEn: string;
  value: string | null;
  file: string;
  href: string;
};

function num(value: number | null | undefined, digits = 3): string | null {
  if (value == null || Number.isNaN(value)) return null;
  return value.toFixed(digits);
}

function pct(value: number | null | undefined): string | null {
  if (value == null || Number.isNaN(value)) return null;
  return `${(value * 100).toFixed(2)}%`;
}

export function homeMetrics(index: DemoIndex | null): MetricCard[] {
  const vep = index?.vep_compare;
  const sifts = index?.sifts_check;
  const gold = index?.gold_standard;
  const l2 = index?.l2_evo;
  const l3 = index?.l3;
  const superp = index?.superposition;
  const adoptedL1 = index?.adopted_variants?.find((row) => row.task === "L1-evo");
  const pubs = index?.public_reproductions ?? [];
  const pocket = index?.pocket_recall_drugs;
  return [
    {
      id: "vep",
      labelZh: "后果 vs VEP",
      labelEn: "Consequence vs VEP",
      value:
        vep?.concordance != null && vep.n_concordant != null && vep.n_compared != null
          ? `${pct(vep.concordance)} · ${vep.n_concordant}/${vep.n_compared}`
          : null,
      file: "demo-data/index.json → vep_compare",
      href: "/models",
    },
    {
      id: "sifts",
      labelZh: "SIFTS 残基",
      labelEn: "SIFTS residues",
      value:
        sifts?.concordance != null && sifts.n_concordant != null && sifts.n_compared != null
          ? `${pct(sifts.concordance)} · ${sifts.n_concordant}/${sifts.n_compared}`
          : null,
      file: "demo-data/index.json → sifts_check",
      href: "/process",
    },
    {
      id: "panel",
      labelZh: "250 基因面板",
      labelEn: "250-gene panel",
      value: null,
      file: "results/gene_panel_250.json",
      href: "/about",
    },
    {
      id: "gold",
      labelZh: "金标准核对",
      labelEn: "Gold standard",
      value: gold?.n_mapped != null && gold.n_queries != null ? `${gold.n_mapped}/${gold.n_queries}` : null,
      file: "demo-data/index.json → gold_standard",
      href: "/about",
    },
    {
      id: "am",
      labelZh: "公开核对 · AM",
      labelEn: "Public check · AM",
      value: pubs.find((p) => p.id === "alphamissense_clinvar")?.summary ?? null,
      file: "demo-data/index.json → public_reproductions",
      href: "/process",
    },
    {
      id: "kinase",
      labelZh: "公开核对 · 激酶距离",
      labelEn: "Public check · kinase",
      value: pubs.find((p) => p.id === "kinase_positions")?.summary ?? null,
      file: "demo-data/index.json → public_reproductions",
      href: "/process",
    },
    {
      id: "gnomad",
      labelZh: "公开核对 · 约束",
      labelEn: "Public check · constraint",
      value: pubs.find((p) => p.id === "gnomad_constraint_clinvar")?.summary ?? null,
      file: "demo-data/index.json → public_reproductions",
      href: "/process",
    },
    {
      id: "l1",
      labelZh: "L1 产品 l1-evo-0.1",
      labelEn: "L1 product l1-evo-0.1",
      value: adoptedL1?.summary ?? null,
      file: "demo-data/index.json → adopted_variants",
      href: "/models",
    },
    {
      id: "l2",
      labelZh: "L2 产品 l2-evo-0.3",
      labelEn: "L2 product l2-evo-0.3",
      value: l2?.auroc != null && l2.auprc != null ? `AUROC ${num(l2.auroc)} · AUPRC ${num(l2.auprc)}` : null,
      file: "demo-data/index.json → l2_evo",
      href: "/models",
    },
    {
      id: "l3",
      labelZh: "L3 体积规则",
      labelEn: "L3 volume rule",
      value:
        l3?.target_rule_auroc != null
          ? `AUROC ${num(l3.target_rule_auroc)} · AUPRC ${num(l3.target_rule_auprc)}`
          : index?.l3_gate?.result ?? null,
      file: "demo-data/index.json → l3",
      href: "/models",
    },
    {
      id: "super",
      labelZh: "配体叠合",
      labelEn: "Superposition",
      value: superp?.experimental_rmsd_mean != null ? `Cα RMSD ${num(superp.experimental_rmsd_mean, 2)} Å` : null,
      file: "demo-data/index.json → superposition",
      href: "/process",
    },
    {
      id: "pocket",
      labelZh: "口袋召回",
      labelEn: "Pocket recall",
      value: pocket?.length ? `${pocket.length} drug pockets` : null,
      file: "demo-data/index.json → pocket_recall_drugs",
      href: "/process",
    },
  ];
}
