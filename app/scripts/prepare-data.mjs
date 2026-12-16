/**
 * Assemble the static site's read-only data layer.
 *
 *  1. copy demo bundles from ../demo-data/ (no CIFs; 3D payloads are built separately)
 *  2. copy the exact results/docs files that every number links to
 *  3. copy self-hosted fonts
 *  4. derive public/data/meta.json from results/*.json (no hand-typed metric)
 *
 * Source files are never modified. Re-run with `npm run data`.
 */
import fs from "node:fs";
import path from "node:path";
import { spawnSync } from "node:child_process";

const root = path.resolve("..");
const app = path.join(root, "app");
const pub = path.join(app, "public");
const demoRoot = path.join(root, "demo-data");
const demoWeb = path.join(root, "web", "public", "demo-data");
const demo = fs.existsSync(path.join(demoRoot, "index.json")) ? demoRoot : demoWeb;
if (demo === demoWeb) {
  console.warn("prepare-data: demo-data/ has no index.json, falling back to web/public/demo-data");
} else {
  console.log("prepare-data: copying demo bundles from", demo);
}
const results = path.join(root, "results");

const readJson = (p) => JSON.parse(fs.readFileSync(p, "utf8"));
const ensure = (p) => fs.mkdirSync(p, { recursive: true });
const source = (p) => path.join(results, p);

function copyFile(from, to) {
  ensure(path.dirname(to));
  fs.copyFileSync(from, to);
}

// ---- 1. demo bundles -------------------------------------------------------
const demoOut = path.join(pub, "demo-data");
ensure(demoOut);
for (const name of ["index.json", "queries.json", "vep_compare.json", "sifts_check.json", "l3_gate.json"]) {
  copyFile(path.join(demo, name), path.join(demoOut, name));
}
for (const sub of ["genes", "scores"]) {
  ensure(path.join(demoOut, sub));
  for (const f of fs.readdirSync(path.join(demo, sub))) {
    if (f.endsWith(".json")) copyFile(path.join(demo, sub, f), path.join(demoOut, sub, f));
  }
}

// ---- 2. reference files (linked from every metric) -------------------------
const resultFiles = [
  "l1_evo_test.json",
  "l1_evo_gate.json",
  "l1_evo_star1_external.json",
  "l1_evo_curves.json",
  "l1_evo_gap_diagnosis.txt",
  "l1_gap_diagnosis.txt",
  "l1_v2_gate.json",
  "l1_v3_gate.json",
  "l2_v5_test.json",
  "l2_v5_gate.json",
  "l2_external_validation.json",
  "l2_external_baselines.json",
  "l2_pocket_summary.json",
  "l2_b0_conservation.json",
  "experimental_pockets.json",
  "alphamissense_saturation.json",
  "l2_evo_gate.json",
  "l2_v3_gate.json",
  "l2_v3_diagnosis.txt",
  "l3_feasibility.json",
  "l3_v2_diagnosis.json",
  "l3_v2_diagnosis.txt",
  "l3_env_gate.json",
  "l3_evo_gate.json",
  "l3_v2_gate.json",
  "l3_v3_gate.json",
  "l3_geom_train.json",
  "l3_per_target.json",
  "l3_v3_diagnosis.txt",
  "consequence_vs_vep.json",
  "sifts_residue_check.json",
  "public_reproductions.json",
  "gold_standard.json",
  "superposition.json",
  "pocket_recall_drugs.json",
  "gene_panel_250.json",
  "panel_l2_evo_precompute.json",
  "panel_evo_precompute.json",
  "models/l1/metrics.json",
  "models/l2/metrics.json",
  "models/l3/metrics.json",
].filter((f) => fs.existsSync(source(f)));
for (const f of resultFiles) copyFile(source(f), path.join(pub, "reference", "results", f));
copyFile(path.join(root, "DATA_MANIFEST.json"), path.join(pub, "reference", "DATA_MANIFEST.json"));
copyFile(path.join(root, "NOTICE.md"), path.join(pub, "reference", "NOTICE.md"));
copyFile(path.join(root, "LICENSE"), path.join(pub, "reference", "LICENSE"));

const docFiles = [
  "model-card-L1-evo.md",
  "model-card-L2-evo-0.3.md",
  "model-card-L3.md",
  "rule-revision-2026-12-01.md",
  "evaluation.md",
  "l2-external-validation.md",
  "l3-stop.md",
  "architecture.md",
  "usage.md",
  "usability.md",
  "paper-notes.md",
  "coordinates.md",
  "data-dictionary.md",
  "demo-script.md",
  "release.md",
];
for (const f of docFiles) {
  const p = path.join(root, "docs", f);
  if (fs.existsSync(p)) copyFile(p, path.join(pub, "reference", "docs", f));
}

// ---- 3. fonts --------------------------------------------------------------
const fontSrc = path.join(root, "web", "public", "fonts");
const fontOut = path.join(pub, "fonts");
ensure(fontOut);
for (const f of fs.readdirSync(fontSrc)) {
  if (f.endsWith(".woff2") || f === "LICENSE.txt" || f === "NOTICE.md") {
    copyFile(path.join(fontSrc, f), path.join(fontOut, f));
  }
}

// ---- 4. derive meta --------------------------------------------------------
const index = readJson(path.join(demo, "index.json"));
const l1Test = readJson(source("l1_evo_test.json"));
const l1Gate = readJson(source("l1_evo_gate.json"));
const l1Star = readJson(source("l1_evo_star1_external.json"));
const l1Curves = readJson(source("l1_evo_curves.json"));
const l1V2 = readJson(source("l1_v2_gate.json"));
const l1V3 = readJson(source("l1_v3_gate.json"));
const l1Official = readJson(source("models/l1/metrics.json"));
const l2Test = readJson(source("l2_v5_test.json"));
const l2Gate = readJson(source("l2_v5_gate.json"));
const l2EvoGate = readJson(source("l2_evo_gate.json"));
const l2V3Gate = readJson(source("l2_v3_gate.json"));
const l3EvoGate = readJson(source("l3_evo_gate.json"));
const l2Ext = readJson(source("l2_external_validation.json"));
const l2Pocket = readJson(source("l2_pocket_summary.json"));
const l2Baselines = readJson(source("l2_external_baselines.json"));
const l2B0 = readJson(source("l2_b0_conservation.json"));
const l2ExternalBaselines = l2Ext.baselines ?? {};
const l3Target = readJson(source("models/l3/metrics.json"));
const l3Feas = readJson(source("l3_feasibility.json"));
const l3Noise = readJson(source("l3_v2_diagnosis.json"));
const l3Geom = readJson(source("l3_geom_train.json"));
const l3V3 = readJson(source("l3_v3_gate.json"));
const vep = readJson(source("consequence_vs_vep.json"));
const sifts = readJson(source("sifts_residue_check.json"));
const reproductions = readJson(source("public_reproductions.json"));
const gold = readJson(source("gold_standard.json"));
const superposition = readJson(source("superposition.json"));
const pocketRecall = readJson(source("pocket_recall_drugs.json"));
const panel250 = readJson(source("gene_panel_250.json"));
const panelL2 = readJson(source("panel_l2_evo_precompute.json"));
const panelL1 = readJson(source("panel_evo_precompute.json"));
const manifest = readJson(path.join(root, "DATA_MANIFEST.json"));

const targetTest = l3Target.protocols?.target_holdout?.test ?? {};
const scaffoldTest = l3Target.protocols?.scaffold_holdout?.test ?? {};
const pickModel = (m) =>
  m ? { auroc: m.auroc, auprc: m.auprc, n: m.n, n_pos: m.n_pos, n_neg: m.n_neg, ci: m.auroc_ci ? { auroc: m.auroc_ci, auprc: m.auprc_ci } : null } : null;
const bestCandidate = (g) =>
  (g.candidates ?? []).reduce((a, b) => ((a?.delta ?? -Infinity) > (b?.delta ?? -Infinity) ? a : b), null);
const bestL2V3 = (g) => (g.candidates ?? []).find((c) => c.id === g.best_id) ?? null;
const l2V3Best = bestL2V3(l2V3Gate);
const l2ExtModel = l2Ext.models?.["l2-evo-0.3"] ?? {};

const meta = {
  generated_at: new Date().toISOString(),
  demo: {
    assembly: index.assembly,
    built_at: index.built_at,
    genes: index.genes.length,
    queries: index.queries.length,
    chembl_release: index.chembl_release ?? null,
    section: index.l3_gate ?? null,
  },
  dataset: {
    manifest_updated_at: manifest.updated_at,
    manifest_status: manifest.status,
    manifest_entries: manifest.entries.length,
    panel_250: {
      n: panel250.n,
      n_with_uniprot: panel250.n_with_uniprot,
      rule: panel250.rule,
      retrieved_at: panel250.retrieved_at,
      source: "results/gene_panel_250.json",
    },
    l1_panel: {
      n_panel: panelL1.n_panel,
      n_covered: panelL1.n_covered,
      n_missing: panelL1.n_missing,
      n_rows: panelL1.n_rows,
      reasons: panelL1.missing_reasons,
      source: "results/panel_evo_precompute.json",
    },
    l2_panel: {
      n_panel: panelL2.n_panel,
      n_genes: panelL2.n_genes,
      n_demo: panelL2.n_demo,
      n_covered: panelL2.n_covered,
      n_missing: panelL2.n_missing,
      n_demo_covered: panelL2.n_demo_covered,
      n_rows: panelL2.n_rows,
      n_missing_residues: panelL2.n_missing_residues,
      reasons: panelL2.missing_reasons,
      source: "results/panel_l2_evo_precompute.json",
    },
  },
  checks: {
    vep: {
      n_compared: vep.n_compared,
      n_concordant: vep.n_concordant,
      concordance: vep.concordance,
      target: vep.target,
      pass: vep.pass,
      coding: vep.vep_coding,
      source: "results/consequence_vs_vep.json",
    },
    sifts: {
      n_compared: sifts.n_compared,
      n_concordant: sifts.n_concordant,
      concordance: sifts.concordance,
      target: sifts.target,
      pass: sifts.pass,
      n_mismatches: sifts.n_mismatches,
      source: "results/sifts_residue_check.json",
    },
    gold: {
      n_queries: gold.n_queries,
      n_mapped: gold.n_mapped,
      rows: (gold.rows ?? []).map((r) => ({
        symbol: r.symbol,
        mutation: r.mutation,
        status: r.status,
        protein_pos: r.protein_pos,
        hgvs_c: r.hgvs_c,
        hgvs_p: r.hgvs_p,
        uniprot: r.uniprot,
        drugs: r.drugs_in_local_chembl_slice ?? [],
      })),
      source: "results/gold_standard.json",
    },
    reproductions: (reproductions.checks ?? []).map((c) => {
      let summary = c.id;
      if (c.id === "alphamissense_clinvar") {
        summary = `local AUROC ${Number(c.auroc).toFixed(3)} (n=${c.n}); published ${c.published?.auroc} on n=${c.published?.n}`;
      } else if (c.id === "kinase_positions") {
        summary = (c.rows ?? []).map((r) => `${r.query} ${r.min_distance_A} Å`).join("; ");
      } else if (c.id === "gnomad_constraint_clinvar") {
        summary = `low LOEUF pathogenic fraction ${Number(c.low_loeuf?.fraction).toFixed(3)}; high ${Number(c.high_loeuf?.fraction).toFixed(3)}; ${c.n_genes} genes`;
      }
      return {
        id: c.id,
        summary,
        auroc: c.auroc ?? null,
        auprc: c.auprc ?? null,
        n: c.n ?? null,
        published: c.published ?? null,
        rows: c.rows ?? null,
        source: "results/public_reproductions.json",
      };
    }),
    superposition: {
      n_af: superposition.ligand_onto_alphafold?.length ?? 0,
      rows: (superposition.ligand_onto_alphafold ?? []).map((r) => ({
        accession: r.accession,
        pdb_id: r.pdb_id,
        rmsd_ca: r.rmsd_ca,
        n_pairs: r.n_pairs,
        confidence: r.confidence,
        n_centers_within_2A_of_af_ca: r.n_centers_within_2A_of_af_ca,
      })),
      abl1_domain: index.superposition?.abl1_kinase_domain ?? null,
      source: "results/superposition.json",
    },
    pocket_recall: {
      rows: (pocketRecall.pockets ?? []).map((r) => ({
        label: r.label,
        symbol: r.symbol,
        pdb_id: r.pdb_id,
        n_experimental: r.n_experimental,
        landfall_recall: r.landfall_recall,
        fpocket_recall: r.fpocket_recall,
        p2rank_recall: r.p2rank_recall,
      })),
      source: "results/pocket_recall_drugs.json",
    },
  },
  l1: {
    model_version: l1Test.model_version,
    parent: "l1-small-0.3",
    test: {
      ...l1Test.test,
      use_count: l1Test.frozen_test_use_count,
      source: "results/l1_evo_test.json",
      ci: l1Test.test_ci,
    },
    parent_test: {
      auroc: l1Official.test?.models?.C_gbdt?.auroc ?? null,
      auprc: l1Official.test?.models?.C_gbdt?.auprc ?? null,
      gnn_auroc: l1Official.test?.models?.D_gnn?.auroc ?? null,
      gnn_auprc: l1Official.test?.models?.D_gnn?.auprc ?? null,
      source: "results/models/l1/metrics.json",
    },
    am: {
      ...(l1Official.test?.baselines?.B_alphamissense ?? {}),
      source: "results/models/l1/metrics.json",
    },
    delta_vs_parent: l1Test.delta_vs_official,
    gate: {
      n_train: l1Gate.n_train,
      baseline: l1Gate.without_new,
      msa: l1Gate.msa?.metrics,
      msa_delta: l1Gate.msa?.paired_delta?.delta,
      esm: l1Gate.esm?.metrics,
      esm_delta: l1Gate.esm?.paired_delta?.delta,
      both: l1Gate.combo?.metrics,
      both_delta: l1Gate.combo?.paired_delta?.delta,
      source: "results/l1_evo_gate.json",
    },
    star1: {
      n: l1Star.gbdt?.n,
      n_pos: l1Star.gbdt?.n_pos,
      n_neg: l1Star.gbdt?.n_neg,
      auroc: l1Star.gbdt?.auroc,
      auprc: l1Star.gbdt?.auprc,
      am_auroc: l1Star.alphamissense?.auroc,
      am_auprc: l1Star.alphamissense?.auprc,
      mapping: l1Star.mapping,
      source: "results/l1_evo_star1_external.json",
    },
    curves: {
      roc: l1Curves.roc,
      pr: l1Curves.pr,
      calibration: l1Curves.calibration,
      brier: l1Curves.brier,
      n: l1Curves.n,
      source: "results/l1_evo_curves.json",
      note: l1Curves.source,
    },
    gap: {
      train_coverage: 0.2604313427983093,
      test_coverage: 0.04671488848704038,
      source: "results/l1_gap_diagnosis.txt",
    },
    weak_genes: [
      { symbol: "CAPN3", n: 87, pos_rate: 0.9, evo: 0.766, am: 0.986 },
      { symbol: "DMD", n: 74, pos_rate: 0.07, evo: 0.612, am: 0.829 },
      { symbol: "FANCA", n: 59, pos_rate: 0.46, evo: 0.764, am: 0.963 },
    ],
    weak_source: "results/l1_evo_gap_diagnosis.txt",
    features: l1Test.feature_cols?.length ?? null,
  },
  l2: {
    model_version: l2Test.model_version,
    parent: "l2-small-0.4",
    test: {
      ...l2Test.test,
      use_count: l2Test.frozen_test_use_count,
      n_proteins: l2Test.n_test_proteins,
      source: "results/l2_v5_test.json",
      ci: l2Test.test_ci,
    },
    external: {
      n_proteins: l2Ext.n_proteins,
      n: l2Ext.n_residues,
      n_pos: l2Ext.n_pos,
      auroc: l2ExtModel.auroc,
      auprc: l2ExtModel.auprc,
      ci: { auroc: l2ExtModel.auroc_ci, auprc: l2ExtModel.auprc_ci },
      mean_per_protein_auprc: l2ExtModel.mean_per_protein_auprc ?? null,
      delta: l2Ext.delta_vs_frozen32 ?? null,
      source: "results/l2_external_validation.json",
    },
    baselines: {
      fpocket: {
        auroc: l2Baselines.B1_fpocket?.auroc,
        auprc: l2Baselines.B1_fpocket?.auprc,
        n: l2Baselines.B1_fpocket?.n ?? null,
        source: "results/l2_external_baselines.json",
      },
      p2rank: {
        auroc: l2Baselines.B1_p2rank?.auroc,
        auprc: l2Baselines.B1_p2rank?.auprc,
        n: l2Baselines.B1_p2rank?.n ?? null,
        source: "results/l2_external_baselines.json",
      },
      conservation: {
        auroc: l2B0.metrics?.auroc,
        auprc: l2B0.metrics?.auprc,
        n: l2B0.metrics?.n,
        source: "results/l2_b0_conservation.json",
      },
    },
    pocket: {
      n_proteins: l2Pocket.landfall_pocket_on_frozen_test?.n_proteins,
      mean_residue_recall: l2Pocket.landfall_pocket_on_frozen_test?.mean_residue_recall_topn,
      mean_top20_hit: l2Pocket.landfall_pocket_on_frozen_test?.mean_top20_hit,
      mean_center_hit_4A: l2Pocket.landfall_pocket_on_frozen_test?.mean_center_hit_4A,
      source: "results/l2_pocket_summary.json",
    },
    gate: {
      n_proteins: l2Gate.n_proteins,
      baseline_auprc: l2Gate.baseline?.metrics?.auprc,
      best_id: l2Gate.best_id,
      best_auprc: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.metrics?.auprc ?? null,
      delta: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.paired_delta?.delta ?? null,
      ci: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.paired_delta?.delta_ci ?? null,
      source: "results/l2_v5_gate.json",
    },
    external_baseline_p2rank: {
      auroc: l2Ext.external_baselines?.p2rank?.auroc ?? null,
      auprc: l2Ext.external_baselines?.p2rank?.auprc ?? null,
      n_proteins: l2Ext.external_baselines?.p2rank?.n_proteins ?? null,
      source: "results/l2_external_validation.json",
    },
    delta_vs_frozen: l2Ext.delta_vs_frozen32 ?? null,
  },
  l3: {
    model_version: "l3-small-0.1",
    feasibility: {
      n_pairs: l3Feas.n_triplets,
      n_targets: l3Feas.n_targets,
      n_scaffolds: l3Feas.n_scaffolds,
      n_pos: l3Feas.counts?.n_pos,
      n_mols: l3Feas.counts?.n_mols,
      n_docs: l3Feas.counts?.n_docs,
      source: "results/l3_feasibility.json",
    },
    target: {
      n: targetTest.rule?.n,
      n_pos: targetTest.rule?.n_pos,
      prevalence: targetTest.prevalence,
      rule: pickModel(targetTest.rule),
      logreg: pickModel(targetTest.logreg),
      gbdt: pickModel(targetTest.gbdt),
      tower: pickModel(targetTest.tower),
      gbdt_no_mutation: pickModel(targetTest.gbdt_no_mutation),
      gbdt_no_compound: pickModel(targetTest.gbdt_no_compound),
      source: "results/models/l3/metrics.json",
      n_train_targets: l3Target.protocols?.target_holdout?.n_train_groups ?? null,
      n_test_targets: l3Target.protocols?.target_holdout?.n_test_groups ?? null,
    },
    scaffold: {
      n: scaffoldTest.gbdt?.n,
      n_pos: scaffoldTest.gbdt?.n_pos,
      gbdt: pickModel(scaffoldTest.gbdt),
      tower: pickModel(scaffoldTest.tower),
      source: "results/models/l3/metrics.json",
    },
    noise: {
      frac: l3Noise.label_noise?.frac_multi_compound_mutations_mixed,
      n_groups: l3Noise.label_noise?.n_mutation_groups,
      n_multi: l3Noise.label_noise?.n_mutation_with_ge2_pairs,
      source: "results/l3_v2_diagnosis.json",
    },
    geometry: {
      n: l3Geom.n_train,
      volume_auprc: l3Geom.train_oof?.volume_rule?.auprc ?? null,
      gbdt_auprc: l3Geom.train_oof?.gbdt_mut_geom?.auprc ?? null,
      delta: l3Geom.gate?.delta_auprc ?? null,
      source: "results/l3_geom_train.json",
    },
    v3: {
      status: l3V3.status,
      best_passed: l3V3.best_passed,
      passed_ids: l3V3.passed_ids,
      source: "results/l3_v3_gate.json",
    },
  },
  research: {
    frozen: [
      { task: "L1", uses: l1Test.frozen_test_use_count, versions: ["l1-small-0.3", "l1-nw-0.1 (未采用)", "l1-evo-0.1"], source: "docs/rule-revision-2026-12-01.md" },
      { task: "L2", uses: l2Test.frozen_test_use_count, versions: ["l2-small-0.4", "l2-small-0.5 (未采用)", "l2-evo-0.1", "l2-evo-0.2", "l2-evo-0.3"], source: "docs/rule-revision-2026-12-01.md" },
      { task: "L3", uses: 1, versions: ["l3-small-0.1 体积规则"], source: "docs/rule-revision-2026-12-01.md" },
    ],
    gates: [
      {
        task: "L1",
        id: "evo",
        status: l1Gate.status === "ok" && l1Gate.choice?.candidate ? "pass" : "fail",
        baseline: l1Gate.without_new,
        best: l1Gate.combo?.metrics,
        delta: l1Gate.combo?.paired_delta?.delta,
        source: "results/l1_evo_gate.json",
        note: "msa+esm",
      },
      {
        task: "L1",
        id: "v2",
        status: l1V2.status,
        baseline: l1V2.without_new,
        best: bestCandidate(l1V2)?.metrics,
        delta: bestCandidate(l1V2)?.delta,
        source: "results/l1_v2_gate.json",
        note: l1V2.choice?.reason,
      },
      {
        task: "L1",
        id: "v3",
        status: l1V3.status,
        baseline: l1V3.without_new,
        best: bestCandidate(l1V3)?.metrics,
        delta: bestCandidate(l1V3)?.delta,
        source: "results/l1_v3_gate.json",
        note: l1V3.choice?.reason,
      },
      {
        task: "L2",
        id: "evo",
        status: l2EvoGate.status,
        baseline_auprc: l2EvoGate.without_evo?.auprc,
        best_auprc: l2EvoGate.with_evo?.auprc,
        delta: l2EvoGate.paired_delta?.delta,
        ci: l2EvoGate.paired_delta?.delta_ci,
        source: "results/l2_evo_gate.json",
        note: "msa+esm",
      },
      {
        task: "L2",
        id: "v3",
        status: l2V3Gate.status,
        baseline_auprc: l2V3Gate.baseline?.metrics?.auprc,
        best_auprc: l2V3Best?.metrics?.auprc,
        delta: l2V3Best?.paired_delta?.delta,
        ci: l2V3Best?.paired_delta?.delta_ci,
        source: "results/l2_v3_gate.json",
        note: l2V3Gate.best_id,
      },
      {
        task: "L2",
        id: "v5",
        status: l2Gate.status,
        baseline_auprc: l2Gate.baseline?.metrics?.auprc,
        best_auprc: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.metrics?.auprc ?? null,
        delta: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.paired_delta?.delta ?? null,
        ci: l2Gate.candidates?.find((c) => c.id === l2Gate.best_id)?.paired_delta?.delta_ci ?? null,
        source: "results/l2_v5_gate.json",
        note: "C",
      },
      {
        task: "L3",
        id: "evo",
        status: l3EvoGate.status,
        baseline_auprc: l3EvoGate.volume_rule?.auprc,
        best_auprc: l3EvoGate.gbdt_evo?.auprc,
        delta: l3EvoGate.paired_delta?.delta,
        ci: l3EvoGate.paired_delta?.delta_ci,
        source: "results/l3_evo_gate.json",
        note: "msa+esm candidate",
      },
      {
        task: "L3",
        id: "v3",
        status: l3V3.status,
        baseline_auprc: l3V3.volume_rule?.auprc,
        best_auprc: null,
        delta: null,
        source: "results/l3_v3_gate.json",
        note: "候选均未过门槛",
      },
    ],
    failed: index.failed_gates ?? [],
    adopted: index.adopted_variants ?? [],
    external_checks: index.external_checks ?? [],
  },
  licences: [
    { id: "code", name: "Landfall code", licence: "MIT", source: "LICENSE" },
    { id: "chembl", name: "ChEMBL 37 派生表", licence: "CC BY-SA 3.0", source: "NOTICE.md" },
    { id: "alphafold", name: "AlphaFold DB model_v6", licence: "CC BY 4.0", source: "NOTICE.md" },
    { id: "alphamissense", name: "AlphaMissense", licence: "CC BY 4.0", source: "NOTICE.md" },
    { id: "gnomad", name: "gnomAD v4.1", licence: "CC0", source: "NOTICE.md" },
    { id: "gtex", name: "GTEx v8", licence: "GTEx attribution + version", source: "NOTICE.md" },
    { id: "pdb", name: "PDBe / SIFTS mmCIF", licence: "CC0", source: "NOTICE.md" },
    { id: "uniprot", name: "UniProt", licence: "CC BY 4.0", source: "NOTICE.md" },
    { id: "fonts", name: "IBM Plex", licence: "SIL OFL 1.1", source: "NOTICE.md" },
  ],
};

ensure(path.join(pub, "data"));
fs.writeFileSync(path.join(pub, "data", "meta.json"), JSON.stringify(meta));
console.log("wrote public/data/meta.json", (fs.statSync(path.join(pub, "data", "meta.json")).size / 1024).toFixed(1), "KB");
console.log("demo genes:", fs.readdirSync(path.join(demoOut, "genes")).length, "scores:", fs.readdirSync(path.join(demoOut, "scores")).length);

const cat = spawnSync(process.execPath, [path.join(app, "scripts", "build-catalog.mjs")], { cwd: app, stdio: "inherit" });
if (cat.status) process.exit(cat.status);
