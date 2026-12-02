import { cleanup, fireEvent, render, screen, within } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it } from "vitest";
import { App } from "../App";
import { DEFAULT_LAYOUT, useWorkspace } from "../store/workspace";
import type { DemoBundle } from "./types";

const AA = "ACDEFGHIKLMNPQRSTVWY";
const satScores = Array.from({ length: 6 }, () => AA.split("").map(() => null as number | null));
const satClasses = Array.from({ length: 6 }, () => AA.split("").map(() => null as string | null));
satScores[1][AA.indexOf("E")] = 0.93;
satClasses[1][AA.indexOf("E")] = "pathogenic";

const fixture: DemoBundle = {
  index: { assembly: "GRCh38", built_at: "test", genes: ["TEST"], queries: ["TEST V2E"] },
  queries: [
    {
      query: "TEST V2E",
      status: "resolved",
      gene: "TEST",
      active_transcript_id: "ENST_TEST_P",
      coord_lock: {
        genome: "chr1:114 T>A",
        cdna: "ENST_TEST_P:c.5T>A",
        uniprot: "TEST p.V2E",
        structure: "pending SIFTS",
      },
      consequences: [
        {
          transcript_id: "ENST_TEST_P",
          is_mane: true,
          hgvs_c: "ENST_TEST_P:c.5T>A",
          hgvs_p: "p.Val2Glu",
          so_term: "missense_variant",
          codon_ref: "GTG",
          codon_alt: "GAG",
          aa_ref: "V",
          aa_alt: "E",
          protein_pos: 2,
          in_cds: true,
          chrom: "1",
          pos: 114,
          ref: "T",
          alt: "A",
        },
        {
          transcript_id: "ENST_TEST_ALT",
          is_mane: false,
          hgvs_c: null,
          hgvs_p: null,
          so_term: "reference_mismatch",
          codon_ref: null,
          codon_alt: null,
          aa_ref: "A",
          aa_alt: "E",
          protein_pos: 2,
          in_cds: true,
          chrom: "1",
          pos: 0,
          ref: "N",
          alt: "N",
          note: "isoform has A at 2",
        },
      ],
      clinvar_at_site: [{ clinvar_id: "TEST", clnsig: "not_provided", stars: 0, pos: 114, ref: "T", alt: "A" }],
    },
  ],
  genes: {
    TEST: {
      symbol: "TEST",
      assembly: "GRCh38",
      retrieved_at: "test",
      gene: { id: "ENSG_TEST", chrom: "1", start: 100, end: 130, strand: 1 },
      uniprot: {
        accession: "TEST",
        length: 6,
        features: [{ type: "Domain", begin: 1, end: 6, description: "synthetic" }],
      },
      transcripts: [
        {
          transcript_id: "ENST_TEST_P",
          protein_id: "ENSP_TEST",
          is_mane_select: true,
          matches_uniprot_sequence: true,
          chrom: "1",
          strand: 1,
          cds_length: 21,
          protein_length: 6,
          exons: [{ chrom: "1", start: 100, end: 130, strand: 1, cds_start: 110, cds_end: 130 }],
          cds: "ATGGTGTTTAAACCCGGGTAA",
          protein: "MVFKPG*",
        },
        {
          transcript_id: "ENST_TEST_ALT",
          protein_id: "ENSP_TEST_ALT",
          is_mane_select: false,
          matches_uniprot_sequence: false,
          chrom: "1",
          strand: 1,
          cds_length: 21,
          protein_length: 6,
          exons: [{ chrom: "1", start: 100, end: 130, strand: 1, cds_start: 110, cds_end: 130 }],
          cds: "ATGGCTTTTAAACCCGGGTAA",
          protein: "MAFKPG*",
        },
      ],
      clinvar: { n_records_in_geneinfo: 1, n_snv_mapped_to_active_isoform: 1, lollipops: [{ protein_pos: 2 }] },
      alphamissense: {
        source: "AlphaMissense_hg38.tsv.gz",
        n_positions: 1,
        strip: [{ protein_pos: 2, am_pathogenicity: 0.93, am_class: "likely_pathogenic" }],
        at_query: { found: true, am_pathogenicity: 0.93, am_class: "likely_pathogenic" },
        saturation: {
          amino_acids: AA,
          length: 6,
          wt: "MVFKPG",
          scores: satScores,
          classes: satClasses,
        },
      },
      gnomad: {
        dataset: "gnomad_r4",
        constraint: { found: true, oe_lof_upper: 0.2, pLI: 0.99 },
        strip: { n_on_strip: 1, sites: [{ protein_pos: 2, variant_id: "1-114-T-A", af: 0.01, nhomalt: 0 }] },
      },
      gtex: {
        name: "ENSG_TEST",
        description: "TEST",
        tissues: [{ tissue: "synthetic", median_tpm: 1 }],
        isoforms: {
          source: "synthetic",
          release: "v8",
          transcripts: [
            {
              transcript_id: "ENST_TEST_P",
              found: true,
              tissues: [{ tissue: "isoform-lung", median_tpm: 8 }],
            },
            {
              transcript_id: "ENST_TEST_ALT",
              found: true,
              tissues: [{ tissue: "isoform-brain", median_tpm: 2 }],
            },
          ],
        },
      },
      active_transcript_id: "ENST_TEST_P",
    },
  },
};

describe("M1 coordinate linkage", () => {
  beforeEach(() => {
    localStorage.clear();
    window.location.hash = "";
    useWorkspace.setState({
      lang: "zh",
      theme: "dark",
      page: "investigate",
      layout: { ...DEFAULT_LAYOUT },
      query: "",
      paletteOpen: false,
      aboutOpen: false,
      pinned: [],
      candidates: [],
      evidenceTab: "clinvar",
      drawerTab: "log",
      demo: null,
      activeQuery: null,
      selectedIsoform: null,
      reducedMotion: false,
      settingsOpen: false,
      timeline: [],
      focusPos: null,
      poseNote: null,
    });
  });

  afterEach(() => {
    cleanup();
  });

  it("locks coordinates when a resolved query is pinned and updates on isoform switch", () => {
    // Wall-clock isoform budget (≤300ms) is measured in docs/ui-checkpoints/perf-m2.md; jsdom only checks DOM linkage.
    useWorkspace.getState().setDemo(fixture);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    expect(screen.getByTestId("coord-genome")).toHaveTextContent("chr1:114 T>A");
    expect(screen.getByTestId("coord-cdna")).toHaveTextContent("ENST_TEST_P:c.5T>A");
    expect(screen.getByTestId("view-track")).toHaveTextContent("ENST_TEST_P");
    fireEvent.click(screen.getByRole("button", { name: "ENST_TEST_ALT" }));
    expect(screen.getByTestId("view-track")).toHaveTextContent("ENST_TEST_ALT");
    expect(screen.getByTestId("coord-genome").textContent).not.toContain("chr1:114");
  });

  it("lists experimental ligand names on the structure page", () => {
    const demo: DemoBundle = {
      ...fixture,
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          structure: {
            experimental: {
              pdb_id: "1uwh",
              pockets: {
                n_ligand_groups: 1,
                pockets: [
                  {
                    source: "experimental",
                    comp_id: "BAX",
                    name: "BAY43-9006",
                    kind: "ligand",
                    n_residues: 12,
                    n_ligand_atoms: 40,
                    mutation: { uniprot_pos: 2, in_pocket: true, min_dist_to_ligand: 1.2 },
                  },
                ],
              },
            },
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "结构" }));
    const structurePage = screen.getByTestId("structure-page");
    expect(structurePage).toHaveTextContent("BAX");
    expect(structurePage).toHaveTextContent("BAY43-9006");
    expect(screen.getByTestId("view-track")).toBeInTheDocument();
    fireEvent.click(within(structurePage).getByRole("button", { name: "fpocket" }));
    expect(structurePage).toHaveTextContent("fpocket / P2Rank 尚未计算");
    fireEvent.click(within(structurePage).getByRole("button", { name: "Landfall 模型" }));
    expect(structurePage).toHaveTextContent("L2 口袋模型还没训练");
  });

  it("shows Landfall L2 pockets from the trained artifact, not a placeholder", () => {
    const demo: DemoBundle = {
      ...fixture,
      index: { ...fixture.index, l1: { gbdt_auroc: 0.812, gbdt_auprc: 0.77, gnn_auroc: 0.74, model_version: "l1-small-0.1" } },
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          models: { l1: { status: "ok", model_version: "l1-small-0.1", at_query: { p_gbdt: 0.91, origin: "test" } } },
          structure: {
            predicted: {
              landfall: {
                status: "ok",
                n_pockets: 1,
                model_version: "l2-small-0.1",
                pockets: [{ source: "landfall", id: "landfall_1", comp_id: "LIG", score: 0.62, n_residues: 4, residues: [{ uniprot_pos: 2 }] }],
              },
            },
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "结构" }));
    fireEvent.click(within(screen.getByTestId("structure-page")).getByRole("button", { name: "Landfall 模型" }));
    expect(screen.getByTestId("structure-page")).toHaveTextContent("landfall_1");
    fireEvent.click(screen.getByRole("button", { name: "模型" }));
    expect(screen.getByTestId("models-page")).toHaveTextContent("0.812");
  });

  it("lists ChEMBL activities on the chemistry page", () => {
    const demo: DemoBundle = {
      ...fixture,
      index: { ...fixture.index, l3_gate: { n_triplets: 47716, result: "pass" } },
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          chembl: {
            release: "ChEMBL_37",
            primary: { chembl_id: "CHEMBL5145", pref_name: "B-raf", target_type: "SINGLE PROTEIN" },
            mutation: "V2E",
            activities: [
              {
                chembl_id: "CHEMBL1",
                pref_name: "TESTDRUG",
                pchembl: 8,
                standard_type: "IC50",
                assay_chembl_id: "CHEMBLASSWT",
                mutation: null,
              },
            ],
            pairs: [
              {
                chembl_id: "CHEMBL1",
                pref_name: "TESTDRUG",
                standard_type: "IC50",
                wt_pchembl: 8,
                mut_pchembl: 6,
                delta_pchembl: 2,
                mutation: "V2E",
              },
            ],
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "化合物" }));
    expect(screen.getByTestId("chemistry-page")).toHaveTextContent("CHEMBL1");
    expect(screen.getByTestId("chemistry-page")).toHaveTextContent("TESTDRUG");
  });

  it("marks ChEMBL experimental pairs separately from L3 predictions", () => {
    const demo: DemoBundle = {
      ...fixture,
      index: {
        ...fixture.index,
        l3: { model_version: "l3-small-0.1", target_rule_auroc: 0.718, target_gbdt_auroc: 0.504, scaffold_gbdt_auroc: 0.806 },
        l3_examples: [
          {
            symbol: "EGFR",
            mutation: "T790M",
            split: "train",
            n_pairs_all: 183,
            n_pos_all: 37,
            impacts: [
              {
                chembl_id: "CHEMBL939",
                pref_name: "GEFITINIB",
                standard_type: "IC50",
                wt_pchembl: 8,
                mut_pchembl: 6,
                delta_pchembl: 2,
                y: 1,
                source: "experiment",
              },
            ],
          },
        ],
      },
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          models: { l3: { status: "ok", predictor: "gbdt", n_experiment: 1, mutations: ["V2E"] } },
          chembl: {
            release: "ChEMBL_37",
            impacts: [
              {
                chembl_id: "CHEMBL1",
                pref_name: "TESTDRUG",
                mutation: "V2E",
                standard_type: "IC50",
                wt_pchembl: 8,
                mut_pchembl: 6,
                delta_pchembl: 2,
                y: 1,
                source: "experiment",
              },
              {
                chembl_id: "CHEMBL2",
                pref_name: "ONLYPRED",
                mutation: "V2E",
                standard_type: "IC50",
                source: "prediction",
                abs_delta_volume: 40.5,
              },
            ],
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "化合物" }));
    expect(screen.getByTestId("chemistry-page")).toHaveTextContent("实验配对");
    expect(screen.getByTestId("chemistry-page")).toHaveTextContent("无实验配对");
    expect(screen.getByTestId("chemistry-page")).toHaveTextContent("ONLYPRED");
    fireEvent.click(screen.getByTestId("chem-row-0"));
    expect(screen.getByTestId("chem-row-detail")).toHaveTextContent("实验");
    fireEvent.click(screen.getByRole("button", { name: "模型" }));
    expect(screen.getByTestId("models-page")).toHaveTextContent("T790M");
    expect(screen.getByTestId("models-page")).toHaveTextContent("GEFITINIB");
    expect(screen.getByTestId("models-page")).toHaveTextContent("0.718");
  });

  it("shows P2Rank on the models page and a predicted-binding badge", () => {
    const demo: DemoBundle = {
      ...fixture,
      index: {
        ...fixture.index,
        l2: { gbdt_auroc: 0.7, p2rank_auroc: 0.638, fpocket_auroc: 0.747, mean_pocket_recall: 0.091 },
      },
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          models: {
            l1: {
              status: "ok",
              at_query: {
                p_gbdt: 0.4,
                p_gnn: 0.5,
                predicted_binding: true,
                experimental_binding: false,
                uniprot_domain: { description: "Protein kinase" },
                neighbors_10A: [1, 2, 3],
              },
            },
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "模型" }));
    expect(screen.getByTestId("models-page")).toHaveTextContent("0.638");
    expect(screen.getByTestId("models-page")).toHaveTextContent("0.747");
    fireEvent.click(screen.getByRole("button", { name: "结构" }));
    expect(screen.getByTestId("binding-badge")).toHaveTextContent("预测结合区");
    fireEvent.click(screen.getByRole("button", { name: "调查" }));
    fireEvent.click(screen.getByRole("tab", { name: "评估" }));
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("GBDT 0.400");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("GNN 0.500");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("预测结合区");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("Protein kinase");
  });

  it("shows gnomAD AF, compares two pins, and offers session export", () => {
    const demo: DemoBundle = {
      ...fixture,
      queries: [
        {
          ...fixture.queries[0],
          alphamissense_at_site: {
            found: true,
            protein_variant: "V2E",
            am_pathogenicity: 0.93,
            am_class: "likely_pathogenic",
          },
          gnomad_at_site: {
            variant_id: "1-114-T-A",
            dataset: "gnomad_r4",
            found: true,
            chosen: "exome",
            exome: {
              ac: 2,
              an: 100,
              af: 0.02,
              filters: [],
              populations: [
                { id: "nfe", ac: 2, an: 50, af: 0.04 },
                { id: "afr", ac: 0, an: 50, af: 0 },
              ],
            },
          },
        },
      ],
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().pinQuery("TEST V2E");
    useWorkspace.getState().pinQuery("BRAF V600E");
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setEvidenceTab("gnomad");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("0.0200");
    expect(screen.getByTestId("gnomad-ancestry")).toHaveTextContent("NFE");
    fireEvent.click(screen.getByRole("tab", { name: "GTEx" }));
    expect(screen.getByTestId("gtex-heatmap")).toHaveTextContent("isoform-lung");
    fireEvent.click(screen.getByRole("button", { name: "对照" }));
    expect(screen.getByTestId("compare-table")).toHaveTextContent("TEST V2E");
    expect(screen.getByTestId("compare-table")).toHaveTextContent("BRAF V600E");
    fireEvent.click(screen.getByRole("button", { name: "导出" }));
    expect(screen.getByTestId("export-json")).toBeInTheDocument();
  });

  it("overlays gnomAD protein dots from the gene-window slice", () => {
    useWorkspace.getState().setDemo(fixture);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    expect(screen.getByTestId("gnomad-dots")).toBeInTheDocument();
    expect(screen.getByTestId("view-protein")).toHaveTextContent("gnomAD");
    expect(screen.getByTestId("am-strip")).toBeInTheDocument();
  });

  it("shows AlphaMissense score from the hg38 slice, not a placeholder", () => {
    const demo: DemoBundle = {
      ...fixture,
      queries: [
        {
          ...fixture.queries[0],
          alphamissense_at_site: {
            found: true,
            protein_variant: "V2E",
            am_pathogenicity: 0.93,
            am_class: "likely_pathogenic",
          },
        },
      ],
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setEvidenceTab("am");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("0.930");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("likely_pathogenic");
  });

  it("switches the GTEx heatmap when another isoform is picked", () => {
    useWorkspace.getState().setDemo(fixture);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setEvidenceTab("gtex");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    expect(screen.getByTestId("gtex-heatmap")).toHaveTextContent("isoform-lung");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("isoform-lung");
    fireEvent.click(screen.getByTestId("gtex-iso-ENST_TEST_ALT"));
    expect(screen.getByTestId("gtex-heatmap")).toHaveTextContent("isoform-brain");
  });

  it("shows VEP concordance from the evaluation file, not a placeholder", () => {
    const demo: DemoBundle = {
      ...fixture,
      index: {
        ...fixture.index,
        vep_compare: {
          n_compared: 2000,
          n_concordant: 1992,
          concordance: 0.996,
          target: 0.995,
          pass: true,
          vep_coding: { n_compared: 1800, n_concordant: 1800, concordance: 1, target: 0.995, pass: true },
        },
        sifts_check: { n_compared: 1000, n_concordant: 995, concordance: 0.995, target: 0.99, pass: true },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setEvidenceTab("eval");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("99.60%");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("1992/2000");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("100.00%");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("1800/1800");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("99.50%");
    expect(screen.getByTestId("right-evidence")).toHaveTextContent("995/1000");
    fireEvent.click(screen.getByRole("button", { name: "模型" }));
    expect(screen.getByTestId("models-page")).toHaveTextContent("99.60%");
    expect(screen.getByTestId("models-page")).toHaveTextContent("100.00%");
    expect(screen.getByTestId("models-page")).toHaveTextContent("1800/1800");
    expect(screen.getByTestId("models-page")).toHaveTextContent("995/1000");
  });

  it("turns a saturation cell into a candidate mutation", () => {
    useWorkspace.getState().setDemo(fixture);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setEvidenceTab("am");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    fireEvent.click(screen.getByTestId("am-cell-V2E"));
    expect(screen.getByTestId("candidate-list")).toHaveTextContent("TEST V2E");
  });

  it("picks a protein-strip residue and can mint a candidate from the 3D control", () => {
    useWorkspace.getState().setDemo(fixture);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    fireEvent.click(screen.getByTestId("protein-svg"));
    expect(screen.getByTestId("protein-needle")).toBeInTheDocument();
    fireEvent.click(screen.getByTestId("mol-pick-residue"));
    expect(screen.getByTestId("candidate-list")).toHaveTextContent("TEST V2E");
  });

  it("states that a compound has no PDB pose instead of inventing one", () => {
    const demo: DemoBundle = {
      ...fixture,
      genes: {
        TEST: {
          ...fixture.genes.TEST,
          chembl: {
            release: "ChEMBL_37",
            activities: [
              {
                chembl_id: "CHEMBL1",
                pref_name: "NOPOSE",
                pchembl: 8,
                standard_type: "IC50",
                assay_chembl_id: "A",
                mutation: null,
              },
            ],
          },
        },
      },
    };
    useWorkspace.getState().setDemo(demo);
    useWorkspace.getState().setActiveQuery("TEST V2E");
    useWorkspace.getState().setPage("investigate");
    render(<App />);
    fireEvent.click(screen.getByTestId("chem-row-0"));
    expect(screen.getByTestId("chem-row-detail")).toHaveTextContent("没有 PDB 姿势");
  });
});
