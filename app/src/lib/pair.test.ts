import { describe, expect, test } from "vitest";
import { buildPair, collapseImpacts, inPairScope, pairHref, pairPack } from "./pair";
import type { ChemblImpact, DemoIndex, GeneBundle } from "./types";

const impact: ChemblImpact = {
  chembl_id: "CHEMBL2348989",
  mutation: "V600E",
  standard_type: "IC50",
  wt_pchembl: 7.37,
  mut_pchembl: 5.42,
  delta_pchembl: 1.95,
  y: 1,
  abs_delta_volume: 1.6,
  p_gbdt: null,
  source: "experiment",
  split: "test",
  predictor: "volume",
};

describe("pair helpers", () => {
  test("scope is five cases, not 26", () => {
    expect(inPairScope("BRAF", "V600E")?.source).toBe("bundle");
    expect(inPairScope("EGFR", "T790M")?.source).toBe("l3_examples");
    expect(inPairScope("TP53", "R175H")).toBeNull();
    expect(pairHref("BRAF", "V600E", "CHEMBL2348989")).toBe("#/pair/BRAF/V600E/CHEMBL2348989");
  });

  test("CHEMBL2348989 keeps y=1, volume, null GBDT, and pair method is not same-document", () => {
    const gene = {
      symbol: "BRAF",
      chembl: {
        mutation: "V600E",
        method: "human SINGLE PROTEIN target preferred",
        pairs: [
          {
            chembl_id: "CHEMBL2348989",
            standard_type: "IC50",
            standard_units: "nM",
            wt_pchembl: 7.37,
            mut_pchembl: 5.42,
            delta_pchembl: 1.95,
            mutation: "V600E",
            method: "max pChEMBL per molregno + standard_type + units; WT assay has no variant_id",
          },
        ],
        impacts: [impact],
      },
    } as unknown as GeneBundle;
    const pack = pairPack(gene, null, "BRAF", "V600E");
    expect(pack).toBeTruthy();
    const row = buildPair(pack!, "CHEMBL2348989");
    expect(row?.impacts[0].y).toBe(1);
    expect(row?.impacts[0].p_gbdt).toBeNull();
    expect(row?.impacts[0].predictor).toBe("volume");
    expect(row?.impacts[0].split).toBe("test");
    expect(row?.pairMethod).toMatch(/max pChEMBL/);
  });

  test("duplicate LY-3009120 prediction rows collapse to n_assays 2", () => {
    const rows: ChemblImpact[] = [
      { chembl_id: "CHEMBL3577124", pref_name: "LY-3009120", source: "prediction", mutation: "V600E", standard_type: "Ki" },
      { chembl_id: "CHEMBL3577124", pref_name: "LY-3009120", source: "prediction", mutation: "V600E", standard_type: "Ki" },
    ];
    const collapsed = collapseImpacts(rows);
    expect(collapsed).toHaveLength(1);
    expect(collapsed[0].n_assays).toBe(2);
  });

  test("T790M comes from l3_examples, not the L858R bundle", () => {
    const gene = { symbol: "EGFR", chembl: { mutation: "L858R", pairs: [], impacts: [] } } as unknown as GeneBundle;
    const index = {
      l3_examples: [{ symbol: "EGFR", mutation: "T790M", split: "train", n_pairs_all: 183, n_pos_all: 37, impacts: [{ chembl_id: "CHEMBL939", source: "experiment", y: 1 }] }],
    } as unknown as DemoIndex;
    expect(pairPack(gene, index, "EGFR", "T790M")?.dataField).toBe("l3_examples[].impacts");
    expect(pairPack(gene, index, "EGFR", "L858R")?.dataSource).toContain("EGFR.json");

    const mixed = {
      symbol: "EGFR",
      chembl: {
        mutation: "L858R",
        pairs: [],
        impacts: [
          { chembl_id: "CHEMBL_L858R", mutation: "L858R", source: "experiment", y: 1 },
          { chembl_id: "CHEMBL_T790M", mutation: "T790M", source: "experiment", y: 1 },
        ],
      },
    } as unknown as GeneBundle;
    const l858r = pairPack(mixed, index, "EGFR", "L858R");
    expect(l858r?.impacts.map((i) => i.mutation)).toEqual(["L858R"]);
    expect(l858r?.nPosAll).toBe(1);
  });
});
