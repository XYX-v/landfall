import { describe, expect, test } from "vitest";
import { activeGates, filterGraph, gatePass, geneScoped, GRAPH_PRESETS, type GraphRow } from "./graph";

const rows: GraphRow[] = [
  {
    query: "EGFR L858R",
    gene: "EGFR",
    mutation: "L858R",
    href: "#/v/EGFR/L858R",
    clnsig: "drug_response",
    pathogenic: false,
    l1: 0.966506,
    am: 0.9968,
    in_pocket: false,
    ligand_dist: 11.62,
    l3_n_pos: null,
  },
  {
    query: "EGFR T790M",
    gene: "EGFR",
    mutation: "T790M",
    href: "#/v/EGFR/T790M",
    clnsig: "drug_response",
    pathogenic: false,
    l1: 0.949277,
    am: null,
    in_pocket: null,
    ligand_dist: null,
    l3_n_pos: 37,
  },
  {
    query: "TP53 R175H",
    gene: "TP53",
    mutation: "R175H",
    href: "#/v/TP53/R175H",
    clnsig: "Pathogenic",
    pathogenic: true,
    l1: 0.954771,
    am: null,
    in_pocket: true,
    ligand_dist: 4.931,
    l3_n_pos: null,
  },
  {
    query: "ABL1 T315I",
    gene: "ABL1",
    mutation: "T315I",
    href: "#/v/ABL1/T315I",
    pathogenic: true,
    l1: 0.948356,
    am: null,
    in_pocket: null,
    l3_n_pos: 135,
    l3_compounds: [{ chembl_id: "CHEMBL5416410", pref_name: "DASATINIB", delta_pchembl: 3.215 }],
  },
];

describe("filterGraph", () => {
  test("EGFR intersect is empty on this fixture", () => {
    expect(filterGraph(rows, GRAPH_PRESETS["egfr-intersect"])).toEqual([]);
  });

  test("in-pocket lists recorded true sites only", () => {
    expect(filterGraph(rows, { in_pocket: true }).map((r) => r.query)).toEqual(["TP53 R175H"]);
  });

  test("DASATINIB reverse lookup", () => {
    expect(filterGraph(rows, { drug: "DASATINIB" }).map((r) => r.query)).toEqual(["ABL1 T315I"]);
  });

  test("EGFR gate matrix keeps the three rows and none pass all gates", () => {
    const egfr = geneScoped(rows, "EGFR");
    expect(egfr.map((r) => r.query)).toEqual(["EGFR L858R", "EGFR T790M"]);
    const gates = activeGates(GRAPH_PRESETS["egfr-intersect"]);
    expect(gates).toEqual(["clinvar", "in_pocket", "l3_drop", "am_and_l1"]);
    expect(egfr.every((row) => gates.every((g) => gatePass(row, g)))).toBe(false);
    expect(gatePass(egfr[0], "am_and_l1")).toBe(true);
    expect(gatePass(egfr[0], "in_pocket")).toBe(false);
    expect(gatePass(egfr[0], "clinvar")).toBe(false);
    expect(gatePass(egfr[1], "l3_drop")).toBe(true);
    expect(gatePass(egfr[1], "am_and_l1")).toBe(false);
  });

  test("AM missing is null, not zero", () => {
    const missing = filterGraph(rows, { am_missing: true });
    expect(missing.every((r) => r.am == null)).toBe(true);
    expect(missing.map((r) => r.query)).toEqual(["EGFR T790M", "TP53 R175H", "ABL1 T315I"]);
  });
});
