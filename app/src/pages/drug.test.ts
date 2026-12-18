import { describe, expect, test } from "vitest";
import { drugHits, uniqueDrugs } from "./Drug";
import type { DemoIndex } from "../lib/types";

const index = {
  l3_examples: [
    {
      symbol: "ABL1",
      mutation: "T315I",
      impacts: [
        { pref_name: "DASATINIB", chembl_id: "CHEMBL1421", delta_pchembl: 3.215, y: 1 },
        { pref_name: "IMATINIB", chembl_id: "CHEMBL941", delta_pchembl: 2.1, y: 1 },
      ],
    },
  ],
} as DemoIndex;

describe("drug reverse lookup", () => {
  test("DASATINIB maps to ABL1 T315I", () => {
    const hits = drugHits(index, "DASATINIB");
    expect(hits).toHaveLength(1);
    expect(hits[0].gene).toBe("ABL1");
    expect(hits[0].mutation).toBe("T315I");
    expect(hits[0].href).toBe("#/v/ABL1/T315I?sec=compounds");
  });

  test("unknown compound is empty", () => {
    expect(drugHits(index, "NOT-A-DRUG")).toEqual([]);
  });

  test("catalog lists written names", () => {
    const names = uniqueDrugs(index).map((row) => row.name);
    expect(names).toContain("DASATINIB");
    expect(names).toContain("IMATINIB");
  });
});
