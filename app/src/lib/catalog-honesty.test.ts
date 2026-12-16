import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { describe, expect, test } from "vitest";

const catalogPath = fileURLToPath(new URL("../../public/demo-data/catalog.json", import.meta.url));
const catalog = JSON.parse(readFileSync(catalogPath, "utf8")) as {
  n: number;
  records: Array<{ query: string; am: number | null; stars: number | null }>;
};

describe("catalog honesty", () => {
  test("26 records", () => {
    expect(catalog.n).toBe(26);
    expect(catalog.records).toHaveLength(26);
  });
  test("EGFR T790M AM stays null, never 0", () => {
    const row = catalog.records.find((r) => r.query === "EGFR T790M");
    expect(row).toBeTruthy();
    expect(row?.am).toBeNull();
  });
  test("no record fills AM with 0", () => {
    for (const row of catalog.records) {
      expect(row.am).not.toBe(0);
    }
  });
});
