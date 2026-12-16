/**
 * Honesty gates for derived demo files. Copies only; missing must stay missing.
 */
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const catalog = JSON.parse(fs.readFileSync(path.join(root, "public/demo-data/catalog.json"), "utf8"));
const coverage = JSON.parse(fs.readFileSync(path.join(root, "public/demo-data/coverage.json"), "utf8"));
const index = JSON.parse(fs.readFileSync(path.join(root, "public/demo-data/index.json"), "utf8"));

function fail(msg) {
  console.error("honesty fail:", msg);
  process.exitCode = 1;
}

function fmtStars(stars) {
  if (stars === null || stars === undefined) return "—";
  return `${stars}★`;
}

if (catalog.n !== 26) fail(`catalog.n=${catalog.n}, expected 26`);
if (index.genes.length !== 18) fail(`genes=${index.genes.length}, expected 18`);
if (index.queries.length !== 26) fail(`queries=${index.queries.length}, expected 26`);
if (coverage.n_queries !== 26) fail(`coverage.n_queries=${coverage.n_queries}`);
if (coverage.n_genes !== 18) fail(`coverage.n_genes=${coverage.n_genes}`);
if (!coverage.genes_without_query.includes("GBA")) fail("GBA must be listed as a gene with no demo query");

const braf = catalog.records.find((r) => r.query === "BRAF V600E");
if (!braf) fail("missing BRAF V600E");
else {
  if (braf.am !== 0.9927) fail(`BRAF AM ${braf.am}, expected 0.9927`);
  if (braf.stars !== 1) fail(`BRAF stars ${braf.stars}, expected 1`);
  if (braf.clinvar_id !== "13961") fail(`BRAF clinvar ${braf.clinvar_id}`);
}

const t790m = catalog.records.find((r) => r.query === "EGFR T790M");
if (!t790m) fail("missing EGFR T790M");
else if (t790m.am !== null) fail(`EGFR T790M AM must be null, got ${t790m.am}`);

for (const r of catalog.records) {
  if (r.am === 0) fail(`${r.query} AM filled with 0`);
  if (r.stars === 0 && r.clnsig == null) fail(`${r.query} stars 0 without ClinVar`);
}

if (fmtStars(null) !== "—") fail("fmtStars(null) must be em dash");
if (fmtStars(0) !== "0★") fail("fmtStars(0) is a real ClinVar zero, keep it");
if (fmtStars(1) !== "1★") fail("fmtStars(1)");

if (coverage.fields.am.present + coverage.fields.am.missing !== 26) {
  fail("AM present+missing must equal 26");
}

if (!process.exitCode) console.log("honesty ok", catalog.n, "records,", coverage.genes_without_query.join(","));
