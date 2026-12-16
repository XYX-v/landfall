/**
 * Derive a compact search catalog from queries.json.
 * Copies fields only. Does not invent scores, rsIDs or coordinates.
 */
import fs from "node:fs";
import path from "node:path";

const pub = path.resolve("public/demo-data/queries.json");
const out = path.resolve("public/demo-data/catalog.json");
const demoOut = path.resolve("../demo-data/catalog.json");

function mutationOf(q) {
  const c =
    q.consequences?.find((x) => x.is_mane) ??
    q.consequences?.find((x) => x.transcript_id === q.active_transcript_id) ??
    q.consequences?.[0];
  if (c?.aa_ref && c?.aa_alt && c?.protein_pos) return `${c.aa_ref}${c.protein_pos}${c.aa_alt}`;
  const p = q.parsed ?? {};
  if (p.aa_ref && p.aa_alt && p.aa_pos) return `${p.aa_ref}${p.aa_pos}${p.aa_alt}`;
  return "";
}

const raw = JSON.parse(fs.readFileSync(pub, "utf8"));
const records = (raw.queries ?? []).map((q) => {
  const c =
    q.consequences?.find((x) => x.is_mane) ??
    q.consequences?.find((x) => x.transcript_id === q.active_transcript_id) ??
    q.consequences?.[0];
  const cv = q.clinvar_at_site?.[0] ?? null;
  const am = q.alphamissense_at_site?.am_pathogenicity;
  const genome =
    q.coord_lock?.genome && !/pending/i.test(q.coord_lock.genome)
      ? q.coord_lock.genome
      : c?.chrom && c.pos > 0 && c.ref && c.alt
        ? `${c.chrom}:${c.pos} ${c.ref}>${c.alt}`
        : null;
  return {
    query: q.query,
    gene: q.gene,
    mut: mutationOf(q),
    pos: c?.protein_pos ?? q.parsed?.aa_pos ?? null,
    genome,
    clinvar_id: cv?.clinvar_id ?? null,
    clnsig: cv?.clnsig ?? null,
    stars: cv?.stars ?? null,
    am: typeof am === "number" ? am : null,
    af_id: q.residue_hit?.alphafold_id ?? null,
    pdb_id: q.residue_hit?.pdb_id ?? null,
    status: q.status,
    source: "demo-data/queries.json",
  };
});

const catalog = {
  source: "demo-data/queries.json",
  derived: "app/scripts/build-catalog.mjs",
  n: records.length,
  records,
};

const text = JSON.stringify(catalog, null, 2);
fs.writeFileSync(out, text);
if (fs.existsSync(path.dirname(demoOut))) fs.writeFileSync(demoOut, text);

const indexPath = path.resolve("public/demo-data/index.json");
const genes = JSON.parse(fs.readFileSync(indexPath, "utf8")).genes ?? [];
const queryGenes = new Set(records.map((r) => r.gene));
const count = (key) => {
  let present = 0;
  let missing = 0;
  for (const r of records) {
    if (r[key] === null || r[key] === undefined || r[key] === "") missing += 1;
    else present += 1;
  }
  return { present, missing };
};
const coverage = {
  source: "demo-data/queries.json",
  derived: "app/scripts/build-catalog.mjs",
  n_queries: records.length,
  n_genes: genes.length,
  genes_without_query: genes.filter((g) => !queryGenes.has(g)),
  fields: {
    am: count("am"),
    clinvar_id: count("clinvar_id"),
    stars: count("stars"),
    genome: count("genome"),
    af_id: count("af_id"),
    pdb_id: count("pdb_id"),
  },
  note: "Counts copy catalog fields. Missing stays missing; never filled with 0.",
};
const covText = JSON.stringify(coverage, null, 2);
fs.writeFileSync(path.resolve("public/demo-data/coverage.json"), covText);
const demoCov = path.resolve("../demo-data/coverage.json");
if (fs.existsSync(path.dirname(demoCov))) fs.writeFileSync(demoCov, covText);

console.log("catalog", records.length, "records →", out);
console.log("coverage", coverage.n_genes, "genes,", coverage.genes_without_query.join(",") || "none missing");
