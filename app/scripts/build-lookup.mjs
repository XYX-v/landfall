/**
 * Build demo-data/lookup.json: the small index that lets the search box resolve
 * any missense substitution inside the 18 bundled genes.
 *
 * Copies only. Every field here already exists in demo-data; nothing is filled
 * in, averaged or guessed. Positions without a precomputed score stay out of
 * the coverage ranges so the page can say "not recorded" instead of showing 0.
 */
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const app = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const demo = path.join(app, "public", "demo-data");

const readJson = (p) => JSON.parse(fs.readFileSync(p, "utf8"));
const index = readJson(path.join(demo, "index.json"));
const queries = readJson(path.join(demo, "queries.json")).queries;

/** [1,2,3,7,8] -> [[1,3],[7,8]] so a 3400-residue gene costs a few hundred bytes. */
function ranges(sorted) {
  const out = [];
  let start = null;
  let prev = null;
  for (const n of sorted) {
    if (start === null) {
      start = n;
    } else if (n !== prev + 1) {
      out.push(prev === start ? [start] : [start, prev]);
      start = n;
    }
    prev = n;
  }
  if (start !== null) out.push(prev === start ? [start] : [start, prev]);
  return out;
}

const fullRecords = new Set(
  queries
    .map((q) => {
      const c = q.consequences.find((x) => x.is_mane) ?? q.consequences[0];
      const mut = c?.aa_ref && c.protein_pos && c.aa_alt ? `${c.aa_ref}${c.protein_pos}${c.aa_alt}` : null;
      return mut ? `${q.gene} ${mut}` : null;
    })
    .filter(Boolean),
);

const genes = [];
for (const symbol of index.genes) {
  const bundle = readJson(path.join(demo, "genes", `${symbol}.json`));
  const l1 = readJson(path.join(demo, "scores", `l1_${symbol}.json`));
  const l2 = readJson(path.join(demo, "scores", `l2_${symbol}.json`));

  const length = bundle.uniprot?.length ?? 0;
  const mane = bundle.transcripts.find((t) => t.is_mane_select) ?? null;
  const am = bundle.alphamissense?.saturation ?? null;

  // Reference sequence: AlphaMissense saturation carries the UniProt WT string;
  // otherwise use the MANE protein when it matches the UniProt sequence.
  let wt = null;
  let wtSource = null;
  if (am?.wt && am.wt.length === length) {
    wt = am.wt;
    wtSource = "alphamissense.saturation.wt";
  } else if (mane?.protein && mane.matches_uniprot_sequence && mane.protein.length >= length) {
    wt = mane.protein.slice(0, length);
    wtSource = "transcripts[mane].protein";
  } else if (mane?.protein) {
    wt = mane.protein;
    wtSource = "transcripts[mane].protein (length differs from UniProt)";
  }

  const l1Positions = new Set();
  for (const c of l1.cells) if (c.p_gbdt !== null && c.p_gbdt !== undefined) l1Positions.add(c.pos);
  const l2Positions = new Set();
  for (const r of l2.residues) if (r.p_gbdt !== null && r.p_gbdt !== undefined) l2Positions.add(r.pos);

  const pocketResidues = new Set();
  for (const p of bundle.structure?.experimental?.pockets?.pockets ?? []) {
    for (const r of p.residues ?? []) if (r.uniprot_pos) pocketResidues.add(r.uniprot_pos);
  }

  genes.push({
    symbol,
    uniprot: bundle.uniprot?.accession ?? null,
    length,
    wt,
    wt_source: wtSource,
    mane_transcript: mane?.transcript_id ?? null,
    mane_protein_length: mane?.protein_length ?? null,
    mane_matches_uniprot: mane?.matches_uniprot_sequence ?? null,
    l1_model: l1.model_version ?? null,
    l1_n: l1.n ?? l1.cells.length,
    l1_positions: ranges([...l1Positions].sort((a, b) => a - b)),
    l2_model: l2.model_version ?? null,
    l2_positions: ranges([...l2Positions].sort((a, b) => a - b)),
    alphamissense: !!am,
    pocket_residues: ranges([...pocketResidues].sort((a, b) => a - b)),
    full_records: index.queries.filter((q) => q.startsWith(`${symbol} `)).length,
  });
}

const out = {
  source: "demo-data/{index,genes,scores}.json",
  derived: "app/scripts/build-lookup.mjs",
  built_at: index.built_at,
  note:
    "Per-gene reference sequence and precomputed-score coverage. A position outside " +
    "l1_positions / l2_positions has no score in the bundle; it is reported as missing, never 0.",
  amino_acids: "ACDEFGHIKLMNPQRSTVWY",
  n_genes: genes.length,
  n_full_records: fullRecords.size,
  genes,
};

const file = path.join(demo, "lookup.json");
fs.writeFileSync(file, `${JSON.stringify(out)}\n`);

const residues = genes.reduce((s, g) => s + g.length, 0);
console.log(
  `lookup ok: ${genes.length} genes, ${residues.toLocaleString("en-US")} residues, ` +
    `${(fs.statSync(file).size / 1024).toFixed(0)} kB`,
);
