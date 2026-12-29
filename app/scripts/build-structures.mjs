/**
 * Build compact 3D payloads from the mmCIF files referenced by the demo bundles.
 * Output: public/structures/<SYMBOL>.json
 *
 * This is a derived artefact, not a new scientific result:
 *   - AlphaFold CA trace, B-factor = pLDDT, numbering from the CIF SIFTS column.
 *   - Experimental CA trace + the ligand groups named in the pocket table.
 * All distances / colours shown in the UI are read from these columns.
 */
import fs from "node:fs";
import path from "node:path";

const root = path.resolve("..");
const demoDir = path.join(root, "web", "public", "demo-data");
const outDir = path.join(root, "app", "public", "structures");
fs.mkdirSync(outDir, { recursive: true });

function tokenize(line) {
  const out = [];
  let cur = "";
  let quote = null;
  for (const ch of line) {
    if (quote) {
      if (ch === quote) quote = null;
      else cur += ch;
    } else if (ch === "'" || ch === '"') {
      quote = ch;
    } else if (/\s/.test(ch)) {
      if (cur) {
        out.push(cur);
        cur = "";
      }
    } else {
      cur += ch;
    }
  }
  if (cur) out.push(cur);
  return out;
}

function readAtomSite(file) {
  const lines = fs.readFileSync(file, "utf8").split(/\r?\n/);
  for (let i = 0; i < lines.length; i++) {
    if (lines[i].trim() !== "loop_") continue;
    let j = i + 1;
    const names = [];
    while (j < lines.length && lines[j].trim().startsWith("_")) {
      names.push(lines[j].trim());
      j++;
    }
    if (!names.length || !names[0].startsWith("_atom_site.")) {
      i = j;
      continue;
    }
    const cols = names.map((n) => n.slice("_atom_site.".length));
    const values = [];
    let k = j;
    for (; k < lines.length; k++) {
      const t = lines[k].trim();
      if (t === "" || t.startsWith("#") || t === "loop_" || t.startsWith("data_")) break;
      if (t.startsWith("_")) break;
      values.push(...tokenize(t));
    }
    const rowCount = Math.floor(values.length / cols.length);
    const rows = [];
    for (let r = 0; r < rowCount; r++) {
      const row = {};
      for (let c = 0; c < cols.length; c++) row[cols[c]] = values[r * cols.length + c];
      rows.push(row);
    }
    return { cols, rows };
  }
  return { cols: [], rows: [] };
}

const num = (v) => {
  if (v === undefined || v === null || v === "." || v === "?") return null;
  const n = Number(v);
  return Number.isFinite(n) ? n : null;
};

function afTrace(cifPath, length) {
  if (!cifPath || !fs.existsSync(cifPath)) return null;
  const { rows } = readAtomSite(cifPath);
  const ca = [];
  for (const r of rows) {
    if (r.group_PDB !== "ATOM" || r.label_atom_id !== "CA") continue;
    if (r.pdbx_PDB_model_num && r.pdbx_PDB_model_num !== "1") continue;
    const alt = r.label_alt_id;
    if (alt && alt !== "." && alt !== "?" && alt !== "A") continue;
    const upos = num(r.pdbx_sifts_xref_db_num) ?? num(r.label_seq_id);
    const x = num(r.Cartn_x);
    const y = num(r.Cartn_y);
    const z = num(r.Cartn_z);
    const b = num(r.B_iso_or_equiv);
    if (upos === null || x === null || y === null || z === null) continue;
    ca.push([upos, round(x), round(y), round(z), b === null ? null : Math.round(b * 10) / 10]);
  }
  ca.sort((a, b) => a[0] - b[0]);
  // One CA per UniProt position; keep the first (altloc A was filtered).
  const seen = new Set();
  const uniq = ca.filter((a) => (seen.has(a[0]) ? false : (seen.add(a[0]), true)));
  const bvals = uniq.map((a) => a[4]).filter((v) => v !== null);
  const mean = bvals.length ? bvals.reduce((s, v) => s + v, 0) / bvals.length : null;
  return {
    n_ca: uniq.length,
    coverage: length ? Math.round((uniq.length / length) * 1000) / 1000 : null,
    mean_plddt: mean === null ? null : Math.round(mean * 10) / 10,
    ca: uniq,
  };
}

function xpTrace(cifPath, chainId, pockets, length) {
  if (!cifPath || !fs.existsSync(cifPath)) return null;
  const { rows } = readAtomSite(cifPath);
  const ca = [];
  const ligandGroups = new Map();
  for (const p of pockets ?? []) {
    const comp = p.comp_id;
    const asym = p.asym_id;
    if (comp && asym) ligandGroups.set(`${comp}::${asym}`, { comp, asym, name: p.name ?? null });
  }
  const ligands = new Map();
  for (const r of rows) {
    if (r.pdbx_PDB_model_num && r.pdbx_PDB_model_num !== "1") continue;
    const alt = r.label_alt_id;
    if (alt && alt !== "." && alt !== "?" && alt !== "A") continue;
    const authChain = r.auth_asym_id;
    const labelChain = r.label_asym_id;
    const onChain = authChain === chainId || labelChain === chainId;
    if (r.group_PDB === "ATOM" && onChain && r.label_atom_id === "CA") {
      const upos = num(r.pdbx_sifts_xref_db_num);
      const authseq = num(r.auth_seq_id);
      const x = num(r.Cartn_x);
      const y = num(r.Cartn_y);
      const z = num(r.Cartn_z);
      if (upos === null || x === null || y === null || z === null) continue;
      ca.push([upos, authseq, r.label_comp_id, round(x), round(y), round(z)]);
    } else if (r.group_PDB === "HETATM") {
      // Pocket asym_id follows the label asym for HETATM groups (e.g. 1uwh BAX
      // has label_asym C while auth_asym A), so match both columns.
      const labelAsym = r.label_asym_id;
      const meta =
        ligandGroups.get(`${r.label_comp_id}::${labelAsym}`) ??
        ligandGroups.get(`${r.auth_comp_id}::${labelAsym}`) ??
        ligandGroups.get(`${r.label_comp_id}::${authChain}`) ??
        ligandGroups.get(`${r.auth_comp_id}::${authChain}`);
      if (!meta) continue;
      if (r.type_symbol === "H") continue;
      const x = num(r.Cartn_x);
      const y = num(r.Cartn_y);
      const z = num(r.Cartn_z);
      if (x === null || y === null || z === null) continue;
      const id = `${meta.comp}::${meta.asym}`;
      if (!ligands.has(id)) ligands.set(id, { ...meta, atoms: [] });
      ligands.get(id).atoms.push([round(x), round(y), round(z)]);
    }
  }
  ca.sort((a, b) => a[0] - b[0]);
  return {
    n_ca: ca.length,
    coverage: length ? Math.round((ca.length / length) * 1000) / 1000 : null,
    chain: chainId,
    ca,
    ligands: [...ligands.values()].filter((l) => l.atoms.length > 0),
  };
}

const round = (v) => Math.round(v * 100) / 100;

const index = JSON.parse(fs.readFileSync(path.join(demoDir, "index.json"), "utf8"));
// `--only GBA` rebuilds one gene and leaves the other payloads untouched.
const onlyAt = process.argv.indexOf("--only");
const only = onlyAt > 0 ? process.argv[onlyAt + 1] : null;
const indexFile = path.join(outDir, "index.json");
const previous = only && fs.existsSync(indexFile) ? JSON.parse(fs.readFileSync(indexFile, "utf8")).genes : [];
const summary = [];
for (const sym of index.genes) {
  if (only && sym !== only) {
    const kept = previous.find((p) => p.symbol === sym);
    if (kept) summary.push(kept);
    continue;
  }
  const g = JSON.parse(fs.readFileSync(path.join(demoDir, "genes", `${sym}.json`), "utf8"));
  const length = g.uniprot?.length ?? null;
  const afMeta = g.structure?.alphafold ?? null;
  // The bundle may record the model without a local path; use the bundled CIF then.
  const bundled = afMeta?.cif_url ? path.join(root, "demo-data", "structures", path.basename(afMeta.cif_url)) : null;
  const afCif = afMeta?.cif_path ?? bundled;
  const af = afMeta?.ok ? afTrace(afCif, length) : null;
  const xpMeta = g.structure?.experimental ?? null;
  const xp = xpMeta
    ? xpTrace(xpMeta.cif_path, xpMeta.chain_id, xpMeta.pockets?.pockets, length)
    : null;
  const payload = {
    symbol: sym,
    uniprot: g.uniprot?.accession ?? null,
    length,
    generated_at: new Date().toISOString(),
    af: af
      ? {
          model_id: afMeta.model_id ?? null,
          source_url: afMeta.cif_url ?? null,
          source_file: afMeta.cif_path ? `data/raw/alphafold/${path.basename(afMeta.cif_path)}` : `demo-data/structures/${path.basename(afCif)}`,
          numbering: "CIF pdbx_sifts_xref_db_num (fallback label_seq_id)",
          color_field: "B_iso_or_equiv = pLDDT",
          ...af,
        }
      : null,
    xp: xp
      ? {
          pdb_id: xpMeta.pdb_id ?? null,
          source_file: `data/raw/pdb/${path.basename(xpMeta.cif_path ?? "")}`,
          numbering: "CIF pdbx_sifts_xref_db_num (fallback label_seq_id)",
          ligands_method:
            "HETATM groups named in structure.experimental.pockets; hydrogens dropped",
          ...xp,
        }
      : null,
  };
  fs.writeFileSync(path.join(outDir, `${sym}.json`), JSON.stringify(payload));
  summary.push({
    symbol: sym,
    af_ca: payload.af?.n_ca ?? 0,
    xp_ca: payload.xp?.n_ca ?? 0,
    ligands: payload.xp?.ligands?.length ?? 0,
    bytes: fs.statSync(path.join(outDir, `${sym}.json`)).size,
  });
}
fs.writeFileSync(path.join(outDir, "index.json"), JSON.stringify({ generated_at: new Date().toISOString(), genes: summary }, null, 1));
console.log(summary.map((s) => `${s.symbol} AF ${s.af_ca} XP ${s.xp_ca} lig ${s.ligands} ${(s.bytes / 1024).toFixed(0)}KB`).join("\n"));
