/** Minimal mmCIF _atom_site reader. Same rules as app/scripts/build-structures.mjs. */

export type CifAtom = {
  pos: number;
  atom: string;
  x: number;
  y: number;
  z: number;
  plddt: number | null;
  group: string;
};

export function tokenizeCifLine(line: string): string[] {
  const out: string[] = [];
  let cur = "";
  let quote: string | null = null;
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

function num(v: string | undefined): number | null {
  if (v === undefined || v === "." || v === "?") return null;
  const n = Number(v);
  return Number.isFinite(n) ? n : null;
}

export function parseAtomSite(text: string): CifAtom[] {
  const lines = text.split(/\r?\n/);
  const atoms: CifAtom[] = [];
  for (let i = 0; i < lines.length; i++) {
    if (lines[i].trim() !== "loop_") continue;
    let j = i + 1;
    const names: string[] = [];
    while (j < lines.length && lines[j].trim().startsWith("_")) {
      names.push(lines[j].trim());
      j++;
    }
    if (!names.length || !names[0].startsWith("_atom_site.")) {
      i = j;
      continue;
    }
    const cols = names.map((n) => n.slice("_atom_site.".length));
    const values: string[] = [];
    let k = j;
    for (; k < lines.length; k++) {
      const t = lines[k].trim();
      if (t === "" || t.startsWith("#") || t === "loop_" || t.startsWith("data_")) break;
      if (t.startsWith("_")) break;
      values.push(...tokenizeCifLine(t));
    }
    const width = cols.length;
    const rows = Math.floor(values.length / width);
    const idx = (name: string) => cols.indexOf(name);
    const iGroup = idx("group_PDB");
    const iAtom = idx("label_atom_id");
    const iAlt = idx("label_alt_id");
    const iModel = idx("pdbx_PDB_model_num");
    const iSifts = idx("pdbx_sifts_xref_db_num");
    const iSeq = idx("label_seq_id");
    const iX = idx("Cartn_x");
    const iY = idx("Cartn_y");
    const iZ = idx("Cartn_z");
    const iB = idx("B_iso_or_equiv");
    for (let r = 0; r < rows; r++) {
      const cell = (c: number) => (c >= 0 ? values[r * width + c] : undefined);
      const group = cell(iGroup) ?? "";
      if (group !== "ATOM" && group !== "HETATM") continue;
      const model = cell(iModel);
      if (model && model !== "1") continue;
      const alt = cell(iAlt);
      if (alt && alt !== "." && alt !== "?" && alt !== "A") continue;
      const pos = num(cell(iSifts)) ?? num(cell(iSeq));
      const x = num(cell(iX));
      const y = num(cell(iY));
      const z = num(cell(iZ));
      if (pos === null || x === null || y === null || z === null) continue;
      atoms.push({
        pos,
        atom: cell(iAtom) ?? "",
        x,
        y,
        z,
        plddt: num(cell(iB)),
        group,
      });
    }
    return atoms;
  }
  return atoms;
}

const cache = new Map<string, Promise<CifAtom[]>>();

export function loadCifAtoms(url: string): Promise<CifAtom[]> {
  if (!cache.has(url)) {
    cache.set(
      url,
      fetch(url).then(async (r) => {
        if (!r.ok) throw new Error(`${r.status} ${url}`);
        return parseAtomSite(await r.text());
      }),
    );
  }
  return cache.get(url) as Promise<CifAtom[]>;
}

export function molstarViewerUrl(cifUrl: string): string {
  return `https://molstar.org/viewer/?url=${encodeURIComponent(cifUrl)}`;
}
