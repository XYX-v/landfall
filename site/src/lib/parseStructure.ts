export type CaAtom = {
  seq: number;
  x: number;
  y: number;
  z: number;
  plddt: number;
  res: string;
};

export type Backbone = {
  atoms: CaAtom[];
  centroid: { x: number; y: number; z: number };
  radius: number;
};

const AA3: Record<string, string> = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G",
  HIS: "H", ILE: "I", LEU: "L", LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S",
  THR: "T", TRP: "W", TYR: "Y", VAL: "V",
};

function tokenize(line: string): string[] {
  const out: string[] = [];
  let i = 0;
  while (i < line.length) {
    while (i < line.length && /\s/.test(line[i])) i += 1;
    if (i >= line.length) break;
    if (line[i] === '"') {
      i += 1;
      let s = "";
      while (i < line.length && line[i] !== '"') {
        s += line[i];
        i += 1;
      }
      i += 1;
      out.push(s);
    } else if (line[i] === "'") {
      i += 1;
      let s = "";
      while (i < line.length && line[i] !== "'") {
        s += line[i];
        i += 1;
      }
      i += 1;
      out.push(s);
    } else {
      let s = "";
      while (i < line.length && !/\s/.test(line[i])) {
        s += line[i];
        i += 1;
      }
      out.push(s);
    }
  }
  return out;
}

function parseCifAtoms(text: string): CaAtom[] {
  const lines = text.split(/\r?\n/);
  const atoms: CaAtom[] = [];
  for (let i = 0; i < lines.length; i += 1) {
    if (lines[i].trim() !== "loop_") continue;
    const cols: string[] = [];
    let j = i + 1;
    while (j < lines.length && lines[j].trim().startsWith("_")) {
      cols.push(lines[j].trim());
      j += 1;
    }
    const isAtom = cols.some((c) => c.startsWith("_atom_site."));
    if (!isAtom) continue;
    const idx = (name: string) => cols.indexOf(`_atom_site.${name}`);
    const iAtom = idx("label_atom_id");
    const iSeq = idx("label_seq_id");
    const iX = idx("Cartn_x");
    const iY = idx("Cartn_y");
    const iZ = idx("Cartn_z");
    const iB = idx("B_iso_or_equiv");
    const iRes = idx("label_comp_id");
    if (iAtom < 0 || iSeq < 0 || iX < 0 || iY < 0 || iZ < 0) continue;
    while (j < lines.length) {
      const raw = lines[j].trim();
      if (!raw || raw.startsWith("#") || raw === "loop_" || raw.startsWith("_") || raw.startsWith("data_")) break;
      const tok = tokenize(raw);
      j += 1;
      if (tok.length < cols.length) continue;
      if (tok[iAtom] !== "CA") continue;
      const seq = Number(tok[iSeq]);
      const x = Number(tok[iX]);
      const y = Number(tok[iY]);
      const z = Number(tok[iZ]);
      const plddt = iB >= 0 ? Number(tok[iB]) : 70;
      if (!Number.isFinite(seq) || !Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z)) continue;
      atoms.push({
        seq,
        x,
        y,
        z,
        plddt: Number.isFinite(plddt) ? plddt : 70,
        res: AA3[tok[iRes]] ?? tok[iRes] ?? "X",
      });
    }
    if (atoms.length) return atoms;
  }
  return atoms;
}

function parsePdbAtoms(text: string): CaAtom[] {
  const atoms: CaAtom[] = [];
  for (const line of text.split(/\r?\n/)) {
    if (!line.startsWith("ATOM") && !line.startsWith("HETATM")) continue;
    const name = line.slice(12, 16).trim();
    if (name !== "CA") continue;
    const seq = Number(line.slice(22, 26));
    const x = Number(line.slice(30, 38));
    const y = Number(line.slice(38, 46));
    const z = Number(line.slice(46, 54));
    const plddt = Number(line.slice(60, 66));
    const res = AA3[line.slice(17, 20).trim()] ?? "X";
    if (!Number.isFinite(seq) || !Number.isFinite(x)) continue;
    atoms.push({ seq, x, y, z, plddt: Number.isFinite(plddt) ? plddt : 70, res });
  }
  return atoms;
}

export function parseBackbone(text: string): Backbone | null {
  const raw = text.includes("_atom_site.") ? parseCifAtoms(text) : parsePdbAtoms(text);
  if (!raw.length) return null;
  const atoms = raw.slice().sort((a, b) => a.seq - b.seq);
  let sx = 0;
  let sy = 0;
  let sz = 0;
  for (const a of atoms) {
    sx += a.x;
    sy += a.y;
    sz += a.z;
  }
  const n = atoms.length;
  const centroid = { x: sx / n, y: sy / n, z: sz / n };
  let r2 = 0;
  for (const a of atoms) {
    const dx = a.x - centroid.x;
    const dy = a.y - centroid.y;
    const dz = a.z - centroid.z;
    r2 = Math.max(r2, dx * dx + dy * dy + dz * dz);
  }
  return { atoms, centroid, radius: Math.sqrt(r2) || 40 };
}

export function atomAt(backbone: Backbone, pos: number | undefined): CaAtom | undefined {
  if (pos == null) return undefined;
  return backbone.atoms.find((a) => a.seq === pos) ?? backbone.atoms.reduce((best, a) => {
    if (!best) return a;
    return Math.abs(a.seq - pos) < Math.abs(best.seq - pos) ? a : best;
  });
}

/** Teal–brass ladder from pLDDT. Not the AF rainbow, not purple. */
export function plddtRgb(p: number): [number, number, number] {
  const t = Math.max(0, Math.min(100, p)) / 100;
  const ice: [number, number, number] = [158, 236, 226];
  const teal: [number, number, number] = [46, 158, 156];
  const brass: [number, number, number] = [196, 154, 96];
  const rust: [number, number, number] = [122, 78, 48];
  const mix = (a: [number, number, number], b: [number, number, number], u: number): [number, number, number] => [
    a[0] + (b[0] - a[0]) * u,
    a[1] + (b[1] - a[1]) * u,
    a[2] + (b[2] - a[2]) * u,
  ];
  if (t >= 0.9) return mix(teal, ice, (t - 0.9) / 0.1);
  if (t >= 0.7) return mix(brass, teal, (t - 0.7) / 0.2);
  if (t >= 0.5) return mix(rust, brass, (t - 0.5) / 0.2);
  return mix(rust, rust, 0);
}

export function plddtCss(p: number): string {
  const [r, g, b] = plddtRgb(p);
  return `rgb(${Math.round(r)}, ${Math.round(g)}, ${Math.round(b)})`;
}
