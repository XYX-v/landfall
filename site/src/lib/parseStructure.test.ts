import { describe, expect, it } from "vitest";
import { parseBackbone, plddtRgb } from "./parseStructure";

const CIF = `data_AF-TEST
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . VAL A 1 600 ? 1.0 2.0 3.0 1.00 94.2 ? 600 VAL A N 1
ATOM 2 C CA . VAL A 1 600 ? 1.5 2.5 3.5 1.00 94.2 ? 600 VAL A CA 1
ATOM 3 C CA . GLU A 1 601 ? 4.5 2.5 3.5 1.00 61.0 ? 601 GLU A CA 1
`;

const PDB = `ATOM      1  N   VAL A 600       1.000   2.000   3.000  1.00 94.20
ATOM      2  CA  VAL A 600       1.500   2.500   3.500  1.00 94.20
ATOM      3  CA  GLU A 601       4.500   2.500   3.500  1.00 61.00
`;

describe("parseBackbone", () => {
  it("reads CA atoms and pLDDT from mmCIF", () => {
    const bb = parseBackbone(CIF);
    expect(bb?.atoms).toHaveLength(2);
    expect(bb?.atoms[0]).toMatchObject({ seq: 600, res: "V", plddt: 94.2 });
    expect(bb?.atoms[1].seq).toBe(601);
  });

  it("reads CA atoms from PDB", () => {
    const bb = parseBackbone(PDB);
    expect(bb?.atoms).toHaveLength(2);
    expect(bb?.atoms[0].seq).toBe(600);
  });

  it("maps high pLDDT toward teal", () => {
    const [r, g, b] = plddtRgb(95);
    expect(g).toBeGreaterThan(r);
    expect(b).toBeGreaterThan(80);
  });
});
