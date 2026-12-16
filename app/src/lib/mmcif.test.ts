import { describe, expect, it } from "vitest";
import { molstarViewerUrl, parseAtomSite, tokenizeCifLine } from "./mmcif";

const snippet = `data_AF
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
_atom_site.pdbx_sifts_xref_db_num
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
ATOM CA . 1 600 600 1.0 2.0 3.0 90.5
ATOM N . 1 600 600 1.1 2.1 3.1 90.5
HETATM O . 1 . 1 9.0 9.0 9.0 20.0
`;

describe("mmcif", () => {
  it("tokenizes quoted fields", () => {
    expect(tokenizeCifLine(`ATOM 'CA' "A B" 1`)).toEqual(["ATOM", "CA", "A B", "1"]);
  });

  it("keeps ATOM rows and UniProt numbering", () => {
    const atoms = parseAtomSite(snippet);
    expect(atoms).toHaveLength(3);
    expect(atoms[0]).toMatchObject({ pos: 600, atom: "CA", x: 1, y: 2, z: 3, plddt: 90.5 });
    expect(atoms[2].group).toBe("HETATM");
  });

  it("builds a Mol* viewer link from the stored CIF URL", () => {
    const url = "https://alphafold.ebi.ac.uk/files/AF-P15056-F1-model_v6.cif";
    expect(molstarViewerUrl(url)).toContain(encodeURIComponent(url));
  });
});
