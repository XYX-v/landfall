# Four coordinate systems

Landfall locks one mutation onto four numbering schemes at once. If two of them disagree, the UI must say so. It must not pick a silent default and keep drawing.

| System | What it counts | Typical id | Where the demo stores it |
|---|---|---|---|
| Genome | GRCh38 `chr:pos ref>alt` | `chr7:140753336A>T` | `queries.json` → `coord_lock.genome` |
| cDNA | HGVS c. on a transcript | `NM_004333.6:c.1799T>A` | `consequences[].hgvs_c` |
| Protein | UniProt / HGVS p. | `P15056` p.Val600Glu | `coord_lock.uniprot`, `parsed.aa_pos` |
| Structure | AlphaFold residue index and PDB auth/label | AF `600`, PDB `1uwh` | `coord_lock.structure`, `structures/<SYM>.json` |

## Rules the site follows

- MANE Select is the default transcript. Switching `?t=` updates consequence, protein position, GTEx isoform, and AlphaMissense together.
- If the active transcript protein does not match the UniProt canonical sequence, L1 / L2 / AM that were computed on UniProt numbering are **not** silently reused.
- PDB author numbering and label numbering can differ (insertions). SIFTS is the residue-level map; sampling is `results/sifts_residue_check.json` (996/1000 amino-acid identity).
- Consequence vs VEP on 2000 ClinVar SNVs: `results/consequence_vs_vep.json` (2000/2000).
- Experimental ligands are drawn in the **experimental** frame. AlphaFold Cα is a different frame. Superposition RMSD, when recorded, lives in `results/superposition.json` and is shown as a number plus a warning — not as a fake pose.

## What “unmapped” means

A blank on the coordinate rail is “not recorded”, never coordinate `0`. Body-site 0 does not exist in these schemes.
