# AlphaFold structures used on the Landfall site

Three full-length human models from the **AlphaFold Protein Structure Database**.

| Gene | UniProt | File | Bytes | Version | License |
|---|---|---|---:|---|---|
| BRAF | P15056 | `AF-P15056-F1-model_v6.cif` | 689736 | model_v6 | CC BY 4.0 |
| EGFR | P00533 | `AF-P00533-F1-model_v6.cif` | 1127973 | model_v6 | CC BY 4.0 |
| ABL1 | P00519 | `AF-P00519-F1-model_v6.cif` | 1030474 | model_v6 | CC BY 4.0 |

- **URLs (HTTP 200 GET, 2026-12-03):** `https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.cif`
- **HEAD** also 200. `AF-P15056-F1-model_v4.pdb` returned **404**.
- **SHA-256** recorded in `DATA_MANIFEST.json` in this folder and in the repo-root `DATA_MANIFEST.json`.
- **Use:** CA backbone + `B_iso_or_equiv` as pLDDT for the homepage WebGL / still-frame renderer. Not a clinical structure.

AlphaFold DB: Jumper et al., *Nature* 2021; Varadi et al., *Nucleic Acids Research* 2022/2024. Attribution required under CC BY 4.0.
