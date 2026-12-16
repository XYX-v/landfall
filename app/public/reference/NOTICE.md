# NOTICE

Landfall is research and teaching software. It is **not** a clinical diagnostic
tool and must not be used for clinical decision-making.

This file lists third-party data and tools that the pipeline may incorporate.
Versions, file sizes, and checksums are written into `DATA_MANIFEST.json` only
after a real download is verified. Empty or `unverified` entries mean the probe
did not complete.

When derived tables are later produced from ChEMBL, those tables inherit
**CC BY-SA 3.0** and must keep attribution.

## Data (planned; unverified locally until download)

| Source | Planned use | License (public statement) |
|---|---|---|
| ClinVar GRCh38 VCF | variant evidence | NCBI data-use policy; attribution required |
| UniProt Swiss-Prot | protein features | CC BY 4.0 |
| SIFTS / PDBe mmCIF | residue mapping, experimental structures | PDBe: CC0 |
| AlphaFold DB (human proteome) | full-length models, pLDDT | CC BY 4.0 |
| AlphaMissense hg38 | missense scores / saturation map | **CC BY 4.0** (DeepMind repo; do not use outdated NC text) |
| gnomAD v4 | allele frequencies (gene slices / API only; never the ~742 GB genome VCF) | CC0 |
| GTEx v8 gene median TPM | tissue heatmap | GTEx attribution + version required |
| ChEMBL SQLite (FTP `latest` at last check was chembl_36) | compounds, assays, mutant activities | CC BY-SA 3.0 |
| GENCODE / Ensembl | transcripts, MANE | Ensembl data terms |
| GRCh38 | genomic coordinates | GRC |

## Tools (planned)

| Tool | Role | License |
|---|---|---|
| Mol* | 3D viewer | Mol* license (embedded later) |
| fpocket | predicted pockets | MIT |
| P2Rank | predicted pockets | MIT |
| Ensembl VEP | *offline/REST comparison only*, not a runtime dependency | Ensembl |

## Web fonts (verified download, 2026-12-03)

IBM Plex Sans / Sans SC / Mono / Sans Condensed **@1.1.0** via jsDelivr npm (`@ibm/plex-*`), SIL OFL 1.1, reserved name **Plex**. Files, byte sizes, and LICENSE SHA-256 are in `web/public/fonts/NOTICE.md`. Not loaded from Google Fonts at runtime.

## Site hero structures (verified download, 2026-12-03)

AlphaFold DB **model_v6** mmCIF for BRAF (P15056), EGFR (P00533), ABL1 (P00519). HTTP 200 GET from `https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.cif`. License **CC BY 4.0**. Files live in `site/public/structures/` with checksums in `DATA_MANIFEST.json` (`site_hero_alphafold_*`) and `site/public/structures/DATA_MANIFEST.json`.

## Site runtime (B1)

| Package | Role | License | Size note |
|---|---|---|---|
| three ^0.187.0 | WebGL CA-tube renderer | MIT | ~150 kB min core; gzip ~40 kB. No PDBe-Molstar CDN. |

## Disclaimer (fixed copy)

仅用于研究与教学，不用于临床决策。
Research and teaching use only. Not for clinical decisions.
