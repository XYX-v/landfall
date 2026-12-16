# Paper notes (Landfall)

Not the paper. A map from thesis sections to files that already exist. Every number in the paper must come from `results/` (or a listed demo JSON). Deadline for the course email: 2027-01-01.

Suggested Fuzhou University undergraduate structure:

| Section | Use these artefacts |
|---|---|
| Abstract | One-sentence product; L1 0.9517/0.9726 still below AM; L2 centre hit 0/32; L3 volume rule; 18/26 demo |
| Introduction | Mutation as the object; four coordinate systems (`docs/coordinates.md`) |
| Related work | AlphaMissense, fpocket, P2Rank as **external** baselines, not Landfall features |
| Data | `DATA_MANIFEST.json`, `NOTICE.md`, `docs/data-dictionary.md` |
| Methods — mapping | `results/consequence_vs_vep.json`, `results/sifts_residue_check.json` |
| Methods — L1 | `docs/model-card-L1-evo.md`, `results/l1_evo_test.json`, ablations in `docs/evaluation.md` |
| Methods — L2 | `docs/model-card-L2-evo-0.3.md`, `results/l2_v5_test.json`, `results/l2_external_validation.json`, `results/l2_pocket_summary.json` |
| Methods — L3 | `docs/model-card-L3.md`, `docs/l3-stop.md`, `results/l3_feasibility.json`, `results/models/l3/metrics.json` |
| Product | Screenshots of `app/`; URL of the public Pages site once it exists; PWA |
| Results | Copy tables from `docs/evaluation.md`; gold standard `results/gold_standard.json`; public reproductions `results/public_reproductions.json` |
| Failures | Frozen-test use counts; ESM homolog caveat; 40.7% L3 label mix; 155 genes without L2 |
| Usability | `docs/usability.md` — only filled rows |
| Limitations | Not clinical; 26 demo queries; Cα default 3D; no live annotation on Pages |
| AI use | State that code/docs were drafted with assistance; author owns mapping, splits, and the decision to keep losing models |
| Licence | MIT code; ChEMBL CC BY-SA 3.0; AF/AM CC BY 4.0; gnomAD CC0 |

Do not overwrite `results/models/l1/metrics.json` or `results/models/l2/metrics.json`.
