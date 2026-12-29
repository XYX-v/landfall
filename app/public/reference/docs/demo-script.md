# 3-minute demo script

Record the site, not the IDE. Speak the honesty lines. Research and teaching only.

Start the production build or Pages: https://xyx-v.github.io/landfall/

A voiced 3-minute screen recording is not in this repo (course artefact you record locally). Speak the lines below. Do not invent classmate times.

| Time | Hash | Say |
|---|---|---|
| 0:00 | `#/` | “Landfall looks up one human mutation: transcript, structure, pocket, compounds, and three in-house models. Research and teaching only.” |
| 0:20 | type `BRAF V600E`, Enter | “Eighteen genes. Twenty-six substitutions have a full record, and any other missense substitution in these genes opens with the scores on file.” |
| 0:40 | `#/v/BRAF/V600E` | “Four coordinate systems on one rail. L1 is 0.992, AlphaMissense 0.993 — they are not added. L2 is 0.597 at the residue, not a pocket location. Distance to ligand is 8.48 Å.” |
| 1:10 | structure, rotate | “Cα trace, pLDDT colours. Optional atoms load from the AlphaFold CIF URL stored in the JSON.” |
| 1:30 | pockets / compounds | “Experimental pocket versus fpocket, P2Rank, and L2 residue ranks. No invented binding pose.” |
| 1:50 | evidence | “ClinVar here is conflicting, one star. Missing frequency is a dash, never zero.” |
| 2:10 | `#/v/EGFR/T790M` | “T790M AlphaMissense is missing. The page keeps it missing.” |
| 2:18 | `#/v/TP53/R175G` | “No full record for this one. L1, L2 and the ClinVar rows at residue 175 are read from the gene file; AlphaMissense is not stored, so it stays a dash.” |
| 2:25 | `#/compare?left=BRAF:V600E&right=EGFR:T790M` | “Two mutations side by side: scores, pocket, compounds.” |
| 2:40 | `#/models` | “L1 still below AlphaMissense. L2 pocket-centre hit 0/32. L3 learned models lose on new targets, so the product keeps the volume rule.” |
| 2:55 | export HTML | “Session walks out as HTML, JSON, CSV, and reproduce.sh with the source files attached.” |

Do not claim clinical use. Do not round model numbers into a new claim.
