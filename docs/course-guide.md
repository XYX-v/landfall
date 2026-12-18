# Course Mode

Research and teaching only. Not for clinical decisions. Answers sit in `app/public/course/cases.json`; this is not an exam system.

Open `#/course`. Six cases are real demo records (same numbers as the atlas pages). Progress is stored in this browser under `landfall.course.v1`.

## Student

1. Open a case. Predict first — radio choices stay closed until you submit.
2. Submit, then read the evidence, discussion prompt, and common misread.
3. Open the live record (`#/v/GENE/MUT`) and check that the page matches the JSON.

Student link: `https://xyx-v.github.io/landfall/#/course`

## Instructor

Append `?role=instructor` to reveal answers and teaching notes without submitting.

Instructor link: `https://xyx-v.github.io/landfall/#/course?role=instructor`

Copy buttons on `#/course` build the same URLs for the current origin.

## Cases

| id | query | What it is for |
|---|---|---|
| `braf-v600e` | BRAF V600E | L1 and AM stay separate; ClinVar 1★ conflicting |
| `egfr-t790m` | EGFR T790M | AM is `—`, not 0; pocket distance is not borrowed from L858R |
| `abl1-t315i` | ABL1 T315I | L2 is not a pocket coordinate; product L3 is the volume rule |
| `kras-g12c` | KRAS G12C | MANE 188 vs UniProt 189; scores stay while the site is in CDS |
| `brca2-m1v` | BRCA2 M1V | No bundled structure; do not invent a fold |
| `kras-g12d` | KRAS G12D | Missing AM vs G12C; L2 centre hit 0/32 belongs in the paper |

Sources listed on each case are files in this repo. Do not invent extra numbers.

Classroom usability logs stay empty until real testers sit down (`docs/usability.md`).
