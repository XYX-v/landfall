import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../..");
const file = path.join(root, "DATA_MANIFEST.json");
let text = fs.readFileSync(file, "utf8");
if (text.includes("site_hero_alphafold_P15056")) {
  console.log("manifest already has site hero entries");
  process.exit(0);
}
const extra = `,
    {
      "id": "site_hero_alphafold_P15056",
      "status": "ok",
      "license": "CC BY 4.0",
      "version": "AlphaFold DB model_v6",
      "gene": "BRAF",
      "model_id": "AF-P15056-F1",
      "url": "https://alphafold.ebi.ac.uk/files/AF-P15056-F1-model_v6.cif",
      "path": "site/public/structures/AF-P15056-F1-model_v6.cif",
      "ok": true,
      "http_status": 200,
      "bytes": 689736,
      "sha256": "6fb4416ea651ffe4cf093c28695f4f9ae231bf2121cbc0b72a26132e98d87d42",
      "md5": "fa74a26ccc9e6340f239819bcc25d05d",
      "retrieved_at": "2026-12-03T02:20:00+08:00"
    },
    {
      "id": "site_hero_alphafold_P00533",
      "status": "ok",
      "license": "CC BY 4.0",
      "version": "AlphaFold DB model_v6",
      "gene": "EGFR",
      "model_id": "AF-P00533-F1",
      "url": "https://alphafold.ebi.ac.uk/files/AF-P00533-F1-model_v6.cif",
      "path": "site/public/structures/AF-P00533-F1-model_v6.cif",
      "ok": true,
      "http_status": 200,
      "bytes": 1127973,
      "sha256": "485413c9edb379204b45cae0191e4d44aa136d160da78ccbed69a4678f8e392f",
      "md5": "27da749a1c99d908a172ee2f34480838",
      "retrieved_at": "2026-12-03T02:20:00+08:00"
    },
    {
      "id": "site_hero_alphafold_P00519",
      "status": "ok",
      "license": "CC BY 4.0",
      "version": "AlphaFold DB model_v6",
      "gene": "ABL1",
      "model_id": "AF-P00519-F1",
      "url": "https://alphafold.ebi.ac.uk/files/AF-P00519-F1-model_v6.cif",
      "path": "site/public/structures/AF-P00519-F1-model_v6.cif",
      "ok": true,
      "http_status": 200,
      "bytes": 1030474,
      "sha256": "02acc81440ec671725bb7cea2aa95daa97d8cf17bad350bd443d76af8e1e5443",
      "md5": "82ac97c692d1c9fe9f2fad96fed4e1a0",
      "retrieved_at": "2026-12-03T02:20:00+08:00"
    }`;
const idx = text.lastIndexOf("\n  ],");
if (idx < 0) throw new Error("cannot find entries tail");
text = `${text.slice(0, idx)}${extra}${text.slice(idx)}`;
text = text.replace(/"updated_at": "[^"]+"/, `"updated_at": "2026-12-03T02:20:00+08:00"`);
fs.writeFileSync(file, text);
console.log("patched", file);
