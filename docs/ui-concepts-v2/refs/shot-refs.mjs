import { createRequire } from "node:module";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const require = createRequire("file:///e:/生物信息学/landfall/site/package.json");
const { chromium } = require("playwright");

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const out = __dirname;

const sites = [
  { id: "alphafold", url: "https://alphafold.ebi.ac.uk/" },
  { id: "gnomad", url: "https://gnomad.broadinstitute.org/" },
  { id: "cbioportal", url: "https://www.cbioportal.org/" },
  { id: "mutation-mapper", url: "https://www.cbioportal.org/mutation_mapper" },
  { id: "proteinpaint", url: "https://proteinpaint.stjude.org/" },
  { id: "nextstrain", url: "https://nextstrain.org/" },
  { id: "owid", url: "https://ourworldindata.org/" },
  { id: "observable", url: "https://observablehq.com/" },
  { id: "linear", url: "https://linear.app/" },
  { id: "stripe", url: "https://stripe.com/" },
  { id: "vercel", url: "https://vercel.com/" },
  { id: "apple", url: "https://www.apple.com/" },
  { id: "apple-macbook", url: "https://www.apple.com/macbook-pro/" },
  { id: "raycast", url: "https://www.raycast.com/" },
];

const notes = [];
const browser = await chromium.launch({ headless: true });
const context = await browser.newContext({
  viewport: { width: 1440, height: 900 },
  deviceScaleFactor: 1,
  locale: "en-US",
  userAgent:
    "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/122.0.0.0 Safari/537.36",
});
const page = await context.newPage();
page.setDefaultTimeout(40000);
page.setDefaultNavigationTimeout(40000);

for (const s of sites) {
  const file = path.join(out, `${s.id}.png`);
  try {
    const resp = await page.goto(s.url, {
      waitUntil: "domcontentloaded",
      timeout: 40000,
    });
    await page.waitForTimeout(3500);
    await page.screenshot({ path: file, fullPage: false });
    notes.push({
      id: s.id,
      ok: true,
      status: resp ? resp.status() : null,
      title: await page.title(),
      finalUrl: page.url(),
      file: `${s.id}.png`,
    });
    console.log("OK", s.id, resp ? resp.status() : "?", await page.title());
  } catch (err) {
    notes.push({
      id: s.id,
      ok: false,
      error: String(err && err.message ? err.message : err),
      file: null,
    });
    console.log("FAIL", s.id, String(err && err.message ? err.message : err));
  }
}

fs.writeFileSync(path.join(out, "shot-log.json"), JSON.stringify(notes, null, 2));
await browser.close();
console.log("done", notes.filter((n) => n.ok).length, "/", notes.length);
