import { createRequire } from "node:module";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

const require = createRequire("file:///e:/生物信息学/landfall/site/package.json");
const { chromium } = require("playwright");

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const root = path.resolve(__dirname, "..");
const round = process.argv[2] || "r1";

const pages = [
  { id: "P1-home", file: "P1/index.html" },
  { id: "P1-report", file: "P1/report.html?q=BRAF%20V600E" },
  { id: "P2-home", file: "P2/index.html" },
  { id: "P2-report", file: "P2/report.html?q=BRAF%20V600E" },
];

const browser = await chromium.launch({ headless: true });
const context = await browser.newContext({
  viewport: { width: 1440, height: 900 },
  deviceScaleFactor: 1,
});
const page = await context.newPage();

for (const p of pages) {
  const url = pathToFileURL(path.join(root, p.file.split("?")[0])).href + (p.file.includes("?") ? "?" + p.file.split("?")[1] : "");
  await page.goto(url, { waitUntil: "load" });
  await page.waitForTimeout(400);
  for (const theme of ["light", "dark"]) {
    await page.evaluate((t) => document.documentElement.setAttribute("data-theme", t), theme);
    await page.waitForTimeout(150);
    const out = path.join(root, round, `${p.id}-${theme}.png`);
    fs.mkdirSync(path.dirname(out), { recursive: true });
    await page.screenshot({ path: out, fullPage: false });
    console.log("saved", out);
  }
}

await browser.close();
