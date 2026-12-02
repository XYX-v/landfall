import { chromium } from "playwright";
import { mkdirSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const out = path.resolve(root, "../docs/ui-checkpoints/s1");
mkdirSync(out, { recursive: true });

const base = process.env.LANDFALL_SHOT_URL || "http://127.0.0.1:4174/";
const sizes = [
  { name: "1920", w: 1920, h: 1080 },
  { name: "1366", w: 1366, h: 768 },
];
const themes = ["dark", "light"];

const pages = [
  { id: "home", hash: "#/" },
  { id: "explore", hash: "#/explore" },
  { id: "v600e", hash: "#/m/BRAF/V600E" },
  { id: "t790m", hash: "#/m/EGFR/T790M" },
  { id: "t315i", hash: "#/m/ABL1/T315I" },
];

const chapters = ["identity", "isoform", "structure", "pocket", "chem", "evidence", "models"];

const browser = await chromium.launch();
const page = await browser.newPage();

async function shot(name) {
  const file = path.join(out, `${name}.png`);
  await page.screenshot({ path: file, fullPage: false });
  console.log(file);
}

for (const size of sizes) {
  await page.setViewportSize({ width: size.w, height: size.h });
  for (const theme of themes) {
    for (const p of pages) {
      const url = `${base}${p.hash}?theme=${theme}`;
      await page.goto(url, { waitUntil: "networkidle", timeout: 60000 });
      await page.waitForTimeout(600);
      await shot(`s1-${p.id}-${theme}-${size.name}`);
    }
    if (size.name === "1920" && theme === "dark") {
      await page.goto(`${base}#/?theme=dark`, { waitUntil: "networkidle" });
      for (const id of ["screen-mast", "screen-hero", "screen-steps", "screen-metrics", "screen-trust"]) {
        const el = page.locator(`#${id}`);
        if (await el.count()) {
          await el.first().scrollIntoViewIfNeeded();
          await page.waitForTimeout(250);
          await shot(`s1-home-${id}-dark-1920`);
        }
      }
      for (const mut of [
        ["v600e", "BRAF/V600E"],
        ["t790m", "EGFR/T790M"],
        ["t315i", "ABL1/T315I"],
      ]) {
        await page.goto(`${base}#/m/${mut[1]}?theme=dark`, { waitUntil: "networkidle" });
        await page.waitForTimeout(400);
        for (const ch of chapters) {
          const el = page.locator(`#ch-${ch}`);
          if (await el.count()) {
            await el.first().scrollIntoViewIfNeeded();
            await page.waitForTimeout(200);
            await shot(`s1-${mut[0]}-${ch}-dark-1920`);
          }
        }
      }
    }
  }
}

await browser.close();
