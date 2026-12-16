import { chromium } from "playwright";
import { mkdirSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const round = process.env.LANDFALL_B1_ROUND || "r1";
const out = path.resolve(root, `../docs/ui-checkpoints/b1/${round}`);
mkdirSync(out, { recursive: true });

const base = process.env.LANDFALL_SHOT_URL || "http://127.0.0.1:4174/";
const sizes = [
  { name: "1440", w: 1440, h: 900 },
  { name: "1920", w: 1920, h: 1080 },
];
const themes = ["dark", "light"];
const pages = [
  { id: "home", hash: "#/" },
  { id: "explore", hash: "#/explore" },
];
const homeScreens = ["screen-hero", "screen-preview", "screen-steps", "screen-metrics", "screen-trust"];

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
      await page.waitForTimeout(1200);
      await shot(`${round}-${p.id}-${theme}-${size.name}`);
    }
    if (size.name === "1440") {
      await page.goto(`${base}#/?theme=${theme}`, { waitUntil: "networkidle" });
      await page.waitForTimeout(800);
      for (const id of homeScreens) {
        const el = page.locator(`#${id}, [data-testid="home-preview"]`).first();
        if (id === "screen-preview") {
          const preview = page.locator("#screen-preview, [data-testid=home-preview]");
          if (await preview.count()) {
            await preview.first().scrollIntoViewIfNeeded();
            await page.waitForTimeout(250);
            await shot(`${round}-home-${id}-${theme}-${size.name}`);
          }
          continue;
        }
        if (await el.count()) {
          await el.first().scrollIntoViewIfNeeded();
          await page.waitForTimeout(250);
          await shot(`${round}-home-${id}-${theme}-${size.name}`);
        }
      }
    }
  }
}

await browser.close();
