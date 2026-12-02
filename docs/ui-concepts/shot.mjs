import { chromium } from "playwright";
import { pathToFileURL } from "url";
import path from "path";
import { fileURLToPath } from "url";

const root = path.dirname(fileURLToPath(import.meta.url));
const pages = [
  ["A", "index.html", "home"],
  ["A", "report.html", "report"],
  ["B", "index.html", "home"],
  ["B", "report.html", "report"],
  ["C", "index.html", "home"],
  ["C", "report.html", "report"],
];
const keys = { A: "lf-a-theme", B: "lf-b-theme", C: "lf-c-theme" };

const browser = await chromium.launch();
for (const [concept, file, name] of pages) {
  for (const theme of ["light", "dark"]) {
    const context = await browser.newContext({
      viewport: { width: 1440, height: 900 },
      deviceScaleFactor: 1,
      colorScheme: theme,
    });
    await context.addInitScript(
      ({ key, theme }) => {
        localStorage.setItem(key, theme);
      },
      { key: keys[concept], theme }
    );
    const page = await context.newPage();
    const url = pathToFileURL(path.join(root, concept, file)).href;
    await page.goto(url, { waitUntil: "networkidle" });
    await page.evaluate(() => document.fonts.ready);
    await page.waitForTimeout(1400);
    const out = path.join(root, concept, `${name}-${theme}.png`);
    await page.screenshot({ path: out, fullPage: false });
    console.log("wrote", out);
    await context.close();
  }
}
await browser.close();
