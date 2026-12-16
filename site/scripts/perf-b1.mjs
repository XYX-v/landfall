import { chromium } from "playwright";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const base = process.env.LANDFALL_SHOT_URL || "http://127.0.0.1:4174/";
const out = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../docs/ui-checkpoints/b1/perf.md");
const browser = await chromium.launch();
const page = await browser.newPage({ viewport: { width: 1440, height: 900 } });
const lines = ["# B1 performance", "", `URL ${base}`, ""];

const t0 = Date.now();
await page.goto(`${base}#/`, { waitUntil: "domcontentloaded", timeout: 60000 });
const dcl = Date.now() - t0;
await page.waitForSelector("[data-testid=page-home]");
const homeReady = Date.now() - t0;
await page.waitForTimeout(400);
const interactive = Date.now() - t0;
lines.push(`- home_domcontentloaded_ms ${dcl}`);
lines.push(`- home_testid_ms ${homeReady}`);
lines.push(`- home_settle_ms ${interactive}`);

const t1 = Date.now();
await page.locator("[data-testid=example-EGFR-T790M]").click();
await page.waitForFunction(() => document.querySelector("[data-testid=protein-hero]")?.getAttribute("data-gene") === "EGFR");
const switchMs = Date.now() - t1;
lines.push(`- example_switch_egfr_ms ${switchMs}`);

await browser.close();
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.writeFileSync(out, `${lines.join("\n")}\n`);
console.log(lines.join("\n"));
