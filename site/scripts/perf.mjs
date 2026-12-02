import { chromium } from "playwright";

const base = process.env.LANDFALL_SHOT_URL || "http://127.0.0.1:4174/";
const browser = await chromium.launch();
const page = await browser.newPage({ viewport: { width: 1920, height: 1080 } });

const t0 = Date.now();
await page.goto(`${base}#/`, { waitUntil: "domcontentloaded", timeout: 60000 });
const dcl = Date.now() - t0;
await page.waitForSelector("[data-testid=page-home]");
const homeReady = Date.now() - t0;
const nav = await page.evaluate(() => {
  const n = performance.getEntriesByType("navigation")[0];
  if (!n) return null;
  return {
    domContentLoaded: Math.round(n.domContentLoadedEventEnd),
    load: Math.round(n.loadEventEnd),
    transferSize: n.transferSize,
  };
});
console.log("home_domcontentloaded_ms", dcl);
console.log("home_testid_ms", homeReady);
console.log("navigation", JSON.stringify(nav));

await page.goto(`${base}#/m/BRAF/V600E`, { waitUntil: "domcontentloaded", timeout: 60000 });
await page.waitForSelector("[data-testid=page-report]");
const t1 = Date.now();
await page.locator("[data-testid=chapter-nav] button").nth(3).click();
await page.waitForFunction(() => {
  const el = document.getElementById("ch-pocket");
  return el && el.getBoundingClientRect().top < 800;
});
console.log("chapter_nav_pocket_ms", Date.now() - t1);

const t2 = Date.now();
await page.locator("[data-testid=isoform-ENST00000496384]").click();
await page.waitForFunction(() => document.querySelector("[data-testid=view-track]")?.getAttribute("data-transcript") === "ENST00000496384");
console.log("isoform_switch_track_ms", Date.now() - t2);

await browser.close();
