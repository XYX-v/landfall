import type { DemoBundle, DemoQuery } from "./types";
import { findQuery } from "./select";
import type { Layout, PendingVariant } from "../store/workspace";

export function buildSession(args: {
  demo: DemoBundle | null;
  pinned: PendingVariant[];
  activeQuery: string | null;
  layout: Layout;
  lang: string;
}): Record<string, unknown> {
  const queries = args.pinned.map((pin) => {
    const doc: DemoQuery | undefined = args.demo ? findQuery(args.demo.queries, pin.query) : undefined;
    return {
      query: pin.query,
      status: pin.status,
      gene: doc?.gene ?? null,
      coord_lock: doc?.coord_lock ?? null,
      mapping_note: doc?.mapping_note ?? null,
      clinvar_at_site: doc?.clinvar_at_site ?? [],
      gnomad_at_site: doc?.gnomad_at_site
        ? {
            variant_id: doc.gnomad_at_site.variant_id,
            dataset: doc.gnomad_at_site.dataset,
            found: doc.gnomad_at_site.found,
            error: doc.gnomad_at_site.error ?? null,
            chosen: doc.gnomad_at_site.chosen ?? null,
          }
        : null,
    };
  });
  return {
    format: "landfall.session.v1",
    disclaimer: "Research and teaching only. Not for clinical decisions.",
    lang: args.lang,
    active_query: args.activeQuery,
    layout: args.layout,
    index: args.demo
      ? {
          assembly: args.demo.index.assembly,
          built_at: args.demo.index.built_at,
          chembl_release: args.demo.index.chembl_release ?? null,
          l3_gate: args.demo.index.l3_gate ?? null,
        }
      : null,
    queries,
  };
}

export function sessionFilename(ext = "json"): string {
  return `landfall-session.${ext}`;
}

function download(name: string, body: string, type: string) {
  const blob = new Blob([body], { type });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  a.click();
  URL.revokeObjectURL(url);
}

function molstarCapture(): { status: "exported" | "unverified"; reason: string; png?: string } {
  if (typeof document === "undefined") return { status: "unverified", reason: "no document" };
  const canvas = document.querySelector("canvas");
  if (!(canvas instanceof HTMLCanvasElement)) return { status: "unverified", reason: "no canvas" };
  try {
    const png = canvas.toDataURL("image/png");
    if (!png || png.length < 1000) return { status: "unverified", reason: "canvas too small" };
    return { status: "exported", reason: "canvas png", png };
  } catch (err) {
    return { status: "unverified", reason: err instanceof Error ? err.message : "canvas export failed" };
  }
}

export function downloadSession(payload: Record<string, unknown>, kind: "json" | "html" | "csv" | "sh") {
  const shot = molstarCapture();
  const withShot = { ...payload, molstar: { status: shot.status, reason: shot.reason } };
  if (kind === "json") {
    download(sessionFilename("json"), JSON.stringify(withShot, null, 2), "application/json");
    if (shot.png) {
      const a = document.createElement("a");
      a.href = shot.png;
      a.download = "landfall-molstar.png";
      a.click();
    }
    return;
  }
  if (kind === "csv") {
    const queries = (payload.queries as Array<Record<string, unknown>> | undefined) ?? [];
    const lines = ["query,status,gene,genome,cdna,uniprot,structure"];
    for (const row of queries) {
      const lock = (row.coord_lock as Record<string, unknown> | null) ?? {};
      const cells = [row.query, row.status, row.gene, lock.genome, lock.cdna, lock.uniprot, lock.structure].map((cell) =>
        `"${String(cell ?? "").replaceAll('"', '""')}"`,
      );
      lines.push(cells.join(","));
    }
    download(sessionFilename("csv"), `${lines.join("\n")}\n`, "text/csv");
    return;
  }
  if (kind === "html") {
    const html = `<!doctype html><meta charset="utf-8"><title>Landfall session</title><pre>${JSON.stringify(
      payload,
      null,
      2,
    )
      .replaceAll("&", "&amp;")
      .replaceAll("<", "&lt;")}</pre>`;
    download(sessionFilename("html"), html, "text/html");
    return;
  }
  const sh = [
    "#!/bin/sh",
    "# Recompute is not run here. This file records the session that was exported.",
    "# Mol* camera is copied from the live canvas when one is on the page.",
    `# molstar_status=${shot.status}`,
    `python -c "import json,sys; json.load(open(sys.argv[1],encoding='utf-8'))" landfall-session.json`,
    "echo session_json_parsed",
  ].join("\n");
  download("reproduce.sh", `${sh}\n`, "text/x-shellscript");
}
