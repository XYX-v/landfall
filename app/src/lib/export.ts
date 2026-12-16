import type { Consequence, QueryRecord, Transcript, CoordLock } from "./types";

export type Session = {
  schema: "landfall.session.v1";
  generated_at: string;
  language: "zh" | "en";
  app: { name: "Landfall"; version: string; research_only: true };
  variant: {
    gene: string;
    mutation: string;
    query: string;
    status: string;
    coordinates: CoordLock | null;
    transcript: {
      id: string;
      mane: boolean;
      protein_id: string | null;
      protein_length: number;
      matches_uniprot: boolean;
    };
    consequence: Consequence | null;
  };
  scores: {
    l1: { model: string; value: number | null; wt: string | null; alt: string | null; position: number | null; origin: string | null; source: string };
    l2: { model: string; value: number | null; position: number | null; missing: boolean; source: string };
    alphamissense: { value: number | null; class: string | null; source: string } | null;
    clinvar: Array<{ id: string; significance: string | null; stars: number | null }>;
    gnomad: { af: number | null; ac: number | null; an: number | null; source: string } | null;
  };
  compounds: {
    source: string;
    impacts: Array<{
      chembl_id: string | null;
      name: string | null;
      mutation: string | null;
      type: string | null;
      wt_pchembl: number | null;
      mut_pchembl: number | null;
      delta_pchembl: number | null;
      drop10: boolean;
      origin: string;
      predictor: string | null;
    }>;
  };
  structure: {
    alphafold: string | null;
    experimental_pdb: string | null;
    lock: string | null;
    pocket_distance_A: number | null;
    pocket_label: string | null;
  };
  sources: string[];
};

export function download(filename: string, text: string, mime: string) {
  const blob = new Blob([text], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 1500);
}

export function safeName(session: Session): string {
  return `landfall_${session.variant.gene}_${session.variant.mutation}_${session.variant.transcript.id}`.replace(/[^A-Za-z0-9_.-]/g, "_");
}

export function sessionJson(session: Session): string {
  return JSON.stringify(session, null, 2);
}

export function sessionCsv(session: Session): string {
  const rows: Array<[string, string, string, string]> = [];
  const add = (section: string, field: string, value: unknown, source: string) => {
    rows.push([section, field, value === null || value === undefined ? "未写入" : String(value), source]);
  };
  const v = session.variant;
  add("variant", "gene", v.gene, "demo-data/queries.json");
  add("variant", "mutation", v.mutation, "demo-data/queries.json");
  add("variant", "coordinates.genome", v.coordinates?.genome, "queries.json");
  add("variant", "coordinates.cdna", v.coordinates?.cdna, "queries.json");
  add("variant", "coordinates.uniprot", v.coordinates?.uniprot, "queries.json");
  add("variant", "coordinates.structure", v.coordinates?.structure, "queries.json");
  add("variant", "transcript", v.transcript.id, "demo-data/genes/" + v.gene + ".json");
  add("variant", "transcript.mane", v.transcript.mane, "transcripts[]");
  add("variant", "transcript.protein_length", v.transcript.protein_length, "transcripts[]");
  add("variant", "transcript.matches_uniprot", v.transcript.matches_uniprot, "transcripts[]");
  add("consequence", "hgvs_c", v.consequence?.hgvs_c, "queries.json");
  add("consequence", "hgvs_p", v.consequence?.hgvs_p, "queries.json");
  add("consequence", "so_term", v.consequence?.so_term, "queries.json");
  add("consequence", "protein_pos", v.consequence?.protein_pos, "queries.json");
  add("score", "L1", session.scores.l1.value, session.scores.l1.source);
  add("score", "L2", session.scores.l2.value, session.scores.l2.source);
  add("score", "AlphaMissense", session.scores.alphamissense?.value, session.scores.alphamissense?.source ?? "");
  for (const cv of session.scores.clinvar) add("evidence", `ClinVar:${cv.id}`, `${cv.significance} (${cv.stars}★)`, "queries.json");
  if (session.scores.gnomad) add("evidence", "gnomAD AF", session.scores.gnomad.af, session.scores.gnomad.source);
  for (const im of session.compounds.impacts) {
    add("compound", im.chembl_id ?? "", `${im.type} Δ=${im.delta_pchembl} y=${im.drop10 ? 1 : 0}`, session.compounds.source);
  }
  const esc = (x: string) => `"${x.replaceAll('"', '""')}"`;
  return ["section,field,value,source", ...rows.map((r) => r.map(esc).join(","))].join("\n") + "\n";
}

const esc = (s: string) =>
  s.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;").replaceAll('"', "&quot;");

export function sessionHtml(session: Session): string {
  const v = session.variant;
  const s = session.scores;
  const impacts = session.compounds.impacts;
  const num = (x: number | null | undefined, d = 3) => (x === null || x === undefined ? "未写入 / not recorded" : x.toFixed(d));
  const row = (k: string, val: string, src: string) =>
    `<tr><th>${esc(k)}</th><td>${esc(val)}</td><td class="src">${esc(src)}</td></tr>`;
  return `<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Landfall · ${esc(v.gene)} ${esc(v.mutation)}</title>
<style>
:root{color-scheme:light}body{font:15px/1.6 -apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,"Noto Sans SC",sans-serif;color:#17181b;background:#f4f1e9;margin:0;padding:48px 24px}
main{max-width:920px;margin:0 auto;background:#fff;border:1px solid #ddd8cc;padding:48px}
h1{font-size:38px;letter-spacing:-.02em;margin:0 0 4px}h2{font-size:18px;margin:38px 0 12px;border-bottom:1px solid #e5e0d5;padding-bottom:8px}
.sub{color:#6b6a63;font-family:ui-monospace,Consolas,monospace;font-size:12px;letter-spacing:.08em;text-transform:uppercase}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:7px 8px;border-bottom:1px solid #eee9de;vertical-align:top}
th{font-weight:600;color:#444}td.src,code{font-family:ui-monospace,Consolas,monospace;font-size:11px;color:#777}
.badge{display:inline-block;border:1px solid #d8422a;color:#d8422a;padding:2px 8px;font-size:11px;margin-right:6px;letter-spacing:.06em}
.note{margin-top:36px;padding-top:16px;border-top:1px solid #e5e0d5;color:#6b6a63;font-size:12px}
.grid{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin:18px 0}.kpi{border:1px solid #e5e0d5;padding:12px}
.kpi b{display:block;font-size:24px;font-family:ui-monospace,Consolas,monospace}.kpi span{font-size:11px;color:#6b6a63}
@media print{body{background:#fff;padding:0}main{border:0;padding:24px}}
</style></head><body><main>
<div class="sub">Landfall · investigation session · research/teaching only</div>
<h1>${esc(v.gene)} ${esc(v.mutation)}</h1>
<p class="sub">${esc(v.query)} · ${esc(v.transcript.id)}${v.transcript.mane ? " · MANE" : ""} · exported ${esc(session.generated_at)}</p>
<div class="grid">
<div class="kpi"><b>${num(s.l1.value)}</b><span>L1 pathogenicity · ${esc(s.l1.model)}</span></div>
<div class="kpi"><b>${num(s.l2.value)}</b><span>L2 binding residue · ${esc(s.l2.model)}</span></div>
<div class="kpi"><b>${s.alphamissense?.value === null || s.alphamissense?.value === undefined ? "—" : num(s.alphamissense.value)}</b><span>AlphaMissense · external</span></div>
</div>
<h2>Coordinates</h2><table>
${row("Genome", v.coordinates?.genome ?? "未写入", "queries.json")}
${row("cDNA", v.coordinates?.cdna ?? "未写入", "queries.json")}
${row("UniProt", v.coordinates?.uniprot ?? "未写入", "queries.json")}
${row("Structure", v.coordinates?.structure ?? "未写入", "queries.json")}
${row("Consequence", v.consequence?.so_term ?? "未写入", "queries.json")}
${row("Protein position", v.consequence?.protein_pos === null || v.consequence?.protein_pos === undefined ? "未写入" : String(v.consequence.protein_pos), "queries.json")}
${row("Transcript matches UniProt", v.transcript.matches_uniprot ? "yes" : "no", "genes/" + v.gene + ".json")}
</table>
<h2>Evidence</h2><table>
${s.clinvar.length ? s.clinvar.map((c) => row(`ClinVar ${c.id}`, `${c.significance ?? "—"} · ${c.stars ?? "—"}★`, "queries.json")).join("") : row("ClinVar", "未写入", "queries.json")}
${s.gnomad ? row("gnomAD AF", String(s.gnomad.af ?? "未写入"), s.gnomad.source) : row("gnomAD", "未写入", "queries.json")}
${row("Structure", session.structure.experimental_pdb ? `experimental ${session.structure.experimental_pdb}` : session.structure.alphafold ?? "未写入", "structures/" + v.gene + ".json")}
${row("Pocket distance", session.structure.pocket_distance_A === null ? "未写入" : `${session.structure.pocket_distance_A} Å`, "genes/" + v.gene + ".json")}
</table>
<h2>ChEMBL expected impact</h2><table><thead><tr><th>Compound</th><th>Type</th><th>WT</th><th>Mutant</th><th>Δ</th><th>≥10×</th><th>Origin</th><th>Source</th></tr></thead><tbody>
${impacts.length ? impacts.map((i) => `<tr><td>${esc(i.name ?? i.chembl_id ?? "—")}</td><td>${esc(i.type ?? "—")}</td><td>${num(i.wt_pchembl, 2)}</td><td>${num(i.mut_pchembl, 2)}</td><td>${num(i.delta_pchembl, 2)}</td><td>${i.drop10 ? "yes" : "no"}</td><td>${esc(i.origin)}</td><td class="src">${esc(session.compounds.source)}</td></tr>`).join("") : `<tr><td colspan="8">未写入</td></tr>`}
</tbody></table>
<h2>Sources</h2><ul>${session.sources.map((x) => `<li><code>${esc(x)}</code></li>`).join("")}</ul>
<p class="note">仅用于研究与教学，不用于临床决策。Research and teaching use only. Not for clinical decisions.<br>
L1 and AlphaMissense are reported separately and are never summed. L2 ranks residues and does not predict pocket coordinates. L3 does not predict clinical resistance. Missing values stay missing, never 0.</p>
</main></body></html>`;
}

export function sessionScript(session: Session): string {
  const json = JSON.stringify(session);
  const b64 = btoa(unescape(encodeURIComponent(json)));
  return `#!/usr/bin/env bash
# Landfall session replay — ${session.variant.gene} ${session.variant.mutation}
# Replays the JSON fields shown in the exported session. It does NOT rerun models,
# re-annotate the variant, or fetch anything from the network.
set -euo pipefail
DATA='${b64}'
if command -v python3 >/dev/null 2>&1; then PY=python3; else PY=python; fi
"$PY" - "$DATA" <<'PY'
import base64, json, sys
s = json.loads(base64.b64decode(sys.argv[1]))
v, sc = s["variant"], s["scores"]
print(f"Landfall session {v['gene']} {v['mutation']}  ({v['transcript']['id']})")
print(f"  genome      : {v['coordinates']['genome']}")
print(f"  cDNA        : {v['coordinates']['cdna']}")
print(f"  UniProt     : {v['coordinates']['uniprot']}")
print(f"  structure   : {v['coordinates']['structure']}")
print(f"  consequence : {(v['consequence'] or {}).get('so_term')}")
print(f"  L1          : {sc['l1']['value']}  [{sc['l1']['source']}]")
print(f"  L2          : {sc['l2']['value']}  [{sc['l2']['source']}]")
am = sc.get('alphamissense')
print(f"  AlphaMissense: {am['value'] if am else 'not recorded'}")
print(f"  ChEMBL impacts: {len(s['compounds']['impacts'])}  [{s['compounds']['source']}]")
print("  sources:")
for x in s['sources']:
    print(f"    - {x}")
print()
print("Research/teaching use only. Not for clinical decisions.")
PY
`;
}
