import { useMemo } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { fmt, fmtDelta } from "../lib/format";
import { Badge, Loading, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import type { ChemblImpact, DemoIndex } from "../lib/types";

type Hit = {
  gene: string;
  mutation: string;
  href: string;
  split?: string | null;
  impact: ChemblImpact;
};

function nameOf(impact: ChemblImpact): string {
  return String(impact.pref_name || impact.chembl_id || "").trim();
}

export function drugHits(index: DemoIndex | null | undefined, needle: string): Hit[] {
  const key = needle.trim().toUpperCase();
  if (!index || !key) return [];
  const out: Hit[] = [];
  for (const ex of index.l3_examples || []) {
    const gene = String(ex.symbol || "");
    const mutation = String(ex.mutation || "");
    for (const impact of ex.impacts || []) {
      const names = [impact.pref_name, impact.chembl_id].map((v) => String(v || "").toUpperCase());
      if (!names.includes(key)) continue;
      out.push({
        gene,
        mutation,
        href: `#/v/${gene}/${mutation}?sec=compounds`,
        split: ex.split ?? null,
        impact,
      });
    }
  }
  return out;
}

export function uniqueDrugs(index: DemoIndex | null | undefined): Array<{ name: string; chembl_id: string | null; n: number }> {
  const counts = new Map<string, { name: string; chembl_id: string | null; n: number }>();
  for (const ex of index?.l3_examples || []) {
    for (const impact of ex.impacts || []) {
      const name = nameOf(impact);
      if (!name) continue;
      const key = name.toUpperCase();
      const prev = counts.get(key);
      if (prev) prev.n += 1;
      else counts.set(key, { name, chembl_id: impact.chembl_id ?? null, n: 1 });
    }
  }
  return [...counts.values()].sort((a, b) => a.name.localeCompare(b.name));
}

export function DrugPage() {
  const route = useRoute();
  const { t, index } = useApp();
  const id = (route.segments[1] ?? "").trim();
  const hits = useMemo(() => drugHits(index, id), [index, id]);
  const catalog = useMemo(() => uniqueDrugs(index), [index]);

  if (!index) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }

  if (!id) {
    return (
      <div className="container page">
        <header className="data-hero">
          <LabStrip />
          <h1 className="display">{t("drug.catalog")}</h1>
          <p className="lede">{t("drug.catalogSub")}</p>
        </header>
        <ul className="course-list">
          {catalog.map((row) => (
            <li key={row.name}>
              <a className="course-card" href={`#/drug/${encodeURIComponent(row.name)}`}>
                <span className="mono">{row.name}</span>
                <span className="mono tiny muted">{row.chembl_id ?? "—"} · {row.n}</span>
              </a>
            </li>
          ))}
        </ul>
        <p className="lab-foot-disc" role="note">
          {t("footer.disclaimer")}
        </p>
      </div>
    );
  }

  return (
    <div className="container page">
      <header className="data-hero">
        <LabStrip />
        <nav className="crumb" aria-label="Breadcrumb">
          <a href="#/drug">{t("drug.catalog")}</a>
          <span className="crumb__sep" aria-hidden="true">›</span>
          <span className="mono">{id}</span>
        </nav>
        <h1 className="display">{id}</h1>
        <p className="lede">{t("drug.sub")}</p>
        <p>
          <a className="btn btn--ghost" href={`#/graph?drug=${encodeURIComponent(id)}`}>
            {t("drug.openGraph")}
          </a>
        </p>
      </header>
      <div className="table-wrap">
        <table className="mini-table">
          <thead>
            <tr>
              <th>{t("common.gene")}</th>
              <th>{t("gene.colMutation")}</th>
              <th>{t("variant.type")}</th>
              <th className="num">{t("variant.wtP")}</th>
              <th className="num">{t("variant.mutP")}</th>
              <th className="num">Δ</th>
              <th>{t("variant.drop")}</th>
              <th>{t("variant.colOrigin")}</th>
              <th>{t("drug.split")}</th>
              <th>{t("lab.col.open")}</th>
            </tr>
          </thead>
          <tbody>
            {hits.map((row, i) => (
              <tr key={`${row.href}-${row.impact.chembl_id ?? i}`}>
                <td className="mono">{row.gene}</td>
                <td className="mono">{row.mutation}</td>
                <td className="mono">{row.impact.standard_type ?? "—"}</td>
                <td className="num mono">{fmt(row.impact.wt_pchembl, 2)}</td>
                <td className="num mono">{fmt(row.impact.mut_pchembl, 2)}</td>
                <td className={`num mono ${(row.impact.delta_pchembl ?? 0) >= 1 ? "is-bad" : ""}`}>
                  {fmtDelta(row.impact.delta_pchembl, 2)}
                </td>
                <td>{row.impact.y === 1 ? <Badge tone="bad">≥10×</Badge> : <span className="muted">—</span>}</td>
                <td className="mono">{row.impact.source ?? "experiment"}</td>
                <td className="mono">{row.split || row.impact.split || "—"}</td>
                <td>
                  <a className="link-arrow" href={row.href}>
                    {t("action.open")}
                  </a>
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {!hits.length && <p className="muted">{t("drug.empty")}</p>}
      <p className="muted">{t("variant.pchemblNote")}</p>
      <p className="muted">{t("drug.yNote")}</p>
      <div className="source-foot">
        <SourceChip path="demo-data/index.json" field="l3_examples" />
      </div>
      <p className="lab-foot-disc" role="note">
        {t("footer.disclaimer")}
      </p>
    </div>
  );
}
