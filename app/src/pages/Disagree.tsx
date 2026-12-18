import { useMemo } from "react";
import { useApp } from "../lib/store";
import { useGene, useJson } from "../lib/data";
import { fmt } from "../lib/format";
import { SourceChip, Loading, cx } from "../components/ui";
import { disagreeRow, missingCounts } from "../lib/disagree";
import type { GraphPack } from "../lib/graph";
import type { GeneBundle } from "../lib/types";

function cell(v: number | null | undefined, digits = 3): string {
  if (v == null || !Number.isFinite(v)) return "—";
  return fmt(v, digits);
}

export function DisagreePage() {
  const { t } = useApp();
  const pack = useJson<GraphPack>("demo-data/graph.json");
  const braf = useGene("BRAF");
  const egfr = useGene("EGFR");
  const kras = useGene("KRAS");

  const rows = useMemo(() => {
    const genes: Record<string, GeneBundle | null> = {
      BRAF: braf.data,
      EGFR: egfr.data,
      KRAS: kras.data,
    };
    return (pack.data?.rows ?? []).map((g) => disagreeRow(g, genes[g.gene] ?? null));
  }, [pack.data, braf.data, egfr.data, kras.data]);

  if (pack.loading || braf.loading || egfr.loading || kras.loading) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }

  const counts = missingCounts(rows);
  const gnnRows = rows.filter((r) => !r.missing.gnn);
  const amPresent = counts.n - counts.am;
  const pocketPresent = counts.n - counts.pocket;

  return (
    <div className="container page lock-page">
      <header className="lock-hero">
        <span className="eyebrow">{t("disagree.title")}</span>
        <h1 className="display">{t("disagree.headline")}</h1>
        <p className="lede">{t("disagree.lede")}</p>
        <dl className="disagree-stats">
          <div>
            <dt>GNN</dt>
            <dd className="mono">
              {counts.gnnPresent}/{counts.n}
            </dd>
          </div>
          <div>
            <dt>AM</dt>
            <dd className="mono">
              {amPresent}/{counts.n}
            </dd>
          </div>
          <div>
            <dt>{t("disagree.colPocket")}</dt>
            <dd className="mono">
              {pocketPresent}/{counts.n}
            </dd>
          </div>
        </dl>
      </header>

      <section className="lock-defs">
        <h2>{t("disagree.rolesTitle")}</h2>
        <dl className="lock-defs-grid">
          <div>
            <dt>L1 GBDT</dt>
            <dd>{t("disagree.roleGbdt")}</dd>
          </div>
          <div>
            <dt>GNN</dt>
            <dd>{t("disagree.roleGnn")}</dd>
          </div>
          <div>
            <dt>AM</dt>
            <dd>{t("disagree.roleAm")}</dd>
          </div>
          <div>
            <dt>{t("disagree.colPocket")}</dt>
            <dd>{t("disagree.rolePocket")}</dd>
          </div>
        </dl>
        <p className="notice notice--amber">{t("disagree.noScatter")}</p>
      </section>

      {gnnRows.length > 0 && (
        <section className="lock-split">
          <h2>{t("disagree.threeTitle")}</h2>
          <p className="muted">{t("disagree.threeNote")}</p>
          <div className="table-scroll">
            <table className="data-table">
              <thead>
                <tr>
                  <th>{t("disagree.colQuery")}</th>
                  <th className="num">L1 evo GBDT</th>
                  <th className="num">p_gnn</th>
                  <th>origin</th>
                </tr>
              </thead>
              <tbody>
                {gnnRows.map((r) => (
                  <tr key={r.query}>
                    <td>
                      <a href={r.href} className="mono">
                        {r.query}
                      </a>
                    </td>
                    <td className="num mono">{cell(r.l1)}</td>
                    <td className="num mono">{cell(r.gnn)}</td>
                    <td className="mono">{r.gnnOrigin ?? "—"}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </section>
      )}

      <div className="table-scroll">
        <table className="data-table disagree-table">
          <thead>
            <tr>
              <th>{t("disagree.colQuery")}</th>
              <th className="num">L1 GBDT</th>
              <th className="num">GNN</th>
              <th className="num">AM</th>
              <th>{t("disagree.colPocket")}</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((r) => (
              <tr key={r.query}>
                <td>
                  <a href={r.href} className="mono">
                    {r.query}
                  </a>
                </td>
                <td className="num mono">{cell(r.l1)}</td>
                <td className={cx("num mono", r.missing.gnn && "is-missing")}>{cell(r.gnn)}</td>
                <td className={cx("num mono", r.missing.am && "is-missing")}>{cell(r.am)}</td>
                <td className={cx("mono", r.missing.pocket && "is-missing")}>
                  {r.missing.pocket
                    ? "—"
                    : `${r.inPocket ? t("variant.pocketIn") : t("variant.pocketOut")} · ${cell(r.pocketDist, 2)} Å`}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      <div className="source-foot">
        <SourceChip path="demo-data/graph.json" field="rows[].l1 / am / ligand_dist" />
        <SourceChip path="demo-data/genes/BRAF.json" field="models.l1.at_query.p_gnn" />
        <SourceChip path="demo-data/genes/EGFR.json" field="models.l1.at_query.p_gnn" />
        <SourceChip path="demo-data/genes/KRAS.json" field="models.l1.at_query.p_gnn" />
      </div>
    </div>
  );
}
