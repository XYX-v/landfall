import { useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { useJson } from "../lib/data";
import { fmt, fmtInt } from "../lib/format";
import { Badge, Loading, SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import { CalibrationChart } from "../components/Charts";

type PerGene = { group: string; n: number; n_pos: number; n_neg: number; auroc: number; auprc: number };
type L1File = {
  model_version: string;
  frozen_test_use_count: number;
  test: { n: number; auroc: number; auprc: number };
  test_ci: { auroc_ci: [number, number]; auprc_ci: [number, number] };
  per_gene: PerGene[];
  note?: string;
};

const FAILURES = [
  { href: "#/v/EGFR/T790M", query: "EGFR T790M", whyKey: "audit.fail.t790m" as const, source: "demo-data/catalog.json" },
  { href: "#/v/KRAS/G12D", query: "KRAS G12D", whyKey: "audit.fail.g12d" as const, source: "demo-data/catalog.json" },
  { href: "#/v/BRCA2/M1V", query: "BRCA2 M1V", whyKey: "audit.fail.brca2" as const, source: "demo-data/catalog.json" },
  { href: "#/models", query: "L2 centre hit 0/32", whyKey: "audit.fail.l2" as const, source: "results/l2_pocket_summary.json" },
  { href: "#/models", query: "L3 GBDT vs volume rule", whyKey: "audit.fail.l3" as const, source: "results/models/l3/metrics.json" },
];

export function AuditPage() {
  const { t, meta } = useApp();
  const l1file = useJson<L1File>("reference/results/l1_evo_test.json");
  const star1 = useJson<{
    n_scored: number;
    n_test_symbols: number;
    official_test_used: boolean;
    gbdt: { auroc: number; auprc: number; n: number };
    alphamissense: { auroc: number; auprc: number };
    note?: string;
  }>("reference/results/l1_evo_star1_external.json");
  const [q, setQ] = useState("");
  const [sortKey, setSortKey] = useState<"group" | "n" | "auroc" | "auprc">("auroc");

  const genes = useMemo(() => {
    const list = [...(l1file.data?.per_gene ?? [])];
    const needle = q.trim().toLowerCase();
    const filtered = needle ? list.filter((row) => row.group.toLowerCase().includes(needle)) : list;
    const dir = sortKey === "group" ? 1 : -1;
    return filtered.sort((a, b) => {
      const av = a[sortKey];
      const bv = b[sortKey];
      if (typeof av === "string" && typeof bv === "string") return av.localeCompare(bv);
      return ((av as number) - (bv as number)) * dir;
    });
  }, [l1file.data, q, sortKey]);

  if (!meta) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }

  const l1 = meta.l1;
  const l2 = meta.l2;
  const l3 = meta.l3;

  return (
    <div className="container page audit-page">
      <header className="data-hero">
        <LabStrip />
        <h1 className="display">{t("audit.title")}</h1>
        <p className="lede">{t("audit.sub")}</p>
        <p className="muted">{t("audit.notNew")}</p>
      </header>

      <div className="metric-row">
        <div className="metric">
          <span className="metric__label">L1 frozen uses</span>
          <span className="metric__value mono">{l1.test.use_count}×</span>
          <span className="metric__ci">
            AUROC {fmt(l1.test.auroc, 4)} · CI {fmt(l1.test.ci.auroc_ci[0], 3)}–{fmt(l1.test.ci.auroc_ci[1], 3)}
          </span>
        </div>
        <div className="metric">
          <span className="metric__label">L2 frozen uses</span>
          <span className="metric__value mono">{l2.test.use_count}×</span>
          <span className="metric__ci">
            AUPRC {fmt(l2.test.auprc, 4)} · CI {fmt(l2.test.ci.auprc_ci[0], 3)}–{fmt(l2.test.ci.auprc_ci[1], 3)}
          </span>
        </div>
        <div className="metric">
          <span className="metric__label">L3 product</span>
          <span className="metric__value mono">volume rule</span>
          <span className="metric__ci">
            {fmt(l3.target.rule.auprc, 3)} vs GBDT {fmt(l3.target.gbdt?.auprc, 3)}
          </span>
        </div>
      </div>
      <p className="muted">{t("audit.l1BelowAm")}</p>
      <div className="source-foot">
        <SourceChip path="results/l1_evo_test.json" field="frozen_test_use_count" />
        <SourceChip path="results/l2_v5_test.json" field="frozen_test_use_count" />
        <SourceChip path="results/models/l3/metrics.json" field="test.models" />
      </div>

      <section className="model-section">
        <SectionHead title={t("audit.perGene")} sub={t("audit.perGeneSub")} />
        <div className="lab-filters">
          <input className="lab-search" value={q} onChange={(e) => setQ(e.target.value)} placeholder={t("common.gene")} />
          {(["group", "n", "auroc", "auprc"] as const).map((key) => (
            <button key={key} type="button" className={sortKey === key ? "chip is-on" : "chip"} onClick={() => setSortKey(key)}>
              {key}
            </button>
          ))}
        </div>
        <div className="table-wrap">
          <table className="mini-table">
            <thead>
              <tr>
                <th>gene</th>
                <th className="num">n</th>
                <th className="num">pos</th>
                <th className="num">AUROC</th>
                <th className="num">AUPRC</th>
              </tr>
            </thead>
            <tbody>
              {genes.map((row) => (
                <tr key={row.group}>
                  <td className="mono">{row.group}</td>
                  <td className="num mono">{fmtInt(row.n)}</td>
                  <td className="num mono">{fmtInt(row.n_pos)}</td>
                  <td className="num mono">{fmt(row.auroc, 3)}</td>
                  <td className="num mono">{fmt(row.auprc, 3)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <SourceChip path="results/l1_evo_test.json" field="per_gene" />
      </section>

      <section className="model-section">
        <SectionHead title={t("models.l1Cal")} />
        <CalibrationChart bins={l1.curves.calibration} />
        <p className="muted mono">Brier {fmt(l1.curves.brier, 4)}</p>
        <SourceChip path={l1.curves.source} field="calibration / brier" />
      </section>

      <section className="model-section">
        <SectionHead title={t("audit.star1")} sub={t("audit.star1Sub")} />
        <div className="metric-row">
          <div className="metric">
            <span className="metric__label">l1-evo-0.1 AUROC</span>
            <span className="metric__value mono">{fmt(star1.data?.gbdt.auroc ?? l1.star1.auroc, 4)}</span>
            <span className="metric__ci">AUPRC {fmt(star1.data?.gbdt.auprc ?? l1.star1.auprc, 4)}</span>
          </div>
          <div className="metric">
            <span className="metric__label">AlphaMissense AUROC</span>
            <span className="metric__value mono">{fmt(star1.data?.alphamissense.auroc ?? l1.star1.am_auroc, 4)}</span>
            <span className="metric__ci">AUPRC {fmt(star1.data?.alphamissense.auprc ?? l1.star1.am_auprc, 4)}</span>
          </div>
          <div className="metric">
            <span className="metric__label">n scored</span>
            <span className="metric__value mono">{fmtInt(star1.data?.n_scored ?? l1.star1.n)}</span>
            <span className="metric__ci">
              {star1.data?.n_test_symbols ?? 33} genes · official_test_used {String(star1.data?.official_test_used ?? false)}
            </span>
          </div>
        </div>
        <p className="muted">{t("audit.star1Note")}</p>
        <SourceChip path="results/l1_evo_star1_external.json" field="gbdt / alphamissense" />
      </section>

      <section className="model-section">
        <SectionHead title={t("audit.l2ext")} sub={t("audit.l2extSub")} />
        <div className="metric-row">
          <div className="metric">
            <span className="metric__label">external AUPRC</span>
            <span className="metric__value mono">{fmt(l2.external.auprc, 4)}</span>
            <span className="metric__ci">
              CI {fmt(l2.external.ci?.auprc?.[0], 3)}–{fmt(l2.external.ci?.auprc?.[1], 3)} · {l2.external.n_proteins} proteins
            </span>
          </div>
          <div className="metric">
            <span className="metric__label">frozen 32</span>
            <span className="metric__value mono">{fmt(l2.test.auprc, 4)}</span>
            <span className="metric__ci">0/{l2.pocket?.n_proteins ?? 32} centre hit</span>
          </div>
        </div>
        <SourceChip path={l2.external.source} field="models['l2-evo-0.3']" />
      </section>

      <section className="model-section">
        <SectionHead title={t("audit.failures")} sub={t("audit.failuresSub")} />
        <ul className="course-list">
          {FAILURES.map((item) => (
            <li key={item.query}>
              <a className="course-card" href={item.href}>
                <span className="mono">{item.query}</span>
                <span>{t(item.whyKey)}</span>
                <span className="mono tiny muted">{item.source}</span>
              </a>
            </li>
          ))}
        </ul>
      </section>

      <section className="model-section">
        <SectionHead title={t("audit.domain")} />
        <p>{t("audit.esm")}</p>
        <p>{t("audit.strata")}</p>
        <p>{t("audit.panel")}</p>
        <Badge tone="line">{t("audit.noUpload")}</Badge>
      </section>
      <p className="lab-foot-disc" role="note">
        {t("footer.disclaimer")}
      </p>
    </div>
  );
}
