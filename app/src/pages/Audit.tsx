import { useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { useJson } from "../lib/data";
import { fmt, fmtInt, fmtStars } from "../lib/format";
import { findQuery } from "../lib/query";
import { Badge, Loading, SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import { CalibrationChart } from "../components/Charts";
import { ScoreStrip } from "../instrument/ScoreStrip";
import type { QueryRecord } from "../lib/types";

type PerGene = { group: string; n: number; n_pos: number; n_neg: number; auroc: number; auprc: number };
type L1File = {
  model_version: string;
  frozen_test_use_count: number;
  test: { n: number; auroc: number; auprc: number };
  test_ci: { auroc_ci: [number, number]; auprc_ci: [number, number] };
  per_gene: PerGene[];
  note?: string;
};

function amCell(q: QueryRecord | null): string {
  const am = q?.alphamissense_at_site;
  if (!am || am.found === false || am.am_pathogenicity == null) return "—";
  return fmt(am.am_pathogenicity, 3);
}

function clinvarCell(q: QueryRecord | null): string {
  const row = q?.clinvar_at_site?.[0];
  if (!row) return "—";
  return `${row.clnsig ?? "ClinVar"} ${fmtStars(row.stars)}`;
}

export function AuditPage() {
  const { t, meta, queries } = useApp();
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

      <section className="model-section">
        <SectionHead title={t("audit.failures")} sub={t("audit.failuresSub")} />
        <div className="audit-fails">
          {(() => {
            const t790m = findQuery(queries, "EGFR", "T790M");
            const g12d = findQuery(queries, "KRAS", "G12D");
            const g12c = findQuery(queries, "KRAS", "G12C");
            const brca2 = findQuery(queries, "BRCA2", "M1V");
            return (
              <>
                <article className="audit-fail">
                  <a className="audit-fail__head" href="#/v/EGFR/T790M?sec=models">
                    <span className="mono">EGFR T790M</span>
                    <span>{t("audit.fail.t790m")}</span>
                  </a>
                  <div className="inline-scores">
                    <ScoreStrip
                      label="EGFR T790M"
                      items={[
                        { label: "AM", value: amCell(t790m) },
                        { label: "ClinVar", value: clinvarCell(t790m) },
                      ]}
                    />
                  </div>
                  <SourceChip path="demo-data/catalog.json" field="alphamissense_at_site" />
                </article>
                <article className="audit-fail">
                  <a className="audit-fail__head" href="#/v/KRAS/G12D?sec=models">
                    <span className="mono">KRAS G12D vs G12C</span>
                    <span>{t("audit.fail.g12d")}</span>
                  </a>
                  <div className="inline-scores">
                    <ScoreStrip
                      label="KRAS G12D vs G12C"
                      items={[
                        { label: "G12D AM", value: amCell(g12d) },
                        { label: "G12C AM", value: amCell(g12c) },
                      ]}
                    />
                  </div>
                  <SourceChip path="demo-data/catalog.json" field="alphamissense_at_site" />
                </article>
                <article className="audit-fail">
                  <a className="audit-fail__head" href="#/v/BRCA2/M1V?sec=structure">
                    <span className="mono">BRCA2 M1V</span>
                    <span>{t("audit.fail.brca2")}</span>
                  </a>
                  <div className="inline-scores">
                    <ScoreStrip
                      label="BRCA2 M1V"
                      items={[
                        { label: "AF", value: brca2?.residue_hit?.alphafold_id ?? "—" },
                        { label: "PDB", value: brca2?.residue_hit?.pdb_id ?? "—" },
                        { label: "AM", value: amCell(brca2) },
                      ]}
                    />
                  </div>
                  <SourceChip path="demo-data/catalog.json" field="af_id / pdb_id" />
                </article>
                <article className="audit-fail">
                  <a className="audit-fail__head" href="#/models">
                    <span className="mono">L2 centre hit 0/{l2.pocket?.n_proteins ?? 32}</span>
                    <span>{t("audit.fail.l2")}</span>
                  </a>
                  <div className="inline-scores">
                    <ScoreStrip
                      label="L2 pocket"
                      items={[
                        { label: "centre", value: fmt(l2.pocket?.mean_center_hit_4A, 2) },
                        { label: "n", value: String(l2.pocket?.n_proteins ?? 32) },
                      ]}
                    />
                  </div>
                  <SourceChip path="results/l2_pocket_summary.json" field="landfall_pocket_on_frozen_test" />
                </article>
                <article className="audit-fail">
                  <a className="audit-fail__head" href="#/models">
                    <span className="mono">L3 volume rule vs GBDT</span>
                    <span>{t("audit.fail.l3")}</span>
                  </a>
                  <div className="inline-scores">
                    <ScoreStrip
                      label="L3"
                      items={[
                        { label: "rule AUPRC", value: fmt(l3.target.rule.auprc, 3) },
                        { label: "GBDT AUPRC", value: fmt(l3.target.gbdt?.auprc, 3) },
                      ]}
                    />
                  </div>
                  <SourceChip path="results/models/l3/metrics.json" field="test.models" />
                </article>
              </>
            );
          })()}
        </div>
      </section>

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
        <p className="muted">
          <a className="link-arrow" href="#/models">{t("audit.openModels")}</a>
        </p>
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
