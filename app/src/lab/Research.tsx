import { useApp } from "../lib/store";
import { fmt, fmtInt, fmtPct } from "../lib/format";
import { Badge, Loading, SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";

export function Research() {
  const { t, meta, index } = useApp();
  if (!meta) return <div className="container page"><Loading /></div>;
  const l1 = meta.l1;
  const l2 = meta.l2;
  const l3 = meta.l3;

  return (
    <div className="container page research-page">
      <header className="research-hero">
        <LabStrip />
        <h1 className="display">{t("research.titleFull")}</h1>
        <p className="lede">{t("research.sub")}</p>
      </header>

      <section className="research-section">
        <SectionHead title={t("research.rules")} actions={<SourceChip path="docs/rule-revision-2026-12-01.md" kind="docs" label={t("research.docRule")} />} />
        <div className="rules-grid">
          {[1, 2, 3, 4].map((n) => (
            <div className="rule-card" key={n}>
              <p>{t(`research.rule${n}`)}</p>
            </div>
          ))}
        </div>
      </section>

      <section className="research-section">
        <SectionHead title={t("research.gates")} />
        <div className="gate-ledger">
          <div className="gate-ledger__head mono">
            <span>task</span>
            <span>id</span>
            <span>{t("research.baseline")}</span>
            <span>{t("research.candidate")}</span>
            <span>{t("research.delta")}</span>
            <span>status</span>
            <span>{t("common.source")}</span>
          </div>
          {meta.research.gates.map((g: any, i: number) => {
            const metric = g.task === "L1" ? "auroc" : "auprc";
            const base = g.baseline ? g.baseline[metric] : g.baseline_auprc;
            const best = g.best ? g.best[metric] : g.best_auprc;
            return (
              <div className="gate-ledger__row" key={`${g.task}-${g.id}-${i}`}>
                <span className="mono">{g.task}</span>
                <span className="mono">{g.id}</span>
                <span className="mono">{base === null || base === undefined ? "—" : fmt(base, 4)}</span>
                <span className="mono">{best === null || best === undefined ? "—" : fmt(best, 4)}</span>
                <span className={`mono ${g.delta >= 0 ? "is-good" : "is-bad"}`}>
                  {g.delta === null || g.delta === undefined ? "—" : `${g.delta >= 0 ? "+" : ""}${fmt(g.delta, 4)}`}
                </span>
                <span>
                  <Badge tone={g.status === "gate_fail" || g.status === "fail" ? "bad" : g.status === "pass" || g.status === "ok" ? "good" : "amber"}>
                    {g.status}
                  </Badge>
                </span>
                <span><SourceChip path={g.source} field={g.task === "L1" ? "without_new / candidates" : "candidates / paired_delta"} /></span>
              </div>
            );
          })}
        </div>
        <p className="footnote">L1 门槛用 AUROC；L2 / L3 用 AUPRC。配对 bootstrap 200 次，种子 20261201。通过门槛才允许评冻结测试。</p>
      </section>

      <section className="research-section">
        <SectionHead title={t("research.frozen")} />
        <div className="frozen-grid">
          {meta.research.frozen.map((f: any) => (
            <div className="frozen-card" key={f.task}>
              <div className="frozen-card__top">
                <span className="mono frozen-task">{f.task}</span>
                <span className="mono frozen-count">{f.uses}×</span>
              </div>
              <div className="frozen-dots" aria-hidden="true">
                {Array.from({ length: 6 }).map((_, i) => (
                  <i key={i} className={i < f.uses ? "on" : ""} />
                ))}
              </div>
              <ul>
                {f.versions.map((v: string) => (
                  <li className="mono" key={v}>{v}</li>
                ))}
              </ul>
              <SourceChip path={f.source} field="冻结测试使用计数" />
            </div>
          ))}
        </div>
      </section>

      <section className="research-section">
        <SectionHead title={t("research.diagnosis")} />
        <div className="diag-grid">
          <div className="diag">
            <span className="mono diag__tag">l1_gap_diagnosis.txt</span>
            <p>{t("research.diagL1")}</p>
            <code className="mono">cons coverage train {fmt(l1.gap.train_coverage, 3)} / test {fmt(l1.gap.test_coverage, 3)}</code>
            <SourceChip path="results/l1_gap_diagnosis.txt" />
          </div>
          <div className="diag">
            <span className="mono diag__tag">l2_v3_diagnosis.txt</span>
            <p>{t("research.diagL2")}</p>
            <code className="mono">frozen 32 use_count {l2.test.use_count} · external AUPRC {fmt(l2.external.auprc, 4)}</code>
            <SourceChip path="results/l2_v3_diagnosis.txt" />
          </div>
          <div className="diag">
            <span className="mono diag__tag">l3_v2_diagnosis.txt</span>
            <p>{t("research.diagL3")}</p>
            <code className="mono">mixed y {fmtPct(l3.noise.frac, 1)} · {l3.noise.n_multi} multi-compound mutations</code>
            <SourceChip path="results/l3_v2_diagnosis.txt" />
          </div>
        </div>
      </section>

      <section className="research-section">
        <SectionHead title={t("research.external")} />
        <div className="external-grid">
          <div className="external-card">
            <span className="eyebrow">{t("research.extL1")}</span>
            <div className="external-nums">
              <span className="mono big">{fmt(l1.star1.auroc, 3)}</span>
              <span className="mono">AUROC · AM {fmt(l1.star1.am_auroc, 3)}</span>
            </div>
            <p className="mono tiny">n={fmtInt(l1.star1.n)} · {l1.star1.n_pos} pos / {l1.star1.n_neg} neg</p>
            <SourceChip path={l1.star1.source} field="gbdt / alphamissense" />
          </div>
          <div className="external-card">
            <span className="eyebrow">{t("research.extL2")}</span>
            <div className="external-nums">
              <span className="mono big">{fmt(l2.external.auprc, 3)}</span>
              <span className="mono">AUPRC · P2Rank {fmt(l2.external_baseline_p2rank.auprc, 3)}</span>
            </div>
            <p className="mono tiny">{l2.external.n_proteins} proteins · {fmtInt(l2.external.n)} residues · fpocket unavailable</p>
            <SourceChip path={l2.external.source} field="models['l2-evo-0.3'] / external_baselines" />
          </div>
          <div className="external-card">
            <span className="eyebrow">{t("data.repro")}</span>
            <ul className="repro-list">
              {(meta.checks.reproductions ?? []).map((r: any) => (
                <li key={r.id} className="mono">
                  <span>{r.id}</span>
                  <span className="muted">{r.summary ?? (r.auroc ? `AUROC ${fmt(r.auroc, 3)}` : "")}</span>
                </li>
              ))}
            </ul>
            <SourceChip path="results/public_reproductions.json" />
          </div>
        </div>
      </section>

      <section className="research-section">
        <SectionHead title={t("research.notDone")} />
        <ol className="not-done">
          <li>{t("research.notDone1")}</li>
          <li>{t("research.notDone2")}</li>
          <li>{t("research.notDone3")}</li>
          <li>{t("research.notDone4")}</li>
        </ol>
        <div className="doc-row">
          <SourceChip path="docs/rule-revision-2026-12-01.md" kind="docs" label="rule-revision-2026-12-01.md" />
          <SourceChip path="docs/l2-external-validation.md" kind="docs" label="l2-external-validation.md" />
          <SourceChip path="docs/l3-stop.md" kind="docs" label="l3-stop.md" />
        </div>
      </section>

      {index && (
        <p className="page-foot mono">
          {index.genes.length} demo genes · {index.queries.length} queries · {index.assembly} · {index.chembl_release ?? "ChEMBL"}
        </p>
      )}
    </div>
  );
}
