import { useApp } from "../lib/store";
import { asset } from "../lib/url";
import { fmt, fmtInt, fmtPct } from "../lib/format";
import { BarCompare, CalibrationChart, LineChart } from "../components/Charts";
import { Badge, Loading, SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";

export function Models() {
  const { t, meta, index } = useApp();
  if (!meta) return <div className="container page"><Loading /></div>;
  const l1 = meta.l1;
  const l2 = meta.l2;
  const l3 = meta.l3;
  const cov = meta.dataset.l2_panel;

  return (
    <div className="container page models-page">
      <header className="models-hero">
        <LabStrip />
        <h1 className="display">{t("models.titleFull")}</h1>
        <p className="lede">{t("models.sub")}</p>
        <div className="model-chips">
          {[
            { id: "models-l1", label: "L1", value: `${fmt(l1.test.auroc, 3)} < AM ${fmt(l1.am.auroc, 3)}`, note: t("home.honesty.l1") },
            { id: "models-l2", label: "L2", value: `0/${l2.pocket?.n_proteins ?? 32}`, note: t("home.honesty.l2") },
            { id: "models-l3", label: "L3", value: `${fmt(l3.target.gbdt?.auprc, 3)} vs ${fmt(l3.target.rule.auprc, 3)}`, note: t("home.honesty.l3") },
          ].map((x) => (
            <button
              type="button"
              key={x.id}
              className="model-chip"
              onClick={() => document.getElementById(x.id)?.scrollIntoView({ behavior: "smooth", block: "start" })}
            >
              <span className="mono">{x.label}</span>
              <strong className="mono">{x.value}</strong>
              <em>{x.note}</em>
            </button>
          ))}
        </div>
      </header>

      <section id="models-l1" className="model-section">
        <SectionHead
          index="L1"
          title={t("models.l1Title")}
          sub={t("models.l1Task")}
          actions={<Badge tone="teal">{t("models.frozenUse", { n: l1.test.use_count })}</Badge>}
        />
        <p className="model-verdict">{t("models.l1Verdict")}</p>
        <div className="metric-row">
          <div className="metric metric--hero">
            <span className="metric__label">AUROC</span>
            <span className="metric__value mono">{fmt(l1.test.auroc, 4)}</span>
            <span className="metric__ci mono">
              CI {fmt(l1.test.ci.auroc_ci[0], 3)}–{fmt(l1.test.ci.auroc_ci[1], 3)}
            </span>
          </div>
          <div className="metric">
            <span className="metric__label">AUPRC</span>
            <span className="metric__value mono">{fmt(l1.test.auprc, 4)}</span>
            <span className="metric__ci mono">
              CI {fmt(l1.test.ci.auprc_ci[0], 3)}–{fmt(l1.test.ci.auprc_ci[1], 3)}
            </span>
          </div>
          <div className="metric">
            <span className="metric__label">n test</span>
            <span className="metric__value mono">{fmtInt(l1.test.n)}</span>
            <span className="metric__ci mono">
              {fmtInt(l1.test.n_pos)} pos / {fmtInt(l1.test.n_neg)} neg
            </span>
          </div>
          <div className="metric">
            <span className="metric__label">vs parent</span>
            <span className="metric__value mono">+{fmt(l1.delta_vs_parent, 4)}</span>
            <span className="metric__ci mono">l1-small-0.3 AUROC {fmt(l1.parent_test.auroc, 3)}</span>
          </div>
        </div>

        <div className="l1-baseline">
          <div className="panel__head">
            <span className="eyebrow">Official test · n = {fmtInt(l1.test.n)}</span>
            <span className="mono tiny muted">AUROC / AUPRC</span>
          </div>
          <div className="table-wrap"><table className="mini-table">
            <thead>
              <tr>
                <th>model</th>
                <th className="num">AUROC</th>
                <th className="num">AUPRC</th>
                <th>role</th>
              </tr>
            </thead>
            <tbody>
              <tr className="is-selected">
                <td>l1-evo-0.1</td>
                <td className="num mono">{fmt(l1.test.auroc, 4)}</td>
                <td className="num mono">{fmt(l1.test.auprc, 4)}</td>
                <td>{t("common.product")}</td>
              </tr>
              <tr>
                <td>AlphaMissense</td>
                <td className="num mono">{fmt(l1.am.auroc, 4)}</td>
                <td className="num mono">{fmt(l1.am.auprc, 4)}</td>
                <td>{t("common.baseline")} · n={fmtInt(l1.am.n)}</td>
              </tr>
              <tr>
                <td>l1-small-0.3 GBDT</td>
                <td className="num mono">{fmt(l1.parent_test.auroc, 4)}</td>
                <td className="num mono">{fmt(l1.parent_test.auprc, 4)}</td>
                <td>parent</td>
              </tr>
              <tr>
                <td>l1-small-0.3 GNN</td>
                <td className="num mono">{fmt(l1.parent_test.gnn_auroc, 4)}</td>
                <td className="num mono">{fmt(l1.parent_test.gnn_auprc, 4)}</td>
                <td>parent</td>
              </tr>
            </tbody>
          </table></div>
          <div className="source-foot">
            <SourceChip path="results/l1_evo_test.json" field="test" />
            <SourceChip path="results/models/l1/metrics.json" field="test.baselines.B_alphamissense / test.models" />
          </div>
          <p className="muted">{t("disagree.modelsNote")}</p>
          <p className="lab-actions">
            <a className="btn btn--solid btn--tiny" href="#/disagree">
              {t("disagree.open")}
            </a>
          </p>
        </div>

        <div className="two-col">
          <div className="chart-card">
            <div className="chart-card__head">
              <span className="eyebrow">{t("models.l1Roc")}</span>
              <span className="mono tiny muted">n={fmtInt(l1.curves.n)}</span>
            </div>
            <div className="chart-pair">
              <div>
                <LineChart
                  series={[{ points: l1.curves.roc, color: "var(--accent)" }]}
                  xLabel="FPR"
                  yLabel="TPR"
                  ariaLabel="ROC train-fold OOF"
                />
                <span className="chart-caption mono">ROC · {l1.curves.note}</span>
              </div>
              <div>
                <LineChart
                  series={[{ points: l1.curves.pr, color: "var(--teal)" }]}
                  xLabel="recall"
                  yLabel="precision"
                  diagonal={false}
                  ariaLabel="Precision-recall train-fold OOF"
                />
                <span className="chart-caption mono">PR · {l1.curves.note}</span>
              </div>
            </div>
            <SourceChip path={l1.curves.source} field="roc / pr / calibration" />
          </div>
          <div className="chart-card chart-card--cal">
            <div className="chart-card__head">
              <span className="eyebrow">{t("models.l1Cal")}</span>
              <span className="mono tiny muted">Brier {fmt(l1.curves.brier, 4)}</span>
            </div>
            <CalibrationChart bins={l1.curves.calibration} />
            <SourceChip path={l1.curves.source} field="calibration / brier" />
          </div>
        </div>

        <div className="two-col two-col--wide">
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l1Gate")}</span>
              <span className="mono tiny muted">n_train {fmtInt(l1.gate.n_train)}</span>
            </div>
            <div className="table-wrap"><table className="mini-table">
              <thead>
                <tr>
                  <th>{t("research.candidate")}</th>
                  <th className="num">AUROC</th>
                  <th className="num">AUPRC</th>
                  <th className="num">Δ AUROC</th>
                </tr>
              </thead>
              <tbody>
                <tr>
                  <td>baseline C</td>
                  <td className="num mono">{fmt(l1.gate.baseline.auroc, 4)}</td>
                  <td className="num mono">{fmt(l1.gate.baseline.auprc, 4)}</td>
                  <td className="num mono">—</td>
                </tr>
                <tr>
                  <td>+ MSA</td>
                  <td className="num mono">{fmt(l1.gate.msa.auroc, 4)}</td>
                  <td className="num mono">{fmt(l1.gate.msa.auprc, 4)}</td>
                  <td className="num mono is-good">+{fmt(l1.gate.msa_delta, 4)}</td>
                </tr>
                <tr>
                  <td>+ ESM</td>
                  <td className="num mono">{fmt(l1.gate.esm.auroc, 4)}</td>
                  <td className="num mono">{fmt(l1.gate.esm.auprc, 4)}</td>
                  <td className="num mono is-good">+{fmt(l1.gate.esm_delta, 4)}</td>
                </tr>
                <tr className="is-selected">
                  <td>+ MSA + ESM</td>
                  <td className="num mono">{fmt(l1.gate.both.auroc, 4)}</td>
                  <td className="num mono">{fmt(l1.gate.both.auprc, 4)}</td>
                  <td className="num mono is-good">+{fmt(l1.gate.both_delta, 4)}</td>
                </tr>
              </tbody>
            </table></div>
            <SourceChip path={l1.gate.source} field="without_new / msa / esm / combo" />
          </div>

          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l1Star")}</span>
              <span className="mono tiny muted">n={fmtInt(l1.star1.n)}</span>
            </div>
            <BarCompare
              max={1}
              rows={[
                { label: "l1-evo-0.1 AUROC", value: l1.star1.auroc, tone: "accent", strong: true },
                { label: "AlphaMissense AUROC", value: l1.star1.am_auroc, tone: "amber" },
                { label: "l1-evo-0.1 AUPRC", value: l1.star1.auprc, tone: "accent" },
                { label: "AlphaMissense AUPRC", value: l1.star1.am_auprc, tone: "amber" },
              ]}
            />
            <p className="footnote mono">
              {t("models.l1GapText", {
                train: fmtPct(l1.gap.train_coverage, 1),
                test: fmtPct(l1.gap.test_coverage, 1),
              })}
            </p>
            <SourceChip path={l1.star1.source} field="gbdt / alphamissense" />
          </div>
        </div>

        <div className="panel panel--full">
          <div className="panel__head">
            <span className="eyebrow">{t("models.l1Weak")}</span>
            <span className="mono tiny muted">evo − AM</span>
          </div>
          <div className="weak-grid">
            {l1.weak_genes.map((g: any) => (
              <div className="weak" key={g.symbol}>
                <span className="mono weak__sym">{g.symbol}</span>
                <span className="mono weak__n">n={g.n}</span>
                <span className="mono weak__evo">evo {fmt(g.evo, 3)}</span>
                <span className="mono weak__am">AM {fmt(g.am, 3)}</span>
                <div className="weak__bar">
                  <span style={{ width: `${g.evo * 100}%` }} />
                  <i style={{ left: `${g.am * 100}%` }} />
                </div>
              </div>
            ))}
          </div>
          <p className="footnote">{t("models.l1Limit")}</p>
          <SourceChip path={l1.weak_source} />
        </div>
      </section>

      <section id="models-l2" className="model-section">
        <SectionHead
          index="L2"
          title={t("models.l2Title")}
          sub={t("models.l2Task")}
          actions={<Badge tone="teal">{t("models.frozenUse", { n: l2.test.use_count })}</Badge>}
        />
        <p className="model-verdict">{t("models.l2Verdict")}</p>
        <div className="metric-row">
          <div className="metric metric--hero">
            <span className="metric__label">AUPRC</span>
            <span className="metric__value mono">{fmt(l2.test.auprc, 4)}</span>
            <span className="metric__ci mono">CI {fmt(l2.test.ci.auprc_ci[0], 3)}–{fmt(l2.test.ci.auprc_ci[1], 3)}</span>
          </div>
          <div className="metric">
            <span className="metric__label">AUROC</span>
            <span className="metric__value mono">{fmt(l2.test.auroc, 4)}</span>
            <span className="metric__ci mono">CI {fmt(l2.test.ci.auroc_ci[0], 3)}–{fmt(l2.test.ci.auroc_ci[1], 3)}</span>
          </div>
          <div className="metric">
            <span className="metric__label">frozen set</span>
            <span className="metric__value mono">{fmtInt(l2.test.n)}</span>
            <span className="metric__ci mono">{l2.test.n_proteins} proteins · {fmtInt(l2.test.n_pos)} pos</span>
          </div>
          <div className="metric">
            <span className="metric__label">external</span>
            <span className="metric__value mono">{fmt(l2.external.auprc, 4)}</span>
            <span className="metric__ci mono">{l2.external.n_proteins} proteins · {fmtInt(l2.external.n)} residues</span>
          </div>
        </div>

        <div className="two-col">
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l2Bars")}</span>
              <span className="mono tiny muted">AUPRC</span>
            </div>
            <BarCompare
              max={0.55}
              rows={[
                { label: "l2-evo-0.3 frozen 32", value: l2.test.auprc, ci: l2.test.ci.auprc_ci, tone: "violet", strong: true },
                { label: "l2-evo-0.3 external 30", value: l2.external.auprc, ci: l2.external.ci.auprc, tone: "violet" },
                { label: "fpocket (external baseline)", value: l2.baselines.fpocket.auprc, tone: "amber" },
                { label: "P2Rank (external baseline)", value: l2.baselines.p2rank.auprc, tone: "blue" },
                { label: "B0 conservation", value: l2.baselines.conservation.auprc, tone: "muted" },
              ]}
            />
            <p className="footnote">{t("models.l2ExternalText", { d: fmt(Math.abs(l2.external.delta?.auprc ?? 0), 3) })}</p>
            <p className="footnote">
              {t("models.l2ExternalBaseline", {
                p2: fmt(l2.external_baseline_p2rank.auprc, 3),
                n: l2.external_baseline_p2rank.n_proteins ?? 29,
              })}
            </p>
            <div className="source-foot">
              <SourceChip path={l2.test.source} field="test" />
              <SourceChip path={l2.external.source} field="models['l2-evo-0.3']" />
              <SourceChip path="results/l2_external_baselines.json" />
            </div>
          </div>

          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l2Pocket")}</span>
              <span className="mono tiny muted">l2-small-0.4</span>
            </div>
            <div className="pocket-metrics">
              <div>
                <span className="mono big">{fmt(l2.pocket.mean_residue_recall, 3)}</span>
                <span className="eyebrow">mean residue recall</span>
              </div>
              <div>
                <span className="mono big">{fmt(l2.pocket.mean_top20_hit, 3)}</span>
                <span className="eyebrow">top-20 hit</span>
              </div>
              <div>
                <span className="mono big is-bad">{fmt(l2.pocket.mean_center_hit_4A, 2)}</span>
                <span className="eyebrow">centre hit @4 Å</span>
              </div>
            </div>
            <p className="footnote">
              0/{l2.pocket.n_proteins} · {t("models.l2Verdict")}
            </p>
            <SourceChip path={l2.pocket.source} field="landfall_pocket_on_frozen_test" />
          </div>
        </div>

        <div className="coverage-band">
          <div className="coverage-band__head">
            <span className="eyebrow">{t("models.l2Coverage", { ok: cov.n_covered, missing: cov.n_missing })}</span>
            <span className="mono">{cov.n_covered} / {cov.n_genes ?? cov.n_covered + cov.n_missing}</span>
          </div>
          <div className="coverage-bar">
            <span style={{ width: `${(cov.n_covered / (cov.n_genes ?? cov.n_covered + cov.n_missing)) * 100}%` }} />
          </div>
          <div className="coverage-legend mono">
            <span>{t("models.l2EvalNote", { n: cov.n_genes ?? cov.n_covered + cov.n_missing })}</span>
            <span>{t("models.l2Ok", { n: cov.n_covered })}</span>
            <span>{t("models.l2MissingEsm", { n: cov.reasons.missing_esm_hidden })}</span>
            <span>{t("models.l2NoAf", { n: cov.reasons.no_af })}</span>
            <span>{t("models.l2NoUni", { n: cov.reasons.no_uniprot })}</span>
            <span>{t("models.l2Demo", { ok: cov.n_demo, n: cov.n_demo })}</span>
          </div>
          <p className="footnote">{t("models.l2CoverageText", { esm: cov.reasons.missing_esm_hidden, af: cov.reasons.no_af, uni: cov.reasons.no_uniprot })}</p>
          <SourceChip path={cov.source} field="n_covered / n_missing / missing_reasons" />
        </div>
        <p className="footnote">{t("models.l2Limit")}</p>
      </section>

      <section id="models-l3" className="model-section">
        <SectionHead index="L3" title={t("models.l3Title")} sub={t("models.l3Task")} actions={<Badge tone="line">volume rule</Badge>} />
        <p className="model-verdict">{t("models.l3Verdict")}</p>
        <div className="metric-row">
          <div className="metric metric--hero">
            <span className="metric__label">AUPRC</span>
            <span className="metric__value mono">{fmt(l3.target.rule.auprc, 4)}</span>
            <span className="metric__ci mono">prevalence {fmt(l3.target.prevalence, 3)}</span>
          </div>
          <div className="metric">
            <span className="metric__label">AUROC</span>
            <span className="metric__value mono">{fmt(l3.target.rule.auroc, 4)}</span>
            <span className="metric__ci mono">{l3.target.n} pairs · {l3.target.n_pos} pos</span>
          </div>
          <div className="metric">
            <span className="metric__label">targets</span>
            <span className="metric__value mono">{l3.target.n_train_targets} / {l3.target.n_test_targets}</span>
            <span className="metric__ci mono">train / test</span>
          </div>
          <div className="metric">
            <span className="metric__label">label noise</span>
            <span className="metric__value mono is-bad">{fmtPct(l3.noise.frac, 1)}</span>
            <span className="metric__ci mono">{l3.noise.n_multi} multi-compound mutations</span>
          </div>
        </div>

        <div className="two-col">
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l3Target")}</span>
              <span className="mono tiny muted">AUPRC</span>
            </div>
            <BarCompare
              max={0.4}
              rows={[
                { label: "volume rule", value: l3.target.rule.auprc, ci: l3.target.rule.ci.auprc, tone: "accent", strong: true },
                { label: "logreg", value: l3.target.logreg.auprc, tone: "muted" },
                { label: "GBDT", value: l3.target.gbdt.auprc, ci: l3.target.gbdt.ci.auprc, tone: "muted" },
                { label: "two-tower MLP", value: l3.target.tower.auprc, tone: "muted" },
                { label: "GBDT no mutation", value: l3.target.gbdt_no_mutation.auprc, tone: "muted" },
                { label: "GBDT no compound", value: l3.target.gbdt_no_compound.auprc, tone: "muted" },
              ]}
            />
            <SourceChip path={l3.target.source} field="protocols.target_holdout.test" />
          </div>
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l3Scaffold")}</span>
              <span className="mono tiny muted">AUPRC</span>
            </div>
            <BarCompare
              max={0.6}
              rows={[
                { label: "GBDT AUPRC", value: l3.scaffold.gbdt.auprc, ci: l3.scaffold.gbdt.ci.auprc, tone: "blue", strong: true },
                { label: "GBDT AUROC", value: l3.scaffold.gbdt.auroc, tone: "blue" },
                { label: "two-tower AUPRC", value: l3.scaffold.tower.auprc, tone: "muted" },
              ]}
            />
            <p className="footnote">
              {l3.scaffold.n} pairs · {l3.scaffold.n_pos} positives. Same target, new scaffolds; not new-target generalisation.
            </p>
            <SourceChip path={l3.scaffold.source} field="protocols.scaffold_holdout.test" />
          </div>
        </div>

        <div className="two-col">
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l3Feas")}</span>
            </div>
            <p className="feas-line mono">
              {fmtInt(l3.feasibility.n_pairs)} pairs · {l3.feasibility.n_targets} targets · {fmtInt(l3.feasibility.n_scaffolds)} scaffolds
            </p>
            <p className="footnote">{t("models.l3FeasText", { pairs: fmtInt(l3.feasibility.n_pairs), targets: l3.feasibility.n_targets, scaffolds: fmtInt(l3.feasibility.n_scaffolds) })}</p>
            <SourceChip path={l3.feasibility.source} field="n_triplets / n_targets / n_scaffolds" />
          </div>
          <div className="panel">
            <div className="panel__head">
              <span className="eyebrow">{t("models.l3Geom")}</span>
            </div>
            <p className="footnote">
              {t("models.l3GeomText", { v: fmt(l3.geometry.volume_auprc, 3), g: fmt(l3.geometry.gbdt_auprc, 3), d: fmt(l3.geometry.delta, 3) })}
            </p>
            <div className="source-foot">
              <SourceChip path={l3.geometry.source} field="gate.delta_auprc" />
              <SourceChip path={l3.noise.source} field="label_noise.frac_multi_compound_mutations_mixed" />
            </div>
          </div>
        </div>
        <p className="footnote">{t("models.l3NoiseText", { n: l3.noise.n_groups, p: fmtPct(l3.noise.frac, 1) })}</p>
      </section>

      <section className="model-section">
        <SectionHead title={t("models.gatesTitle")} />
        <div className="gate-table">
          {meta.research.failed.map((g: any, i: number) => (
            <div className="gate-row" key={`${g.task}-${i}`}>
              <span className="mono gate-row__task">{g.task}</span>
              <Badge tone={g.status === "ok" ? "good" : "bad"}>{g.status}</Badge>
              <p>{g.summary}</p>
              <SourceChip path="demo-data/index.json" field={`failed_gates[${i}]`} />
            </div>
          ))}
        </div>
      </section>

      <section className="model-cards">
        <SectionHead title={t("models.cards")} />
        <div className="card-links">
          {[
            ["L1-evo", "docs/model-card-L1-evo.md"],
            ["L2-evo-0.3", "docs/model-card-L2-evo-0.3.md"],
            ["L3", "docs/model-card-L3.md"],
            [t("models.evalDoc"), "docs/evaluation.md"],
          ].map(([label, path]) => (
            <a key={path} className="doc-link" href={asset(`reference/${path}`)} target="_blank" rel="noreferrer">
              <span>{label}</span>
              <span className="mono tiny">{path}</span>
              <span aria-hidden="true">↗</span>
            </a>
          ))}
        </div>
        <p className="footnote">{t("models.noSum")}</p>
      </section>
    </div>
  );
}
