import { copy } from "../i18n";
import { useWorkspace } from "../store/workspace";

function Place({
  testId,
  title,
  lead,
}: {
  testId: string;
  title: string;
  lead: string;
}) {
  const t = copy[useWorkspace((s) => s.lang)];
  return (
    <article className="site-page" data-testid={testId}>
      <h1>{title}</h1>
      <p className="site-lead">{lead}</p>
      <p className="site-note">{t.placeholderFill}</p>
    </article>
  );
}

export function ModelsPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  return <Place testId="models-page" title={t.navModels} lead={t.modelsLead} />;
}

export function ProcessPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  return <Place testId="process-page" title={t.navProcess} lead={t.processLead} />;
}

export function AboutPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const demo = useWorkspace((s) => s.demo);
  const genes = demo?.index.genes ?? [];
  return (
    <article className="site-page" data-testid="about-page">
      <h1>{t.navAbout}</h1>
      <p className="site-lead">{t.aboutLead}</p>
      <p className="site-note">{t.placeholderFill}</p>
      <dl className="site-meta">
        <div>
          <dt>{t.statusDisclaimer}</dt>
          <dd>{t.trustResearch}</dd>
        </div>
        <div>
          <dt>{t.dataReady}</dt>
          <dd>{demo?.index.built_at ?? t.pendingData}</dd>
        </div>
        <div>
          <dt>{t.aboutLicense}</dt>
          <dd>
            {t.trustMit} · {t.trustChembl} · {t.trustAm}
          </dd>
        </div>
        <div>
          <dt>demo-data/index.json</dt>
          <dd>{genes.length ? genes.join(" · ") : t.unwritten}</dd>
        </div>
      </dl>
    </article>
  );
}
