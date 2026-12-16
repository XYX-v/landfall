import { useState } from "react";
import { Link, useNavigate } from "react-router-dom";
import { copy } from "../../i18n";
import { homeMetrics } from "../../lib/metrics";
import { reportPath } from "../../lib/parseQuery";
import { findQuery, primaryHit } from "../../lib/select";
import { HERO_PROTEINS, heroByQuery, type HeroProtein } from "../../lib/structures";
import { ProteinStage } from "../../mol/ProteinStage";
import { useSession } from "../../store/session";
import { Omnibox } from "../chrome/Omnibox";
import { ReportPreview } from "../preview/ReportPreview";
import { ProteinRuler } from "../viz/ProteinRuler";

export function Home() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const reduced = useSession((s) => s.reducedMotion);
  const t = copy(lang);
  const nav = useNavigate();
  const [hero, setHero] = useState<HeroProtein>(HERO_PROTEINS[0]);
  const [text, setText] = useState("");
  const [step, setStep] = useState(0);
  const [live, setLive] = useState("BRAF V600E");
  const metrics = homeMetrics(demo?.index ?? null);
  const featured = metrics.filter((m) => m.value).slice(0, 3);
  const rest = metrics.filter((m) => !featured.includes(m));
  const liveDoc = demo ? findQuery(demo.queries, live) : undefined;
  const liveBundle = liveDoc?.gene && demo ? demo.genes[liveDoc.gene] : undefined;
  const liveHit = primaryHit(liveDoc, liveDoc?.active_transcript_id ?? undefined);

  function pickHero(next: HeroProtein, thenGo = true) {
    setHero(next);
    setLive(next.query);
    if (!thenGo) return;
    if (import.meta.env.MODE === "test") return;
    window.setTimeout(() => nav(reportPath(next.query)), reduced ? 200 : 920);
  }

  function onOmniPick(query: string) {
    const match = heroByQuery(query);
    if (match) pickHero(match, true);
    else nav(reportPath(query));
  }

  return (
    <div className="page home" data-testid="page-home">
      <section className="hero" data-testid="home-hero" id="screen-hero">
        <ProteinStage
          url={hero.file}
          residue={hero.pos}
          gene={hero.gene}
          label={hero.label}
          mode="hero"
          testId="protein-hero"
          fallback={t.heroCaption}
        />
        <div className="hero-copy" data-testid="home-mast" id="screen-mast">
          <h1 className="display">{t.valueProp}</h1>
          <p className="lede">{t.valueSub}</p>
          <Omnibox value={text} onChange={setText} onPick={onOmniPick} size="hero" />
          <div className="examples" data-testid="home-examples">
            {HERO_PROTEINS.map((p) => (
              <button
                key={p.query}
                type="button"
                className="chip"
                data-testid={`example-${p.query.replace(/\s+/g, "-")}`}
                aria-pressed={hero.query === p.query}
                onClick={() => pickHero(p, true)}
              >
                {p.query}
              </button>
            ))}
          </div>
        </div>
        <p className="hero-caption">
          {hero.modelId} · {t.heroCaption}
        </p>
      </section>

      <section className="preview-section" id="screen-preview-wrap">
        <p className="kicker">{t.previewKicker}</p>
        <ReportPreview query={hero.query} />
      </section>

      <section className="section steps-section" data-testid="home-steps" id="screen-steps">
        <h2>{t.stepsTitle}</h2>
        <p className="lede">{t.stepLiveHint}</p>
        <div className="step-rail">
          {[t.step1t, t.step2t, t.step3t].map((title, i) => (
            <button
              key={title}
              type="button"
              className="step-tab"
              aria-pressed={step === i}
              onClick={() => setStep(i)}
            >
              <span className="n">0{i + 1}</span>
              {title}
            </button>
          ))}
        </div>
        <div className="step-live">
          {step === 0 && (
            <>
              <p>{t.step1}</p>
              <Omnibox
                testId="step-omnibox"
                value={live}
                onChange={(v) => setLive(v)}
                onPick={(q) => {
                  setLive(q);
                  const m = heroByQuery(q);
                  if (m) setHero(m);
                }}
              />
            </>
          )}
          {step === 1 && (
            <>
              <p>{t.step2}</p>
              <ProteinRuler
                length={liveBundle?.uniprot.length}
                features={liveBundle?.uniprot.features}
                activePos={liveHit?.protein_pos ?? hero.pos}
              />
            </>
          )}
          {step === 2 && (
            <>
              <p>{t.step3}</p>
              <p className="mono-line">
                ClinVar {liveDoc?.clinvar_at_site?.[0]?.clnsig ?? t.unwritten}
                {" · "}
                L1 {liveBundle?.models?.l1?.at_query?.p_gbdt?.toFixed(3) ?? t.unwritten}
              </p>
              <Link className="cta" to={reportPath(hero.query)}>
                {t.startCta}
              </Link>
            </>
          )}
        </div>
      </section>

      <section className="section" data-testid="home-metrics" id="screen-metrics">
        <h2>{t.metricsTitle}</h2>
        <p className="lede">{t.metricsLead}</p>
        <div className="metric-hero">
          {featured.map((m) => (
            <Link key={m.id} to={m.href} className="metric-big" data-testid={`metric-${m.id}`}>
              <span>{lang === "zh" ? m.labelZh : m.labelEn}</span>
              <strong>{m.value ?? t.unwritten}</strong>
            </Link>
          ))}
          {!featured.length && <p className="missing">{t.unwritten}</p>}
        </div>
        <dl className="spec">
          {rest.map((m) => (
            <div key={m.id} data-testid={`metric-${m.id}`}>
              <dt>{lang === "zh" ? m.labelZh : m.labelEn}</dt>
              <dd className={m.value ? undefined : "missing"}>{m.value ?? t.unwritten}</dd>
            </div>
          ))}
        </dl>
      </section>

      <section className="section trust-section" data-testid="home-trust" id="screen-trust">
        <h2>{t.trustTitle}</h2>
        <p>{t.trustBody}</p>
      </section>
    </div>
  );
}
