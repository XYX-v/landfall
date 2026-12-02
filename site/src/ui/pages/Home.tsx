import { Link } from "react-router-dom";
import { copy } from "../../i18n";
import { assetUrl } from "../../lib/assets";
import { homeMetrics } from "../../lib/metrics";
import { useSession } from "../../store/session";
import { MolStage } from "../mol/MolStage";

export function Home() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const reduced = useSession((s) => s.reducedMotion);
  const t = copy(lang);
  const metrics = homeMetrics(demo?.index ?? null);
  const cif = assetUrl("/demo-data/structures/AF-P15056-F1-model_v6.cif");

  return (
    <div className="page home" data-testid="page-home">
      <section className="screen" data-testid="home-mast" id="screen-mast">
        <span className="screen-index">01 / 落点</span>
        <h1 className="mast">
          Land<em>f</em>all
        </h1>
        <p className="lede">{t.valueProp}</p>
        <p className="lede" style={{ fontSize: "1rem" }}>
          {t.valueSub}
        </p>
        <div className="scroll-cue">{t.screenHint}</div>
      </section>

      <section className="screen" data-testid="home-hero" id="screen-hero">
        <span className="screen-index">02 / 铜针</span>
        <div className="hero-stage">
          {cif && !reduced ? (
            <MolStage cifUrl={cif} residue={600} alphafoldView fallback={t.heroCaption} />
          ) : (
            <svg className="needle-svg" viewBox="0 0 800 480" aria-hidden="true">
              <rect width="800" height="480" fill="#05070a" />
              <path d="M80 300 C 200 120, 320 120, 400 280 S 620 440, 740 260" fill="none" stroke="#2a3340" strokeWidth="18" />
              <circle cx="400" cy="280" r="7" fill="#3d6cb0" />
              <g className="needle-drop">
                <line x1="400" y1="40" x2="400" y2="268" stroke="#e36d4a" strokeWidth="3" />
                <circle cx="400" cy="36" r="8" fill="#c9a46a" />
              </g>
            </svg>
          )}
          <p className="hero-caption">
            {t.heroCaption}
            <br />
            {t.heroLine}
          </p>
        </div>
      </section>

      <section className="screen" data-testid="home-steps" id="screen-steps">
        <span className="screen-index">03 / 步骤</span>
        <h2 className="page-head" style={{ marginTop: 0 }}>
          {t.stepsTitle}
        </h2>
        <div className="steps">
          <article className="step">
            <div className="n">01</div>
            <h3>{t.step1t}</h3>
            <p>{t.step1}</p>
          </article>
          <article className="step">
            <div className="n">02</div>
            <h3>{t.step2t}</h3>
            <p>{t.step2}</p>
          </article>
          <article className="step">
            <div className="n">03</div>
            <h3>{t.step3t}</h3>
            <p>{t.step3}</p>
          </article>
        </div>
      </section>

      <section className="screen" data-testid="home-metrics" id="screen-metrics">
        <span className="screen-index">04 / 记录</span>
        <h2>{t.metricsTitle}</h2>
        <p className="lede" style={{ fontSize: "1rem", marginBottom: 24 }}>
          {t.metricsLead}
        </p>
        <dl className="metrics">
          {metrics.map((m) => (
            <Link key={m.id} className="metric" to={m.href} data-testid={`metric-${m.id}`}>
              <dt>{lang === "zh" ? m.labelZh : m.labelEn}</dt>
              <dd className={m.value ? undefined : "missing"}>{m.value ?? t.unwritten}</dd>
              <span className="file">
                {t.fromFile} {m.file}
              </span>
            </Link>
          ))}
        </dl>
      </section>

      <section className="screen" data-testid="home-trust" id="screen-trust">
        <span className="screen-index">05 / 边界</span>
        <div className="trust">
          <h2>{t.trustTitle}</h2>
          <p>{t.trustBody}</p>
          <Link className="cta large home-cta" to="/explore" data-testid="home-cta">
            {t.startCta}
          </Link>
        </div>
      </section>
    </div>
  );
}
