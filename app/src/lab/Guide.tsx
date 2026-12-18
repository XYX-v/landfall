import { useApp } from "../lib/store";
import { tourSteps } from "../lib/tour";
import { TaskCards } from "../components/TaskCards";
import { SectionHead } from "../components/ui";
import { LabStrip } from "../components/LabStrip";

export function Guide() {
  const { t } = useApp();
  const steps = tourSteps(t);
  return (
    <div className="container page guide-page">
      <header className="guide-hero">
        <LabStrip />
        <h1 className="display">{t("guide.titleFull")}</h1>
        <p className="lede">{t("guide.sub")}</p>
        <div className="guide-actions">
          <a className="btn btn--solid" href="#/v/BRAF/V600E?tour=1">{t("task.3.cta")}</a>
          <a className="btn btn--ghost" href="#/course">{t("course.enter")}</a>
          <a className="btn btn--ghost" href="#/graph">{t("nav.graph")}</a>
          <a className="btn btn--ghost" href="#/audit">{t("audit.enter")}</a>
        </div>
      </header>

      <section className="guide-section">
        <SectionHead title={t("guide.tasks")} />
        <TaskCards />
      </section>

      <section className="guide-section">
        <SectionHead title={t("guide.read")} />
        <ol className="guide-steps">
          {steps.map((s, i) => (
            <li key={s.id}>
              <span className="guide-steps__n mono">{i + 1}</span>
              <div>
                <h3>{s.title}</h3>
                <p>{s.body}</p>
              </div>
            </li>
          ))}
        </ol>
      </section>

      <section className="guide-section">
        <SectionHead title={t("guide.questions")} />
        <ol className="guide-questions">
          {[1, 2, 3, 4, 5].map((n) => (
            <li key={n}>
              <span className="mono">Q{n}</span>
              <div>
                <p>{t(`guide.q${n}`)}</p>
                <p className="guide-answer">{t(`guide.a${n}`)}</p>
              </div>
            </li>
          ))}
        </ol>
      </section>

      <section className="guide-section">
        <SectionHead title={t("guide.boundaries")} />
        <ul className="guide-boundaries">
          {[1, 2, 3, 4].map((n) => (
            <li key={n}>{t(`guide.b${n}`)}</li>
          ))}
        </ul>
      </section>
    </div>
  );
}
