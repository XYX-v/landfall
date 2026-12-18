import { useEffect } from "react";
import { useApp } from "../lib/store";
import { parseHash } from "../lib/url";
import { SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";

export function About() {
  const { t, installAvailable, install, installed } = useApp();

  useEffect(() => {
    if (parseHash().params.get("view") !== "install") return;
    window.setTimeout(() => document.getElementById("install")?.scrollIntoView({ behavior: "smooth", block: "start" }), 40);
  }, []);

  return (
    <div className="container page about-page">
      <header className="about-hero">
        <LabStrip />
        <h1 className="display">{t("about.titleFull")}</h1>
        <p className="lede">{t("about.whatText")}</p>
      </header>

      <section className="about-section">
        <SectionHead title={t("about.not")} />
        <ul className="not-list">
          <li>{t("about.not1")}</li>
          <li>{t("about.not2")}</li>
          <li>{t("about.not3")}</li>
          <li>{t("about.not4")}</li>
        </ul>
        <p className="disclaimer-big">{t("about.disclaimer")}</p>
      </section>

      <section className="about-section about-facts">
        <div>
          <SectionHead title={t("about.audience")} />
          <p>{t("about.audienceText")}</p>
        </div>
        <div>
          <SectionHead title={t("about.independence")} />
          <p>{t("about.independenceText")}</p>
        </div>
        <div>
          <SectionHead title={t("about.stack")} />
          <p>{t("about.stackText")}</p>
        </div>
        <div>
          <SectionHead title={t("about.dataFlow")} />
          <p>{t("about.dataFlowText")}</p>
        </div>
      </section>

      <section className="about-section" id="install">
        <SectionHead title={t("about.offline")} />
        <div className="install-how">
          <p>{t("about.offlineText")}</p>
          {installed ? (
            <p className="mono">{t("install.done")}</p>
          ) : installAvailable ? (
            <button type="button" className="btn install-cta" onClick={install}>
              {t("action.install")}
            </button>
          ) : (
            <p className="muted">{t("install.unavailable")}</p>
          )}
          <ol className="install-how__steps">
            <li>{t("install.stepChrome")}</li>
            <li>{t("install.stepMac")}</li>
            <li>{t("install.stepEdge")}</li>
            <li>{t("install.stepIos")}</li>
            <li>{t("install.stepDev")}</li>
          </ol>
        </div>
      </section>

      <section className="about-section">
        <SectionHead title={t("about.extra")} sub={t("about.extraSub")} />
        <p className="lab-actions">
          <a className="btn btn--ghost" href="#/lab">{t("nav.lab")}</a>
          <a className="btn btn--ghost" href="#/course">{t("nav.course")}</a>
          <a className="btn btn--ghost" href="#/audit">{t("nav.audit")}</a>
          <a className="btn btn--ghost" href="#/graph">{t("nav.graph")}</a>
          <a className="btn btn--ghost" href="#/drug">{t("drug.catalog")}</a>
          <a className="btn btn--ghost" href="#/lock/BRAF/V600E">{t("lock.open")}</a>
          <a className="btn btn--ghost" href="#/pair/BRAF/V600E/CHEMBL2348989">{t("pair.open")}</a>
          <a className="btn btn--ghost" href="#/disagree">{t("disagree.open")}</a>
        </p>
      </section>

      <section className="about-section">
        <SectionHead title={t("about.repo")} />
        <div className="doc-row">
          <SourceChip path="NOTICE.md" kind="docs" label="NOTICE.md" />
          <SourceChip path="docs/evaluation.md" kind="docs" label="evaluation.md" />
          <SourceChip path="DATA_MANIFEST.json" kind="docs" label="DATA_MANIFEST.json" />
        </div>
        <p className="about-foot">{t("footer.disclaimer")} · {t("brand.unit")}</p>
      </section>
    </div>
  );
}

export function NotFound() {
  const { t } = useApp();
  return (
    <div className="container page notfound">
      <h1 className="display">{t("notfound.title")}</h1>
      <p className="lede">{t("notfound.body")}</p>
      <div className="chips">
        <a className="btn btn--solid" href="#/">{t("notfound.home")}</a>
        <a className="btn btn--ghost" href="#/models">{t("nav.models")}</a>
        <a className="btn btn--ghost" href="#/data">{t("nav.data")}</a>
      </div>
    </div>
  );
}
