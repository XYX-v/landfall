import { useEffect, useState } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { asset, hrefFor } from "../lib/url";
import { cx } from "./ui";
import { BrandMark } from "./BrandMark";

const navLinks = [
  { key: "nav.guide", path: "/guide" },
  { key: "nav.course", path: "/course" },
  { key: "nav.lab", path: "/lab" },
  { key: "nav.models", path: "/models" },
  { key: "nav.research", path: "/research" },
  { key: "nav.compare", path: "/compare" },
  { key: "nav.data", path: "/data" },
  { key: "nav.about", path: "/about" },
];

export function Header() {
  const { t, lang, theme, toggleLang, toggleTheme, setPaletteOpen, installAvailable, install, installed } = useApp();
  const route = useRoute();
  const [scrolled, setScrolled] = useState(false);
  const [menu, setMenu] = useState(false);

  useEffect(() => {
    const onScroll = () => setScrolled(window.scrollY > 12);
    onScroll();
    window.addEventListener("scroll", onScroll, { passive: true });
    return () => window.removeEventListener("scroll", onScroll);
  }, []);

  useEffect(() => {
    setMenu(false);
  }, [route.raw]);

  const current = `/${route.segments[0] ?? ""}`;
  return (
    <header className={cx("site-head", scrolled && "is-scrolled")}>
      <div className="site-head__inner">
        <a className="brand" href="#/" aria-label="Landfall">
          <BrandMark size={28} />
          <span className="brand__name">Landfall</span>
        </a>

        <nav className="site-nav" aria-label="Primary">
          {navLinks.map((l) => (
            <a key={l.path} href={hrefFor(l.path)} className={cx("site-nav__link", current === l.path && "is-active")}>
              {t(l.key)}
            </a>
          ))}
        </nav>

        <div className="head-tools">
          <a
            className="icon-btn head-search-mobile"
            href="#/search"
            aria-label={t("nav.search")}
            onClick={(e) => {
              if (route.segments[0] === "search") {
                e.preventDefault();
                document.getElementById("landfall-search")?.focus();
              }
            }}
          >
            <svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true">
              <circle cx="7" cy="7" r="4.5" fill="none" stroke="currentColor" strokeWidth="1.6" />
              <path d="M10.4 10.4L13.5 13.5" fill="none" stroke="currentColor" strokeWidth="1.6" strokeLinecap="round" />
            </svg>
          </a>
          <button
            type="button"
            className="head-search"
            onClick={() => {
              if (route.segments.length === 0 || route.segments[0] === "search") {
                document.getElementById("landfall-search")?.focus();
                return;
              }
              setPaletteOpen(true);
            }}
            aria-label={t("nav.search")}
          >
            <svg className="head-search__icon" viewBox="0 0 16 16" aria-hidden="true">
              <circle cx="7" cy="7" r="4.5" fill="none" stroke="currentColor" strokeWidth="1.6" />
              <path d="M10.4 10.4L13.5 13.5" fill="none" stroke="currentColor" strokeWidth="1.6" strokeLinecap="round" />
            </svg>
            <span className="head-search__text">{t("nav.search")}</span>
          </button>

          <button
            type="button"
            className="icon-btn"
            onClick={toggleLang}
            aria-label={t("palette.toggleLang")}
            title={t("palette.toggleLang")}
          >
            <span className="icon-btn__label">{lang === "zh" ? "EN" : "中"}</span>
          </button>

          <button
            type="button"
            className="icon-btn"
            onClick={toggleTheme}
            aria-label={t("palette.toggleTheme")}
            title={t("palette.toggleTheme")}
          >
            <span className="theme-glyph" data-theme={theme} aria-hidden="true" />
          </button>

          {(installAvailable || installed) && (
            <button
              type="button"
              className="icon-btn icon-btn--install"
              onClick={install}
              disabled={installed}
              title={installed ? t("install.done") : t("action.install")}
              aria-label={installed ? t("install.done") : t("action.install")}
            >
              <span aria-hidden="true">↓</span>
            </button>
          )}

          <button
            type="button"
            className="icon-btn menu-btn"
            onClick={() => setMenu((v) => !v)}
            aria-label={t("nav.menu")}
            aria-expanded={menu}
          >
            <span className="menu-glyph" aria-hidden="true">
              <i />
              <i />
            </span>
          </button>
        </div>
      </div>

      {menu && (
        <div className="mobile-menu">
          {navLinks.map((l) => (
            <a key={l.path} href={hrefFor(l.path)} className={cx("mobile-menu__link", `/${route.segments[0]}` === l.path && "is-active")}>
              {t(l.key)}
            </a>
          ))}
          <a className="mobile-menu__link" href="#/search">
            {t("nav.search")}
          </a>
        </div>
      )}
    </header>
  );
}

export function DisclaimerStrip() {
  const { t } = useApp();
  return (
    <p className="disclaimer-strip" role="note">
      {t("footer.disclaimer")}
    </p>
  );
}

export function Footer() {
  const { t, lang, meta, index, theme, openSource } = useApp();
  const built = meta?.demo?.built_at ? meta.demo.built_at.slice(0, 10) : "—";
  const manifestDate = meta?.dataset?.manifest_updated_at?.slice(0, 10) ?? "—";
  return (
    <footer className="site-foot">
      <div className="container">
        <div className="site-foot__top">
          <div className="site-foot__brand">
            <span className="display site-foot__word">Landfall</span>
            <p className="site-foot__disc">{t("footer.disclaimer")}</p>
            <p className="site-foot__indep">{t("footer.independence")}</p>
          </div>
          <div className="site-foot__cols">
            <div>
              <span className="eyebrow">{t("nav.home")}</span>
              <a href="#/v/BRAF/V600E">BRAF V600E</a>
              <a href="#/v/EGFR/T790M">EGFR T790M</a>
              <a href="#/v/ABL1/T315I">ABL1 T315I</a>
              <a href="#/drug/DASATINIB">DASATINIB</a>
              <a href="#/lab">{t("nav.lab")}</a>
              <a href="#/graph">{t("nav.graph")}</a>
              <a href="#/course">{t("nav.course")}</a>
              <a href="#/compare">{t("compare.title")}</a>
            </div>
            <div>
              <span className="eyebrow">{t("nav.guide")}</span>
              <a href="#/guide">{t("guide.tasks")}</a>
              <a href="#/guide">{t("guide.questions")}</a>
              <a href="#/v/BRAF/V600E?tour=1">{t("variant.tour")}</a>
              <a href="#/search">{t("search.browseGenes")}</a>
            </div>
            <div>
              <span className="eyebrow">{t("nav.models")}</span>
              <a href="#/models">L1 / L2 / L3</a>
              <a href="#/audit">{t("nav.audit")}</a>
              <a href="#/research">{t("nav.research")}</a>
              <a href="#/data">{t("nav.data")}</a>
              <a href="#/about">{t("nav.about")}</a>
            </div>
            <div>
              <span className="eyebrow">{t("footer.licence")}</span>
              <button type="button" onClick={() => openSource({ path: "NOTICE.md", kind: "docs" })}>NOTICE.md</button>
              <a href={asset("reference/LICENSE")} target="_blank" rel="noreferrer">MIT</a>
              <button type="button" onClick={() => openSource({ path: "DATA_MANIFEST.json", kind: "docs" })}>DATA_MANIFEST.json</button>
              <button type="button" onClick={() => openSource({ path: "docs/evaluation.md", kind: "docs" })}>evaluation.md</button>
            </div>
          </div>
        </div>
        <div className="site-foot__bottom">
          <span className="mono">
            GRCh38 · {meta?.dataset?.panel_250?.n ?? 250}-gene panel · {index?.genes.length ?? 18} demo genes · {index?.queries.length ?? 26} queries
          </span>
          <span className="mono">
            {t("footer.dataVersion")} {built} · manifest {manifestDate} · {theme === "dark" ? "dark" : "light"} / {lang}
          </span>
          <a className="mono site-foot__pwa" href="#/about?view=install">{t("footer.pwa")}</a>
        </div>
      </div>
    </footer>
  );
}
