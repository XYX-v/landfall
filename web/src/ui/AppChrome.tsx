import { copy } from "../i18n";
import { useWorkspace, type Page } from "../store/workspace";
import { Mark } from "./Mark";
import { Tip } from "./Tip";

const NAV: { id: Page; label: (t: (typeof copy)[keyof typeof copy]) => string }[] = [
  { id: "explore", label: (t) => t.navExplore },
  { id: "models", label: (t) => t.navModels },
  { id: "process", label: (t) => t.navProcess },
  { id: "about", label: (t) => t.navAbout },
];

export function AppChrome() {
  const t = copy[useWorkspace((s) => s.lang)];
  const page = useWorkspace((s) => s.page);
  const theme = useWorkspace((s) => s.theme);
  const lang = useWorkspace((s) => s.lang);
  const setPage = useWorkspace((s) => s.setPage);
  const setPaletteOpen = useWorkspace((s) => s.setPaletteOpen);
  const setGuideOpen = useWorkspace((s) => s.setGuideOpen);
  const setLang = useWorkspace((s) => s.setLang);
  const toggleTheme = useWorkspace((s) => s.toggleTheme);

  return (
    <header className="chrome">
      <div className="chrome-row chrome-row--site">
        <button className="brand brand-btn" type="button" onClick={() => setPage("home")}>
          <Mark />
          <span className="brand-name">{t.brand}</span>
        </button>
        <nav className="primary-nav" aria-label="main">
          {NAV.map((item) => (
            <button
              key={item.id}
              type="button"
              className="nav-link"
              aria-current={page === item.id ? "page" : undefined}
              onClick={() => setPage(item.id)}
            >
              {item.label(t)}
            </button>
          ))}
        </nav>
        <div className="top-actions">
          <Tip text={t.onboardTitle}>
            <button
              className="icon-btn"
              type="button"
              data-testid="open-guide"
              onClick={() => setGuideOpen(true)}
            >
              {t.howTo}
            </button>
          </Tip>
          <Tip text={t.commandHint}>
            <button className="icon-btn" type="button" onClick={() => setPaletteOpen(true)}>
              ⌘K
            </button>
          </Tip>
          <button className="icon-btn" type="button" onClick={() => setLang(lang === "zh" ? "en" : "zh")}>
            {lang === "zh" ? "EN" : "中文"}
          </button>
          <button className="icon-btn" type="button" onClick={toggleTheme}>
            {theme === "dark" ? t.themeLight : t.themeDark}
          </button>
        </div>
      </div>
    </header>
  );
}
