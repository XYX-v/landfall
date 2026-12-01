import { copy } from "../i18n";
import { useWorkspace, type Page } from "../store/workspace";
import { Mark } from "./Mark";

const NAV: { id: Page; label: (t: ReturnType<typeof copy>[keyof typeof copy]) => string }[] = [
  { id: "investigate", label: (t) => t.navInvestigate },
  { id: "structure", label: (t) => t.navStructure },
  { id: "chemistry", label: (t) => t.navChemistry },
  { id: "models", label: (t) => t.navModels },
  { id: "about", label: (t) => t.navAbout },
];

export function AppChrome() {
  const t = copy[useWorkspace((s) => s.lang)];
  const page = useWorkspace((s) => s.page);
  const theme = useWorkspace((s) => s.theme);
  const query = useWorkspace((s) => s.query);
  const lang = useWorkspace((s) => s.lang);
  const setPage = useWorkspace((s) => s.setPage);
  const setQuery = useWorkspace((s) => s.setQuery);
  const pinQuery = useWorkspace((s) => s.pinQuery);
  const setPaletteOpen = useWorkspace((s) => s.setPaletteOpen);
  const setLang = useWorkspace((s) => s.setLang);
  const toggleTheme = useWorkspace((s) => s.toggleTheme);

  return (
    <header className="chrome">
      <div className="chrome-row">
        <button className="brand brand-btn" type="button" onClick={() => setPage("investigate")}>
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
          <span className="hint">{t.commandHint}</span>
          <button className="icon-btn" type="button" onClick={() => setPaletteOpen(true)}>
            ⌘K
          </button>
          <button className="icon-btn" type="button" onClick={() => setLang(lang === "zh" ? "en" : "zh")}>
            {lang === "zh" ? "EN" : "中文"}
          </button>
          <button className="icon-btn" type="button" onClick={toggleTheme}>
            {theme === "dark" ? t.themeLight : t.themeDark}
          </button>
        </div>
      </div>
      <div className="chrome-search">
        <div className="omnibox-wrap">
          <svg width="14" height="14" viewBox="0 0 24 24" fill="none" aria-hidden="true">
            <circle cx="11" cy="11" r="6.5" stroke="currentColor" strokeWidth="2" />
            <path d="M16 16.5 21 21" stroke="currentColor" strokeWidth="2" strokeLinecap="round" />
          </svg>
          <input
            className="omnibox"
            value={query}
            placeholder={t.omnibox}
            aria-label={t.omnibox}
            onChange={(e) => setQuery(e.target.value)}
            onKeyDown={(e) => {
              if (e.key === "Enter") pinQuery(query);
            }}
          />
        </div>
      </div>
    </header>
  );
}
