import { NavLink, useNavigate } from "react-router-dom";
import { copy } from "../../i18n";
import { useSession } from "../../store/session";
import { BrandMark } from "../Brand";

export function Topbar() {
  const lang = useSession((s) => s.lang);
  const theme = useSession((s) => s.theme);
  const t = copy(lang);
  const nav = useNavigate();
  const setLang = useSession((s) => s.setLang);
  const toggleTheme = useSession((s) => s.toggleTheme);
  const setPaletteOpen = useSession((s) => s.setPaletteOpen);
  const setGuideOpen = useSession((s) => s.setGuideOpen);

  return (
    <header className="topbar" data-testid="topbar">
      <NavLink to="/" className="brand" data-testid="nav-home">
        <BrandMark />
        <b>{t.brand}</b>
      </NavLink>
      <nav className="nav-links" aria-label="primary">
        <NavLink to="/explore" data-testid="nav-explore">
          {t.navStart}
        </NavLink>
        <NavLink to="/models" data-testid="nav-models">
          {t.navModels}
        </NavLink>
        <NavLink to="/process" data-testid="nav-process">
          {t.navProcess}
        </NavLink>
        <NavLink to="/about" data-testid="nav-about">
          {t.navAbout}
        </NavLink>
      </nav>
      <div className="top-right">
        <button type="button" className="ghost" onClick={() => setGuideOpen(true)} data-testid="how-to">
          {t.howTo}
        </button>
        <button type="button" className="ghost kbd-btn" onClick={() => setPaletteOpen(true)} data-testid="cmdk" aria-label={t.commandHint}>
          <span className="kbd">{t.commandHint}</span>
        </button>
        <button type="button" className="ghost" onClick={() => setLang(lang === "zh" ? "en" : "zh")} data-testid="lang">
          {lang === "zh" ? "EN" : "中"}
        </button>
        <button type="button" className="ghost" onClick={toggleTheme} data-testid="theme" aria-label={t.themeDark}>
          {theme === "dark" ? t.themeLight : t.themeDark}
        </button>
        <button type="button" className="cta" onClick={() => nav("/explore")} data-testid="cta-start">
          {t.startCta}
        </button>
      </div>
    </header>
  );
}
