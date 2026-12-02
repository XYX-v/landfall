import { NavLink, useNavigate } from "react-router-dom";
import { copy } from "../../i18n";
import { useSession } from "../../store/session";
import { BrandMark } from "../Brand";

export function Topbar() {
  const lang = useSession((s) => s.lang);
  const theme = useSession((s) => s.theme);
  const reduced = useSession((s) => s.reducedMotion);
  const t = copy(lang);
  const nav = useNavigate();
  const setLang = useSession((s) => s.setLang);
  const toggleTheme = useSession((s) => s.toggleTheme);
  const setPaletteOpen = useSession((s) => s.setPaletteOpen);
  const setGuideOpen = useSession((s) => s.setGuideOpen);
  const setReducedMotion = useSession((s) => s.setReducedMotion);

  return (
    <header className="topbar" data-testid="topbar">
      <NavLink to="/" className="brand" data-testid="nav-home">
        <BrandMark />
        <b>{t.brand}</b>
      </NavLink>
      <nav className="nav-links">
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
        <button type="button" className="ghost" onClick={() => setPaletteOpen(true)} data-testid="cmdk" aria-label={t.commandHint}>
          <span className="kbd">{t.commandHint}</span>
        </button>
        <button type="button" className="ghost" onClick={() => setLang(lang === "zh" ? "en" : "zh")} data-testid="lang">
          {t.lang}
        </button>
        <button type="button" className="ghost" onClick={toggleTheme} data-testid="theme">
          {theme === "dark" ? t.themeLight : t.themeDark}
        </button>
        <button
          type="button"
          className="ghost"
          aria-pressed={reduced}
          onClick={() => setReducedMotion(!reduced)}
          data-testid="reduce-motion"
        >
          {t.reduceMotion}
        </button>
        <button type="button" className="cta" onClick={() => nav("/explore")} data-testid="cta-start">
          {t.startCta}
        </button>
      </div>
    </header>
  );
}
