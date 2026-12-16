import { useEffect } from "react";
import { HashRouter, Navigate, Route, Routes, useLocation, useSearchParams } from "react-router-dom";
import { loadDemo } from "./lib/loadDemo";
import "./styles/tokens.css";
import "./styles/app.css";
import { useSession } from "./store/session";
import { CommandPalette } from "./ui/chrome/CommandPalette";
import { Footer } from "./ui/chrome/Footer";
import { Guide } from "./ui/chrome/Guide";
import { Topbar } from "./ui/chrome/Topbar";
import { About } from "./ui/pages/About";
import { Explore } from "./ui/pages/Explore";
import { Home } from "./ui/pages/Home";
import { Models } from "./ui/pages/Models";
import { NotFound } from "./ui/pages/NotFound";
import { Process } from "./ui/pages/Process";
import { Report } from "./ui/pages/Report";
import type { DemoBundle } from "./lib/types";

export function AppRoutes() {
  return (
    <Routes>
      <Route path="/" element={<Home />} />
      <Route path="/explore" element={<Explore />} />
      <Route path="/m/:gene/:variant" element={<Report />} />
      <Route path="/models" element={<Models />} />
      <Route path="/process" element={<Process />} />
      <Route path="/about" element={<About />} />
      <Route path="/guide" element={<Navigate to="/?guide=1" replace />} />
      <Route path="*" element={<NotFound />} />
    </Routes>
  );
}

function ScrollToTop() {
  const loc = useLocation();
  useEffect(() => {
    window.scrollTo(0, 0);
  }, [loc.pathname]);
  return null;
}

function UrlChrome() {
  const [params] = useSearchParams();
  const lang = useSession((s) => s.lang);
  const theme = useSession((s) => s.theme);
  const reduced = useSession((s) => s.reducedMotion);
  const setLang = useSession((s) => s.setLang);
  const setTheme = useSession((s) => s.setTheme);
  const setGuideOpen = useSession((s) => s.setGuideOpen);
  const setReducedMotion = useSession((s) => s.setReducedMotion);

  useEffect(() => {
    const l = params.get("lang");
    const th = params.get("theme");
    if (l === "zh" || l === "en") setLang(l);
    if (th === "dark" || th === "light") setTheme(th);
    if (params.get("guide") === "1") setGuideOpen(true);
  }, [params, setGuideOpen, setLang, setTheme]);

  useEffect(() => {
    document.documentElement.lang = lang === "zh" ? "zh-CN" : "en";
    document.documentElement.dataset.theme = theme;
    document.documentElement.dataset.reduced = reduced ? "true" : "false";
  }, [lang, reduced, theme]);

  useEffect(() => {
    const mq = window.matchMedia?.("(prefers-reduced-motion: reduce)");
    if (!mq) return;
    const apply = () => {
      if (mq.matches) setReducedMotion(true);
    };
    apply();
    mq.addEventListener?.("change", apply);
    return () => mq.removeEventListener?.("change", apply);
  }, [setReducedMotion]);

  return null;
}

export function AppShell({ initialDemo }: { initialDemo?: DemoBundle | null }) {
  const setDemo = useSession((s) => s.setDemo);
  const setDemoStatus = useSession((s) => s.setDemoStatus);
  const setPaletteOpen = useSession((s) => s.setPaletteOpen);
  const setGuideOpen = useSession((s) => s.setGuideOpen);
  const setSheetOpen = useSession((s) => s.setSheetOpen);

  useEffect(() => {
    if (initialDemo !== undefined) {
      setDemo(initialDemo);
      return;
    }
    let cancelled = false;
    setDemoStatus("loading");
    loadDemo()
      .then((bundle) => {
        if (cancelled) return;
        if (bundle) setDemo(bundle);
        else setDemoStatus("error");
      })
      .catch(() => {
        if (!cancelled) setDemoStatus("error");
      });
    return () => {
      cancelled = true;
    };
  }, [initialDemo, setDemo, setDemoStatus]);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen(true);
      }
      if (e.key === "Escape") {
        setPaletteOpen(false);
        setGuideOpen(false);
        setSheetOpen(false);
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [setGuideOpen, setPaletteOpen, setSheetOpen]);

  return (
    <div className="shell">
      <a className="skip" href="#main">
        Skip
      </a>
      <ScrollToTop />
      <UrlChrome />
      <Topbar />
      <main id="main">
        <AppRoutes />
      </main>
      <Footer />
      <CommandPalette />
      <Guide />
    </div>
  );
}

export function App({ initialDemo }: { initialDemo?: DemoBundle | null }) {
  return (
    <HashRouter>
      <AppShell initialDemo={initialDemo} />
    </HashRouter>
  );
}
