import { useEffect } from "react";
import { loadDemo } from "./data/loadDemo";
import { copy } from "./i18n";
import { PAGES, useWorkspace, type Page } from "./store/workspace";
import { AppChrome } from "./ui/AppChrome";
import { CommandPalette } from "./ui/CommandPalette";
import { Home } from "./ui/Home";
import { Onboarding } from "./ui/Onboarding";
import { AboutPage, ModelsPage, ProcessPage } from "./ui/SitePages";
import { SettingsDialog } from "./ui/SettingsDialog";
import { Workspace } from "./ui/Workspace";

const PAGE_KEYS: Record<string, Page> = {
  "1": "home",
  "2": "explore",
  "3": "models",
  "4": "process",
  "5": "about",
};

export function App() {
  const lang = useWorkspace((s) => s.lang);
  const theme = useWorkspace((s) => s.theme);
  const page = useWorkspace((s) => s.page);
  const reducedMotion = useWorkspace((s) => s.reducedMotion);
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const selectedIsoform = useWorkspace((s) => s.selectedIsoform);
  const evidenceTab = useWorkspace((s) => s.evidenceTab);
  const drawerTab = useWorkspace((s) => s.drawerTab);
  const pinned = useWorkspace((s) => s.pinned);
  const pocketSource = useWorkspace((s) => s.pocketSource);
  const guideOpen = useWorkspace((s) => s.guideOpen);
  const sheetOpen = useWorkspace((s) => s.sheetOpen);
  const applyUrl = useWorkspace((s) => s.applyUrl);
  const toUrlParams = useWorkspace((s) => s.toUrlParams);
  const setPaletteOpen = useWorkspace((s) => s.setPaletteOpen);
  const setGuideOpen = useWorkspace((s) => s.setGuideOpen);
  const setSheetOpen = useWorkspace((s) => s.setSheetOpen);
  const setSettingsOpen = useWorkspace((s) => s.setSettingsOpen);
  const setPage = useWorkspace((s) => s.setPage);
  const toggleTheme = useWorkspace((s) => s.toggleTheme);
  const setLang = useWorkspace((s) => s.setLang);
  const setDemo = useWorkspace((s) => s.setDemo);
  const setDemoStatus = useWorkspace((s) => s.setDemoStatus);
  const setReducedMotion = useWorkspace((s) => s.setReducedMotion);

  useEffect(() => {
    const params = new URLSearchParams(window.location.hash.replace(/^#\/?/, "").replace(/^\?/, ""));
    if ([...params.keys()].length) applyUrl(params);
  }, [applyUrl]);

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

  useEffect(() => {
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
  }, [setDemo, setDemoStatus]);

  useEffect(() => {
    const params = toUrlParams();
    const next = `#/?${params.toString()}`;
    if (window.location.hash !== next) {
      history.replaceState(null, "", next);
    }
    document.documentElement.lang = lang === "zh" ? "zh-CN" : "en";
    document.documentElement.dataset.theme = theme;
    document.documentElement.dataset.motion = reducedMotion ? "off" : "on";
    document.title = `${copy[lang].brand} · ${copy[lang].tagline}`;
  }, [
    lang,
    theme,
    reducedMotion,
    page,
    activeQuery,
    selectedIsoform,
    evidenceTab,
    drawerTab,
    pinned,
    pocketSource,
    guideOpen,
    sheetOpen,
    toUrlParams,
  ]);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const meta = e.ctrlKey || e.metaKey;
      const typing = e.target instanceof HTMLInputElement || e.target instanceof HTMLTextAreaElement;
      if (meta && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen(true);
      }
      if (e.altKey && e.key.toLowerCase() === "d") {
        e.preventDefault();
        toggleTheme();
      }
      if (e.altKey && e.key.toLowerCase() === "l") {
        e.preventDefault();
        setLang(lang === "zh" ? "en" : "zh");
      }
      if (!meta && !e.altKey && PAGE_KEYS[e.key] && !typing) {
        setPage(PAGE_KEYS[e.key]);
      }
      if (e.key === "Escape") {
        setPaletteOpen(false);
        setGuideOpen(false);
        setSheetOpen(false);
        setSettingsOpen(false);
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [lang, setGuideOpen, setLang, setPage, setPaletteOpen, setSettingsOpen, setSheetOpen, toggleTheme]);

  const scrollable = page !== "explore";

  return (
    <div className="shell" data-page={page} data-scroll={scrollable || undefined}>
      <AppChrome />
      <div className="page-stage">
        {page === "home" && <Home />}
        {page === "explore" && <Workspace />}
        {page === "models" && <ModelsPage />}
        {page === "process" && <ProcessPage />}
        {page === "about" && <AboutPage />}
      </div>
      <CommandPalette />
      <SettingsDialog />
      <Onboarding />
    </div>
  );
}

void PAGES;
