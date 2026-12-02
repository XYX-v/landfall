import { useEffect } from "react";
import { loadDemo } from "./data/loadDemo";
import { copy } from "./i18n";
import { useWorkspace, type Page } from "./store/workspace";
import { AppChrome } from "./ui/AppChrome";
import { CommandPalette } from "./ui/CommandPalette";
import { Onboarding } from "./ui/Onboarding";
import { AboutPage, ChemistryPage, ModelsPage, StructurePage } from "./ui/pages";
import { SettingsDialog } from "./ui/SettingsDialog";
import { Workspace } from "./ui/Workspace";

const PAGE_KEYS: Record<string, Page> = {
  "1": "investigate",
  "2": "structure",
  "3": "chemistry",
  "4": "models",
  "5": "about",
};

export function App() {
  const lang = useWorkspace((s) => s.lang);
  const theme = useWorkspace((s) => s.theme);
  const page = useWorkspace((s) => s.page);
  const reducedMotion = useWorkspace((s) => s.reducedMotion);
  const layout = useWorkspace((s) => s.layout);
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const selectedIsoform = useWorkspace((s) => s.selectedIsoform);
  const evidenceTab = useWorkspace((s) => s.evidenceTab);
  const drawerTab = useWorkspace((s) => s.drawerTab);
  const pinned = useWorkspace((s) => s.pinned);
  const applyUrl = useWorkspace((s) => s.applyUrl);
  const toUrlParams = useWorkspace((s) => s.toUrlParams);
  const setPaletteOpen = useWorkspace((s) => s.setPaletteOpen);
  const setPage = useWorkspace((s) => s.setPage);
  const toggleTheme = useWorkspace((s) => s.toggleTheme);
  const patchLayout = useWorkspace((s) => s.patchLayout);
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
    layout,
    page,
    activeQuery,
    selectedIsoform,
    evidenceTab,
    drawerTab,
    pinned,
    toUrlParams,
  ]);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const meta = e.ctrlKey || e.metaKey;
      if (meta && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen(true);
      }
      if (meta && e.key.toLowerCase() === "b") {
        e.preventDefault();
        patchLayout({ leftCollapsed: !layout.leftCollapsed });
      }
      if (meta && e.key.toLowerCase() === "j") {
        e.preventDefault();
        patchLayout({ bottomCollapsed: !layout.bottomCollapsed });
      }
      if (meta && e.key === "\\") {
        e.preventDefault();
        patchLayout({ rightCollapsed: !layout.rightCollapsed });
      }
      if (e.altKey && e.key.toLowerCase() === "d") {
        e.preventDefault();
        toggleTheme();
      }
      if (e.altKey && e.key.toLowerCase() === "l") {
        e.preventDefault();
        setLang(lang === "zh" ? "en" : "zh");
      }
      if (!meta && !e.altKey && PAGE_KEYS[e.key] && !(e.target instanceof HTMLInputElement) && !(e.target instanceof HTMLTextAreaElement)) {
        setPage(PAGE_KEYS[e.key]);
      }
      if (e.key === "Escape") setPaletteOpen(false);
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [layout, lang, patchLayout, setLang, setPage, setPaletteOpen, toggleTheme]);

  return (
    <div className="shell" data-page={page}>
      <AppChrome />
      <div className="page-stage">
        <div className="theater-root">
          <Workspace />
          <div
            className="depth-layer"
            data-open={page !== "investigate"}
            hidden={page === "investigate"}
            aria-hidden={page === "investigate"}
          >
            {page === "structure" && <StructurePage />}
            {page === "chemistry" && <ChemistryPage />}
            {page === "models" && <ModelsPage />}
            {page === "about" && <AboutPage />}
          </div>
        </div>
      </div>
      <CommandPalette />
      <SettingsDialog />
      <Onboarding />
    </div>
  );
}
