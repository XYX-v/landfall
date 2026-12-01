import { useEffect } from "react";
import { loadDemo } from "./data/loadDemo";
import { copy } from "./i18n";
import { useWorkspace, type Page } from "./store/workspace";
import { AppChrome } from "./ui/AppChrome";
import { CommandPalette } from "./ui/CommandPalette";
import { AboutPage, ChemistryPage, ModelsPage, StructurePage } from "./ui/pages";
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
  const applyUrl = useWorkspace((s) => s.applyUrl);
  const toUrlParams = useWorkspace((s) => s.toUrlParams);
  const setPaletteOpen = useWorkspace((s) => s.setPaletteOpen);
  const setPage = useWorkspace((s) => s.setPage);
  const toggleTheme = useWorkspace((s) => s.toggleTheme);
  const patchLayout = useWorkspace((s) => s.patchLayout);
  const layout = useWorkspace((s) => s.layout);
  const setLang = useWorkspace((s) => s.setLang);
  const setDemo = useWorkspace((s) => s.setDemo);

  useEffect(() => {
    const params = new URLSearchParams(window.location.hash.replace(/^#\/?/, "").replace(/^\?/, ""));
    if ([...params.keys()].length) applyUrl(params);
  }, [applyUrl]);

  useEffect(() => {
    let cancelled = false;
    loadDemo()
      .then((bundle) => {
        if (!cancelled && bundle) setDemo(bundle);
      })
      .catch(() => {
        /* demo JSON is optional until the pipeline writes it */
      });
    return () => {
      cancelled = true;
    };
  }, [setDemo]);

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
  }, [lang, theme, reducedMotion, layout, page, toUrlParams]);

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
      if (!meta && !e.altKey && PAGE_KEYS[e.key] && !(e.target instanceof HTMLInputElement)) {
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
        <div key={page} className="page-frame">
          {page === "investigate" && <Workspace />}
          {page === "structure" && <StructurePage />}
          {page === "chemistry" && <ChemistryPage />}
          {page === "models" && <ModelsPage />}
          {page === "about" && <AboutPage />}
        </div>
      </div>
      <CommandPalette />
    </div>
  );
}
