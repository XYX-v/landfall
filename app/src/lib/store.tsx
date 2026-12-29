import { createContext, useCallback, useContext, useEffect, useMemo, useRef, useState } from "react";
import type { ReactNode } from "react";
import { loadJson } from "./data";
import { translate, type Lang } from "./i18n";
import { parseHash, patchParams } from "./url";
import type { LookupFile } from "./lookup";
import type { DemoIndex, Meta, QueryRecord } from "./types";

type Theme = "dark" | "light";

type SourceRef = {
  path: string;
  field?: string;
  note?: string;
  kind?: "results" | "docs" | "demo" | "structure";
};

type AppState = {
  lang: Lang;
  theme: Theme;
  setLang: (l: Lang) => void;
  setTheme: (t: Theme) => void;
  toggleLang: () => void;
  toggleTheme: () => void;
  t: (key: string, vars?: Record<string, string | number>) => string;
  index: DemoIndex | null;
  queries: QueryRecord[];
  lookup: LookupFile | null;
  fullSet: Set<string>;
  meta: Meta | null;
  dataError: Error | null;
  paletteOpen: boolean;
  setPaletteOpen: (v: boolean) => void;
  source: SourceRef | null;
  openSource: (s: SourceRef) => void;
  closeSource: () => void;
  toast: string | null;
  showToast: (msg: string) => void;
  installAvailable: boolean;
  install: () => void;
  installed: boolean;
};

const Ctx = createContext<AppState | null>(null);

function initialLang(): Lang {
  const p = parseHash().params.get("lang");
  if (p === "en" || p === "zh") return p;
  const stored = localStorage.getItem("lf.lang");
  return stored === "en" ? "en" : "zh";
}

function initialTheme(): Theme {
  const p = parseHash().params.get("theme");
  if (p === "light" || p === "dark") return p;
  const stored = localStorage.getItem("lf.theme.v2");
  if (stored === "light" || stored === "dark") return stored;
  return "dark";
}

export function AppProvider({ children }: { children: ReactNode }) {
  const [lang, setLangState] = useState<Lang>(initialLang);
  const [theme, setThemeState] = useState<Theme>(initialTheme);
  const [index, setIndex] = useState<DemoIndex | null>(null);
  const [queries, setQueries] = useState<QueryRecord[]>([]);
  const [lookup, setLookup] = useState<LookupFile | null>(null);
  const [meta, setMeta] = useState<Meta | null>(null);
  const [dataError, setDataError] = useState<Error | null>(null);
  const [paletteOpen, setPaletteOpen] = useState(false);
  const [source, setSource] = useState<SourceRef | null>(null);
  const [toast, setToast] = useState<string | null>(null);
  const [installEvent, setInstallEvent] = useState<any>(null);
  const [installed, setInstalled] = useState(false);
  const toastTimer = useRef<number | null>(null);

  useEffect(() => {
    document.documentElement.dataset.theme = theme;
  }, [theme]);

  useEffect(() => {
    document.documentElement.lang = lang === "zh" ? "zh-CN" : "en";
  }, [lang]);

  useEffect(() => {
    let alive = true;
    loadJson<DemoIndex>("demo-data/index.json")
      .then((v) => alive && setIndex(v))
      .catch((e) => alive && setDataError(e));
    loadJson<Meta>("data/meta.json")
      .then((v) => alive && setMeta(v))
      .catch((e) => alive && setDataError(e));
    loadJson<{ queries: QueryRecord[] }>("demo-data/queries.json")
      .then((v) => alive && setQueries(v.queries))
      .catch((e) => alive && setDataError(e));
    loadJson<LookupFile>("demo-data/lookup.json")
      .then((v) => alive && setLookup(v))
      .catch((e) => alive && setDataError(e));
    return () => {
      alive = false;
    };
  }, []);

  useEffect(() => {
    const onPrompt = (e: Event) => {
      e.preventDefault();
      setInstallEvent(e);
    };
    const onInstalled = () => {
      setInstalled(true);
      setInstallEvent(null);
    };
    window.addEventListener("beforeinstallprompt", onPrompt);
    window.addEventListener("appinstalled", onInstalled);
    if (window.matchMedia("(display-mode: standalone)").matches) setInstalled(true);
    return () => {
      window.removeEventListener("beforeinstallprompt", onPrompt);
      window.removeEventListener("appinstalled", onInstalled);
    };
  }, []);

  const setLang = useCallback((l: Lang) => {
    setLangState(l);
    localStorage.setItem("lf.lang", l);
    patchParams({ lang: l === "zh" ? null : l });
  }, []);

  const setTheme = useCallback((t: Theme) => {
    setThemeState(t);
    localStorage.setItem("lf.theme.v2", t);
    patchParams({ theme: t === "dark" ? null : t });
  }, []);

  const toggleLang = useCallback(() => setLang(lang === "zh" ? "en" : "zh"), [lang, setLang]);
  const toggleTheme = useCallback(() => setTheme(theme === "dark" ? "light" : "dark"), [theme, setTheme]);

  const showToast = useCallback((msg: string) => {
    setToast(msg);
    if (toastTimer.current) window.clearTimeout(toastTimer.current);
    toastTimer.current = window.setTimeout(() => setToast(null), 2400);
  }, []);

  const openSource = useCallback((s: SourceRef) => setSource(s), []);
  const closeSource = useCallback(() => setSource(null), []);

  const install = useCallback(() => {
    if (installEvent?.prompt) {
      installEvent.prompt();
      installEvent.userChoice?.finally?.(() => setInstallEvent(null));
    }
  }, [installEvent]);

  const t = useCallback(
    (key: string, vars?: Record<string, string | number>) => translate(lang, key, vars),
    [lang],
  );

  /** "GENE MUT" keys that have a full demo record, used to rank suggestions. */
  const fullSet = useMemo(() => {
    const out = new Set<string>();
    for (const q of queries) {
      const c = q.consequences.find((x) => x.is_mane) ?? q.consequences[0];
      if (c?.aa_ref && c.protein_pos && c.aa_alt) out.add(`${q.gene} ${c.aa_ref}${c.protein_pos}${c.aa_alt}`);
    }
    return out;
  }, [queries]);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPaletteOpen((v) => !v);
        return;
      }
      const el = e.target as HTMLElement | null;
      const typing =
        el &&
        (el.tagName === "INPUT" || el.tagName === "TEXTAREA" || el.tagName === "SELECT" || el.isContentEditable);
      if (e.key === "/" && !typing && !e.metaKey && !e.ctrlKey && !e.altKey) {
        e.preventDefault();
        const box = (document.getElementById("landfall-omnibox") ??
          document.getElementById("landfall-search")) as HTMLInputElement | null;
        if (box) box.focus();
        else setPaletteOpen(true);
        return;
      }
      if (e.key === "Escape") {
        setPaletteOpen(false);
        setSource(null);
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  const value = useMemo<AppState>(
    () => ({
      lang,
      theme,
      setLang,
      setTheme,
      toggleLang,
      toggleTheme,
      t,
      index,
      queries,
      lookup,
      fullSet,
      meta,
      dataError,
      paletteOpen,
      setPaletteOpen,
      source,
      openSource,
      closeSource,
      toast,
      showToast,
      installAvailable: !!installEvent,
      install,
      installed,
    }),
    [lang, theme, setLang, setTheme, toggleLang, toggleTheme, t, index, queries, lookup, fullSet, meta, dataError, paletteOpen, source, openSource, closeSource, toast, showToast, installEvent, install, installed],
  );

  return <Ctx.Provider value={value}>{children}</Ctx.Provider>;
}

export function useApp(): AppState {
  const v = useContext(Ctx);
  if (!v) throw new Error("useApp outside AppProvider");
  return v;
}
