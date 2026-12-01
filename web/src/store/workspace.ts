import { create } from "zustand";
import { persist } from "zustand/middleware";
import type { DemoBundle, DemoQuery, GeneBundle, PocketSource } from "../data/types";
import { findQuery } from "../data/select";
import type { Lang } from "../i18n";

export type EvidenceTab = "clinvar" | "gnomad" | "am" | "chembl" | "gtex" | "eval";
export type DrawerTab = "compare" | "timeline" | "export" | "log";
export type Theme = "dark" | "light";
export type Page = "investigate" | "structure" | "chemistry" | "models" | "about";

export const PAGES: Page[] = ["investigate", "structure", "chemistry", "models", "about"];

export type Layout = {
  leftWidth: number;
  rightWidth: number;
  bottomHeight: number;
  trackHeight: number;
  proteinHeight: number;
  leftCollapsed: boolean;
  rightCollapsed: boolean;
  bottomCollapsed: boolean;
};

export const DEFAULT_LAYOUT: Layout = {
  leftWidth: 252,
  rightWidth: 300,
  bottomHeight: 176,
  trackHeight: 128,
  proteinHeight: 148,
  leftCollapsed: false,
  rightCollapsed: false,
  bottomCollapsed: true,
};

export type PendingVariant = {
  query: string;
  status: "pending" | "resolved" | "unresolved";
};

type WorkspaceState = {
  lang: Lang;
  theme: Theme;
  page: Page;
  layout: Layout;
  query: string;
  paletteOpen: boolean;
  aboutOpen: boolean;
  evidenceTab: EvidenceTab;
  drawerTab: DrawerTab;
  pinned: PendingVariant[];
  candidates: string[];
  activeQuery: string | null;
  selectedIsoform: string | null;
  pocketSource: PocketSource;
  demo: DemoBundle | null;
  reducedMotion: boolean;
  setLang: (lang: Lang) => void;
  setTheme: (theme: Theme) => void;
  setPage: (page: Page) => void;
  toggleTheme: () => void;
  setQuery: (query: string) => void;
  setPaletteOpen: (open: boolean) => void;
  setAboutOpen: (open: boolean) => void;
  setEvidenceTab: (tab: EvidenceTab) => void;
  setDrawerTab: (tab: DrawerTab) => void;
  patchLayout: (patch: Partial<Layout>) => void;
  resetLayout: () => void;
  pinQuery: (query: string) => void;
  addCandidate: (query: string) => void;
  setDemo: (demo: DemoBundle | null) => void;
  setActiveQuery: (query: string | null) => void;
  setSelectedIsoform: (id: string | null) => void;
  setPocketSource: (source: PocketSource) => void;
  applyUrl: (params: URLSearchParams) => void;
  toUrlParams: () => URLSearchParams;
};

export function resolvePin(query: string, demo: DemoBundle | null): PendingVariant {
  const hit = demo ? findQuery(demo.queries, query) : undefined;
  if (!hit) return { query, status: "pending" };
  if (hit.status === "resolved") return { query: hit.query, status: "resolved" };
  return { query: hit.query, status: "unresolved" };
}

export function activeDemoQuery(state: { demo: DemoBundle | null; activeQuery: string | null }): DemoQuery | undefined {
  if (!state.demo || !state.activeQuery) return undefined;
  return findQuery(state.demo.queries, state.activeQuery);
}

export function activeGeneBundle(state: { demo: DemoBundle | null; activeQuery: string | null }): GeneBundle | undefined {
  const q = activeDemoQuery(state);
  if (!q?.gene || !state.demo) return undefined;
  return state.demo.genes[q.gene];
}

function clampLayout(layout: Layout): Layout {
  return {
    leftWidth: Math.min(420, Math.max(180, layout.leftWidth)),
    rightWidth: Math.min(480, Math.max(220, layout.rightWidth)),
    bottomHeight: Math.min(360, Math.max(120, layout.bottomHeight)),
    trackHeight: Math.min(240, Math.max(72, layout.trackHeight)),
    proteinHeight: Math.min(260, Math.max(80, layout.proteinHeight)),
    leftCollapsed: layout.leftCollapsed,
    rightCollapsed: layout.rightCollapsed,
    bottomCollapsed: layout.bottomCollapsed,
  };
}

export const useWorkspace = create<WorkspaceState>()(
  persist(
    (set, get) => ({
      lang: "zh",
      theme: "light",
      page: "investigate",
      layout: { ...DEFAULT_LAYOUT },
      query: "",
      paletteOpen: false,
      aboutOpen: false,
      evidenceTab: "clinvar",
      drawerTab: "log",
      pinned: [],
      candidates: [],
      activeQuery: null,
      selectedIsoform: null,
      pocketSource: "experimental",
      demo: null,
      reducedMotion: false,
      setLang: (lang) => set({ lang }),
      setTheme: (theme) => set({ theme }),
      setPage: (page) => set({ page }),
      toggleTheme: () => set({ theme: get().theme === "dark" ? "light" : "dark" }),
      setQuery: (query) => set({ query }),
      setPaletteOpen: (paletteOpen) => set({ paletteOpen }),
      setAboutOpen: (aboutOpen) => set({ aboutOpen }),
      setEvidenceTab: (evidenceTab) => set({ evidenceTab }),
      setDrawerTab: (drawerTab) => set({ drawerTab }),
      patchLayout: (patch) =>
        set({ layout: clampLayout({ ...get().layout, ...patch }) }),
      resetLayout: () => set({ layout: { ...DEFAULT_LAYOUT } }),
      addCandidate: (query) => {
        const text = query.trim();
        if (!text) return;
        const prev = get().candidates;
        if (prev.includes(text)) return;
        set({ candidates: [...prev, text] });
      },
      pinQuery: (query) => {
        const text = query.trim();
        if (!text) return;
        const demo = get().demo;
        const pin = resolvePin(text, demo);
        const hit = demo ? findQuery(demo.queries, text) : undefined;
        const isoform = hit?.active_transcript_id ?? get().selectedIsoform;
        const exists = get().pinned.some((v) => v.query === pin.query);
        set({
          pinned: exists ? get().pinned.map((v) => (v.query === pin.query ? pin : v)) : [...get().pinned, pin],
          page: "investigate",
          activeQuery: pin.query,
          selectedIsoform: isoform ?? null,
          query: pin.query,
        });
      },
      setDemo: (demo) => {
        const pinned = get().pinned.map((v) => resolvePin(v.query, demo));
        const activeQuery = get().activeQuery ?? pinned[0]?.query ?? null;
        const hit = demo && activeQuery ? findQuery(demo.queries, activeQuery) : undefined;
        set({
          demo,
          pinned,
          activeQuery,
          selectedIsoform: hit?.active_transcript_id ?? get().selectedIsoform,
        });
      },
      setActiveQuery: (activeQuery) => {
        const hit = get().demo && activeQuery ? findQuery(get().demo!.queries, activeQuery) : undefined;
        set({ activeQuery, selectedIsoform: hit?.active_transcript_id ?? get().selectedIsoform });
      },
      setSelectedIsoform: (selectedIsoform) => set({ selectedIsoform }),
      setPocketSource: (pocketSource) => set({ pocketSource }),
      applyUrl: (params) => {
        const patch: Partial<WorkspaceState> = {};
        const lang = params.get("lang");
        const theme = params.get("theme");
        if (lang === "zh" || lang === "en") patch.lang = lang;
        if (theme === "dark" || theme === "light") patch.theme = theme;
        const page = params.get("page");
        if (page === "investigate" || page === "structure" || page === "chemistry" || page === "models" || page === "about") {
          patch.page = page;
        }
        const pocket = params.get("pocket");
        if (pocket === "experimental" || pocket === "fpocket" || pocket === "p2rank" || pocket === "landfall") {
          patch.pocketSource = pocket;
        }
        const layout = { ...get().layout };
        const num = (key: string, fallback: number) => {
          const v = params.get(key);
          return v ? Number(v) : fallback;
        };
        layout.leftWidth = num("left", layout.leftWidth);
        layout.rightWidth = num("right", layout.rightWidth);
        layout.bottomHeight = num("bottom", layout.bottomHeight);
        if (params.get("leftOff") === "1") layout.leftCollapsed = true;
        if (params.get("rightOff") === "1") layout.rightCollapsed = true;
        if (params.get("bottomOn") === "1") layout.bottomCollapsed = false;
        patch.layout = clampLayout(layout);
        set(patch);
      },
      toUrlParams: () => {
        const s = get();
        const p = new URLSearchParams();
        p.set("lang", s.lang);
        p.set("theme", s.theme);
        p.set("page", s.page);
        if (s.pocketSource !== "experimental") p.set("pocket", s.pocketSource);
        p.set("left", String(Math.round(s.layout.leftWidth)));
        p.set("right", String(Math.round(s.layout.rightWidth)));
        p.set("bottom", String(Math.round(s.layout.bottomHeight)));
        if (s.layout.leftCollapsed) p.set("leftOff", "1");
        if (s.layout.rightCollapsed) p.set("rightOff", "1");
        if (!s.layout.bottomCollapsed) p.set("bottomOn", "1");
        return p;
      },
    }),
    {
      name: "landfall.workspace.v5",
      partialize: (state) => ({
        lang: state.lang,
        theme: state.theme,
        page: state.page,
        layout: state.layout,
        query: state.query,
        evidenceTab: state.evidenceTab,
        drawerTab: state.drawerTab,
        pinned: state.pinned,
        candidates: state.candidates,
        reducedMotion: state.reducedMotion,
        activeQuery: state.activeQuery,
        selectedIsoform: state.selectedIsoform,
        pocketSource: state.pocketSource,
      }),
    },
  ),
);
