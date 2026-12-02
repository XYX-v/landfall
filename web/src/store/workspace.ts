import { create } from "zustand";
import { persist } from "zustand/middleware";
import type { DemoBundle, DemoQuery, GeneBundle, PocketSource } from "../data/types";
import { findQuery } from "../data/select";
import type { Lang } from "../i18n";

export type EvidenceTab = "clinvar" | "gnomad" | "am" | "chembl" | "gtex" | "eval";
export type DrawerTab = "compare" | "timeline" | "export" | "log";
export type Theme = "dark" | "light";
export type Page = "home" | "explore" | "models" | "process" | "about";
export type ChemDock = "tray" | "right";
export type DemoStatus = "idle" | "loading" | "ready" | "error";
export type ExploreStep = 1 | 2 | 3 | 4;

export const PAGES: Page[] = ["home", "explore", "models", "process", "about"];
export const EVIDENCE_TABS: EvidenceTab[] = ["clinvar", "gnomad", "am", "chembl", "gtex", "eval"];
export const DRAWER_TABS: DrawerTab[] = ["compare", "timeline", "export", "log"];

const LEGACY_PAGES: Record<string, Page> = {
  investigate: "explore",
  structure: "explore",
  chemistry: "explore",
};

export type Layout = {
  leftWidth: number;
  rightWidth: number;
  bottomHeight: number;
  trackHeight: number;
  proteinHeight: number;
  chemHeight: number;
  leftCollapsed: boolean;
  rightCollapsed: boolean;
  bottomCollapsed: boolean;
  chemDock: ChemDock;
};

export const DEFAULT_LAYOUT: Layout = {
  leftWidth: 252,
  rightWidth: 300,
  bottomHeight: 176,
  trackHeight: 88,
  proteinHeight: 96,
  chemHeight: 132,
  leftCollapsed: false,
  rightCollapsed: false,
  bottomCollapsed: true,
  chemDock: "tray",
};

export type PendingVariant = {
  query: string;
  status: "pending" | "resolved" | "unresolved";
};

export type TimelineEvent = {
  at: number;
  kind: string;
  detail: string;
};

type WorkspaceState = {
  lang: Lang;
  theme: Theme;
  page: Page;
  layout: Layout;
  query: string;
  paletteOpen: boolean;
  aboutOpen: boolean;
  settingsOpen: boolean;
  guideOpen: boolean;
  sheetOpen: boolean;
  exploreStep: ExploreStep;
  evidenceTab: EvidenceTab;
  drawerTab: DrawerTab;
  pinned: PendingVariant[];
  candidates: string[];
  activeQuery: string | null;
  selectedIsoform: string | null;
  pocketSource: PocketSource;
  demo: DemoBundle | null;
  demoStatus: DemoStatus;
  reducedMotion: boolean;
  notes: string;
  timeline: TimelineEvent[];
  focusPos: number | null;
  poseNote: string | null;
  demoPlaying: boolean;
  setLang: (lang: Lang) => void;
  setTheme: (theme: Theme) => void;
  setPage: (page: Page) => void;
  toggleTheme: () => void;
  setQuery: (query: string) => void;
  setPaletteOpen: (open: boolean) => void;
  setAboutOpen: (open: boolean) => void;
  setSettingsOpen: (open: boolean) => void;
  setGuideOpen: (open: boolean) => void;
  setSheetOpen: (open: boolean) => void;
  setExploreStep: (step: ExploreStep) => void;
  setEvidenceTab: (tab: EvidenceTab) => void;
  setDrawerTab: (tab: DrawerTab) => void;
  setReducedMotion: (value: boolean) => void;
  setNotes: (notes: string) => void;
  setFocusPos: (pos: number | null) => void;
  setPoseNote: (note: string | null) => void;
  setDemoPlaying: (playing: boolean) => void;
  pushTimeline: (kind: string, detail: string) => void;
  patchLayout: (patch: Partial<Layout>) => void;
  resetLayout: () => void;
  pinQuery: (query: string) => void;
  addCandidate: (query: string) => void;
  setDemo: (demo: DemoBundle | null) => void;
  setDemoStatus: (status: DemoStatus) => void;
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
    trackHeight: Math.min(240, Math.max(56, layout.trackHeight)),
    proteinHeight: Math.min(260, Math.max(64, layout.proteinHeight)),
    chemHeight: Math.min(280, Math.max(96, layout.chemHeight)),
    leftCollapsed: layout.leftCollapsed,
    rightCollapsed: layout.rightCollapsed,
    bottomCollapsed: layout.bottomCollapsed,
    chemDock: layout.chemDock === "right" ? "right" : "tray",
  };
}

function parsePins(raw: string | null): string[] {
  if (!raw) return [];
  return raw
    .split("|")
    .map((item) => decodeURIComponent(item).trim())
    .filter(Boolean);
}

export function parsePage(raw: string | null): Page | undefined {
  if (raw === "home" || raw === "explore" || raw === "models" || raw === "process" || raw === "about") return raw;
  if (raw && LEGACY_PAGES[raw]) return LEGACY_PAGES[raw];
  return undefined;
}

export const useWorkspace = create<WorkspaceState>()(
  persist(
    (set, get) => ({
      lang: "zh",
      theme: "dark",
      page: "home",
      layout: { ...DEFAULT_LAYOUT },
      query: "",
      paletteOpen: false,
      aboutOpen: false,
      settingsOpen: false,
      guideOpen: false,
      sheetOpen: false,
      exploreStep: 1,
      evidenceTab: "clinvar",
      drawerTab: "log",
      pinned: [],
      candidates: [],
      activeQuery: null,
      selectedIsoform: null,
      pocketSource: "experimental",
      demo: null,
      demoStatus: "idle",
      reducedMotion: false,
      notes: "",
      timeline: [],
      focusPos: null,
      poseNote: null,
      demoPlaying: false,
      setLang: (lang) => set({ lang }),
      setTheme: (theme) => set({ theme }),
      setPage: (page) => set({ page }),
      toggleTheme: () => set({ theme: get().theme === "dark" ? "light" : "dark" }),
      setQuery: (query) => set({ query }),
      setPaletteOpen: (paletteOpen) => set({ paletteOpen }),
      setAboutOpen: (aboutOpen) => set({ aboutOpen }),
      setSettingsOpen: (settingsOpen) => set({ settingsOpen }),
      setGuideOpen: (guideOpen) => set({ guideOpen }),
      setSheetOpen: (sheetOpen) => set({ sheetOpen }),
      setExploreStep: (exploreStep) => set({ exploreStep }),
      setEvidenceTab: (evidenceTab) => set({ evidenceTab }),
      setDrawerTab: (drawerTab) => set({ drawerTab }),
      setReducedMotion: (reducedMotion) => set({ reducedMotion }),
      setNotes: (notes) => set({ notes }),
      setFocusPos: (focusPos) => set({ focusPos }),
      setPoseNote: (poseNote) => set({ poseNote }),
      setDemoPlaying: (demoPlaying) => set({ demoPlaying }),
      setDemoStatus: (demoStatus) => set({ demoStatus }),
      pushTimeline: (kind, detail) => {
        const event: TimelineEvent = { at: Date.now(), kind, detail };
        set({ timeline: [...get().timeline, event].slice(-80) });
      },
      patchLayout: (patch) => set({ layout: clampLayout({ ...get().layout, ...patch }) }),
      resetLayout: () => set({ layout: { ...DEFAULT_LAYOUT } }),
      addCandidate: (query) => {
        const text = query.trim();
        if (!text) return;
        const prev = get().candidates;
        if (prev.includes(text)) return;
        set({ candidates: [...prev, text] });
        get().pushTimeline("candidate", text);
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
          page: "explore",
          activeQuery: pin.query,
          selectedIsoform: isoform ?? null,
          query: pin.query,
          focusPos: null,
          poseNote: null,
          exploreStep: 2,
        });
        get().pushTimeline("pin", pin.query);
      },
      setDemo: (demo) => {
        const pinned = get().pinned.map((v) => resolvePin(v.query, demo));
        const activeQuery = get().activeQuery ?? pinned[0]?.query ?? null;
        const hit = demo && activeQuery ? findQuery(demo.queries, activeQuery) : undefined;
        set({
          demo,
          demoStatus: demo ? "ready" : get().demoStatus === "loading" ? "error" : "idle",
          pinned,
          activeQuery,
          selectedIsoform: hit?.active_transcript_id ?? get().selectedIsoform,
        });
      },
      setActiveQuery: (activeQuery) => {
        const hit = get().demo && activeQuery ? findQuery(get().demo!.queries, activeQuery) : undefined;
        set({
          activeQuery,
          selectedIsoform: hit?.active_transcript_id ?? get().selectedIsoform,
          focusPos: null,
          poseNote: null,
        });
        if (activeQuery) get().pushTimeline("active", activeQuery);
      },
      setSelectedIsoform: (selectedIsoform) => {
        set({ selectedIsoform, poseNote: null });
        if (selectedIsoform) get().pushTimeline("isoform", selectedIsoform);
      },
      setPocketSource: (pocketSource) => {
        set({ pocketSource });
        get().pushTimeline("pocket", pocketSource);
      },
      applyUrl: (params) => {
        const patch: Partial<WorkspaceState> = {};
        const lang = params.get("lang");
        const theme = params.get("theme");
        if (lang === "zh" || lang === "en") patch.lang = lang;
        if (theme === "dark" || theme === "light") patch.theme = theme;
        const page = parsePage(params.get("page"));
        if (page) patch.page = page;
        const pocket = params.get("pocket");
        if (pocket === "experimental" || pocket === "fpocket" || pocket === "p2rank" || pocket === "landfall") {
          patch.pocketSource = pocket;
        }
        const ev = params.get("ev");
        if (ev && (EVIDENCE_TABS as string[]).includes(ev)) patch.evidenceTab = ev as EvidenceTab;
        const drawer = params.get("drawer");
        if (drawer && (DRAWER_TABS as string[]).includes(drawer)) {
          patch.drawerTab = drawer as DrawerTab;
        }
        const iso = params.get("iso");
        if (iso) patch.selectedIsoform = iso;
        const q = params.get("q");
        if (q) {
          patch.query = q;
          patch.activeQuery = q;
          patch.exploreStep = 2;
        }
        const pinNames = parsePins(params.get("pins"));
        if (q && !pinNames.includes(q)) pinNames.push(q);
        if (pinNames.length) {
          patch.pinned = pinNames.map((name) => resolvePin(name, get().demo));
        }
        const guide = params.get("guide");
        if (guide === "1") patch.guideOpen = true;
        if (guide === "0") patch.guideOpen = false;
        const step = Number(params.get("step"));
        if (step === 1 || step === 2 || step === 3 || step === 4) patch.exploreStep = step;
        if (drawer && (DRAWER_TABS as string[]).includes(drawer)) patch.sheetOpen = true;
        set(patch);
      },
      toUrlParams: () => {
        const s = get();
        const p = new URLSearchParams();
        p.set("lang", s.lang);
        p.set("theme", s.theme);
        p.set("page", s.page);
        if (s.activeQuery) p.set("q", s.activeQuery);
        if (s.selectedIsoform) p.set("iso", s.selectedIsoform);
        if (s.evidenceTab !== "clinvar") p.set("ev", s.evidenceTab);
        if (s.pinned.length) p.set("pins", s.pinned.map((v) => encodeURIComponent(v.query)).join("|"));
        if (s.pocketSource !== "experimental") p.set("pocket", s.pocketSource);
        if (s.guideOpen) p.set("guide", "1");
        if (s.sheetOpen && s.drawerTab !== "log") p.set("drawer", s.drawerTab);
        return p;
      },
    }),
    {
      name: "landfall.workspace.v7",
      version: 7,
      partialize: (state) => ({
        lang: state.lang,
        theme: state.theme,
        page: state.page,
        query: state.query,
        evidenceTab: state.evidenceTab,
        drawerTab: state.drawerTab,
        pinned: state.pinned,
        candidates: state.candidates,
        reducedMotion: state.reducedMotion,
        notes: state.notes,
        activeQuery: state.activeQuery,
        selectedIsoform: state.selectedIsoform,
        pocketSource: state.pocketSource,
      }),
      migrate: (persisted) => {
        const raw = (persisted ?? {}) as Record<string, unknown>;
        const page = parsePage(typeof raw.page === "string" ? raw.page : null) ?? "home";
        return { ...raw, page };
      },
    },
  ),
);
