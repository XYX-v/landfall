import { create } from "zustand";
import { persist } from "zustand/middleware";
import type { Lang } from "../i18n";
import type { DemoBundle, PocketSource } from "../lib/types";
import { findQuery } from "../lib/select";

export type Theme = "dark" | "light";
export type EvidenceTab = "clinvar" | "gnomad" | "am" | "gtex";
export type DemoStatus = "idle" | "loading" | "ready" | "error";

export const EVIDENCE_TABS: EvidenceTab[] = ["clinvar", "gnomad", "am", "gtex"];
export const POCKETS: PocketSource[] = ["experimental", "fpocket", "p2rank", "landfall"];

type SessionState = {
  lang: Lang;
  theme: Theme;
  reducedMotion: boolean;
  paletteOpen: boolean;
  guideOpen: boolean;
  sheetOpen: boolean;
  demo: DemoBundle | null;
  demoStatus: DemoStatus;
  pinned: string[];
  setLang: (lang: Lang) => void;
  setTheme: (theme: Theme) => void;
  toggleTheme: () => void;
  setReducedMotion: (value: boolean) => void;
  setPaletteOpen: (open: boolean) => void;
  setGuideOpen: (open: boolean) => void;
  setSheetOpen: (open: boolean) => void;
  setDemo: (demo: DemoBundle | null) => void;
  setDemoStatus: (status: DemoStatus) => void;
  pinQuery: (query: string) => void;
};

export const useSession = create<SessionState>()(
  persist(
    (set, get) => ({
      lang: "zh",
      theme: "dark",
      reducedMotion: false,
      paletteOpen: false,
      guideOpen: false,
      sheetOpen: false,
      demo: null,
      demoStatus: "idle",
      pinned: [],
      setLang: (lang) => set({ lang }),
      setTheme: (theme) => set({ theme }),
      toggleTheme: () => set({ theme: get().theme === "dark" ? "light" : "dark" }),
      setReducedMotion: (reducedMotion) => set({ reducedMotion }),
      setPaletteOpen: (paletteOpen) => set({ paletteOpen }),
      setGuideOpen: (guideOpen) => set({ guideOpen }),
      setSheetOpen: (sheetOpen) => set({ sheetOpen }),
      setDemo: (demo) => set({ demo, demoStatus: demo ? "ready" : "error" }),
      setDemoStatus: (demoStatus) => set({ demoStatus }),
      pinQuery: (query) => {
        const text = query.trim();
        if (!text) return;
        const prev = get().pinned;
        if (prev.includes(text)) return;
        set({ pinned: [...prev, text].slice(-6) });
      },
    }),
    {
      name: "landfall.site.v1",
      partialize: (s) => ({
        lang: s.lang,
        theme: s.theme,
        reducedMotion: s.reducedMotion,
        pinned: s.pinned,
      }),
    },
  ),
);

export function queryStatus(demo: DemoBundle | null, query: string): "resolved" | "unresolved" | "pending" {
  const hit = demo ? findQuery(demo.queries, query) : undefined;
  if (!hit) return "pending";
  return hit.status === "resolved" ? "resolved" : "unresolved";
}
