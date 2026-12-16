import { useEffect } from "react";

export function prefersReducedMotion(): boolean {
  return window.matchMedia("(prefers-reduced-motion: reduce)").matches;
}

export function startRouteTransition(apply: () => void) {
  const doc = document as Document & {
    startViewTransition?: (cb: () => void) => { finished?: Promise<void> };
  };
  if (prefersReducedMotion() || typeof doc.startViewTransition !== "function") {
    apply();
    return;
  }
  doc.startViewTransition(apply);
}

const FOLLOW = ".viewer__canvas-wrap, .hero-trace, .compare-trace__view, .stage";

export function usePointerFollow() {
  useEffect(() => {
    if (prefersReducedMotion()) return;
    const onMove = (e: PointerEvent) => {
      const root = (e.target as HTMLElement | null)?.closest?.(FOLLOW) as HTMLElement | null;
      if (!root) return;
      const r = root.getBoundingClientRect();
      root.style.setProperty("--mx", `${e.clientX - r.left}px`);
      root.style.setProperty("--my", `${e.clientY - r.top}px`);
    };
    window.addEventListener("pointermove", onMove, { passive: true });
    return () => window.removeEventListener("pointermove", onMove);
  }, []);
}
