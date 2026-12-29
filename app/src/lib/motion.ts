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
