export const BASE = import.meta.env.BASE_URL || "/";

/** URL for a file under public/, honouring Vite's base path. */
export function asset(rel: string): string {
  return `${BASE}${rel.replace(/^\/+/, "")}`;
}

export type RouteState = {
  path: string;
  segments: string[];
  params: URLSearchParams;
  raw: string;
};

export function parseHash(hash = window.location.hash): RouteState {
  const raw = hash.replace(/^#/, "") || "/";
  const [pathPart, queryPart = ""] = raw.split("?");
  const clean = pathPart.startsWith("/") ? pathPart : `/${pathPart}`;
  return {
    path: clean,
    segments: clean.split("/").filter(Boolean).map(decodeURIComponent),
    params: new URLSearchParams(queryPart),
    raw,
  };
}

export function navigate(to: string, opts: { replace?: boolean } = {}) {
  const target = to.startsWith("#") ? to : `#${to.startsWith("/") ? to : `/${to}`}`;
  if (window.location.hash === target) return;
  if (opts.replace) {
    history.replaceState(null, "", target);
    window.dispatchEvent(new HashChangeEvent("hashchange"));
  } else {
    window.location.hash = target;
  }
}

export function hrefFor(path: string, params?: Record<string, string | null | undefined>): string {
  const qs = new URLSearchParams();
  for (const [k, v] of Object.entries(params ?? {})) {
    if (v !== null && v !== undefined && v !== "") qs.set(k, v);
  }
  const q = qs.toString();
  return `#${path}${q ? `?${q}` : ""}`;
}

/** Update the current hash query without navigation (keeps page scroll). */
export function patchParams(patch: Record<string, string | null | undefined>) {
  const current = parseHash();
  for (const [k, v] of Object.entries(patch)) {
    if (v === null || v === undefined || v === "") current.params.delete(k);
    else current.params.set(k, v);
  }
  const q = current.params.toString();
  const next = `#${current.path}${q ? `?${q}` : ""}`;
  history.replaceState(null, "", next);
}

export function routeKey(route: RouteState): string {
  return `${route.segments.join("/")}?${route.params.toString()}`;
}
