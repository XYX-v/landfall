/** Optional local lookup API. Public Pages never fetch it until the user asks. */

const DEFAULTS = ["http://127.0.0.1:8000", "http://localhost:8000"];
const OPT_KEY = "landfall.localApi";
const EVENT = "landfall-api";

export type LiveLookup = {
  status: string;
  disclaimer?: string;
  gene?: string | null;
  query?: string | null;
  protein_pos?: number | null;
  aa_ref?: string | null;
  aa_alt?: string | null;
  missing?: boolean;
  error?: string | null;
  l1?: { missing?: boolean; p?: number | null };
  l2?: { missing?: boolean; p?: number | null };
  source?: string;
};

let cachedBase: string | null | undefined;
let inflight: Promise<string | null> | null = null;

function bases(): string[] {
  const extra = (import.meta as { env?: { VITE_LANDFALL_API?: string } }).env?.VITE_LANDFALL_API;
  return [extra, ...DEFAULTS].filter((x): x is string => !!x);
}

export function isPublicHost(): boolean {
  if (typeof window === "undefined") return true;
  const h = window.location.hostname;
  return h !== "localhost" && h !== "127.0.0.1" && h !== "[::1]";
}

export function wantsLocalApi(): boolean {
  try {
    return sessionStorage.getItem(OPT_KEY) === "1";
  } catch {
    return false;
  }
}

function emitApi() {
  cachedBase = undefined;
  inflight = null;
  window.dispatchEvent(new Event(EVENT));
}

export function subscribeLocalApi(fn: () => void): () => void {
  window.addEventListener(EVENT, fn);
  return () => window.removeEventListener(EVENT, fn);
}

export function setWantsLocalApi(on: boolean) {
  try {
    if (on) sessionStorage.setItem(OPT_KEY, "1");
    else sessionStorage.removeItem(OPT_KEY);
  } catch {
    /* private mode */
  }
  emitApi();
}

async function ping(url: string, timeoutMs: number): Promise<boolean> {
  const ctrl = new AbortController();
  const t = window.setTimeout(() => ctrl.abort(), timeoutMs);
  try {
    const r = await fetch(url, { signal: ctrl.signal });
    return r.ok;
  } catch {
    return false;
  } finally {
    window.clearTimeout(t);
  }
}

export async function probeApi(timeoutMs = 700): Promise<string | null> {
  if (cachedBase !== undefined) return cachedBase;
  if (inflight) return inflight;
  inflight = (async () => {
    if (isPublicHost() && !wantsLocalApi()) {
      cachedBase = null;
      return null;
    }
    if (!isPublicHost()) {
      const origin = window.location.origin.replace(/\/$/, "");
      if (await ping(`${origin}/health`, timeoutMs)) {
        cachedBase = origin;
        return cachedBase;
      }
    }
    if (isPublicHost() && !wantsLocalApi()) {
      cachedBase = null;
      return null;
    }
    for (const base of bases()) {
      if (await ping(`${base.replace(/\/$/, "")}/health`, timeoutMs)) {
        cachedBase = base.replace(/\/$/, "");
        return cachedBase;
      }
    }
    cachedBase = null;
    return null;
  })();
  const out = await inflight;
  inflight = null;
  return out;
}

export async function enableLocalApi(): Promise<string | null> {
  setWantsLocalApi(true);
  cachedBase = undefined;
  inflight = null;
  return probeApi();
}

export function disableLocalApi() {
  setWantsLocalApi(false);
  cachedBase = null;
  inflight = null;
}

export async function liveLookup(q: string): Promise<{ base: string; payload: LiveLookup } | { base: null; payload: null }> {
  const text = q.trim();
  if (!text) return { base: null, payload: null };
  if (isPublicHost() && !wantsLocalApi()) return { base: null, payload: null };
  const base = await probeApi();
  if (!base) return { base: null, payload: null };
  const ctrl = new AbortController();
  const t = window.setTimeout(() => ctrl.abort(), 2500);
  try {
    const r = await fetch(`${base}/v1/query?q=${encodeURIComponent(text)}`, { signal: ctrl.signal });
    const payload = (await r.json()) as LiveLookup;
    return { base, payload };
  } catch {
    return { base, payload: { status: "unreachable", error: "lookup request failed" } };
  } finally {
    window.clearTimeout(t);
  }
}

export async function liveAnnotate(
  items: Array<{ id?: string; query: string }>,
  opts: { scope?: "demo" | "panel" } = {},
): Promise<{ base: string | null; payload: unknown | null; error?: string }> {
  if (!items.length) return { base: null, payload: null, error: "empty" };
  if (isPublicHost() && !wantsLocalApi()) return { base: null, payload: null, error: "opt-in" };
  const base = await probeApi(2500);
  if (!base) return { base: null, payload: null, error: "unreachable" };
  const ctrl = new AbortController();
  const t = window.setTimeout(() => ctrl.abort(), 20000);
  try {
    const r = await fetch(`${base}/v1/annotate`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        rows: items.map((item) => ({ id: item.id, query: item.query })),
        scope: opts.scope || "demo",
      }),
      signal: ctrl.signal,
    });
    const payload = await r.json();
    if (!r.ok) return { base, payload: null, error: payload?.error || `HTTP ${r.status}` };
    return { base, payload };
  } catch {
    return { base, payload: null, error: "annotate request failed" };
  } finally {
    window.clearTimeout(t);
  }
}

export function liveHref(payload: LiveLookup): string | null {
  const gene = payload.gene;
  const pos = payload.protein_pos;
  const ref = payload.aa_ref;
  const alt = payload.aa_alt;
  if (!gene || pos == null || !ref || !alt) return null;
  if (payload.status === "unrecognized" || payload.status === "not_in_demo") return null;
  return `#/v/${encodeURIComponent(gene)}/${encodeURIComponent(`${ref}${pos}${alt}`)}`;
}
