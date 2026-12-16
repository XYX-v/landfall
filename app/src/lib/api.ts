/** Optional local lookup API. Static Pages never require it. */

const DEFAULTS = ["http://127.0.0.1:8000", "http://localhost:8000"];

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

export async function probeApi(timeoutMs = 700): Promise<string | null> {
  if (cachedBase !== undefined) return cachedBase;
  if (inflight) return inflight;
  inflight = (async () => {
    for (const base of bases()) {
      const ctrl = new AbortController();
      const t = window.setTimeout(() => ctrl.abort(), timeoutMs);
      try {
        const r = await fetch(`${base.replace(/\/$/, "")}/health`, { signal: ctrl.signal });
        if (r.ok) {
          cachedBase = base.replace(/\/$/, "");
          return cachedBase;
        }
      } catch {
        /* static demo: API is optional */
      } finally {
        window.clearTimeout(t);
      }
    }
    cachedBase = null;
    return null;
  })();
  const out = await inflight;
  inflight = null;
  return out;
}

export async function liveLookup(q: string): Promise<{ base: string; payload: LiveLookup } | { base: null; payload: null }> {
  const text = q.trim();
  if (!text) return { base: null, payload: null };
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

export function liveHref(payload: LiveLookup): string | null {
  const gene = payload.gene;
  const pos = payload.protein_pos;
  const ref = payload.aa_ref;
  const alt = payload.aa_alt;
  if (!gene || pos == null || !ref || !alt) return null;
  if (payload.status === "unrecognized" || payload.status === "not_in_demo") return null;
  return `#/v/${encodeURIComponent(gene)}/${encodeURIComponent(`${ref}${pos}${alt}`)}`;
}
