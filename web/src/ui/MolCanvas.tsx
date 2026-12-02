import { useEffect, useRef } from "react";
import { useWorkspace } from "../store/workspace";

const PLUGIN_JS = "https://cdn.jsdelivr.net/npm/pdbe-molstar@3.3.2/build/pdbe-molstar-plugin.js";
const PLUGIN_CSS = "https://cdn.jsdelivr.net/npm/pdbe-molstar@3.3.2/build/pdbe-molstar-light.css";
const MUT_COLOR = "#c9a46a";

type Plugin = {
  render: (el: HTMLElement, options: Record<string, unknown>) => void;
  handleResize?: () => void;
  plugin?: { canvas3d?: { handleResize?: () => void } };
  visual?: {
    select?: (opts: Record<string, unknown>) => void;
    focus?: (data: Array<Record<string, unknown>>, opts?: Record<string, unknown>) => void;
  };
  events?: {
    loadComplete?: { subscribe: (cb: () => void) => { unsubscribe?: () => void } };
    click?: { subscribe: (cb: (ev: Record<string, unknown>) => void) => { unsubscribe?: () => void } };
  };
};

function resizePlugin(plugin: Plugin) {
  try {
    plugin.handleResize?.();
    plugin.plugin?.canvas3d?.handleResize?.();
  } catch {
    /* plugin resize is best-effort */
  }
}

declare global {
  interface Window {
    PDBeMolstarPlugin?: new () => Plugin;
  }
}

let pluginLoading: Promise<void> | null = null;

function loadCss(href: string) {
  if ([...document.styleSheets].some((s) => s.href === href)) return;
  if (document.querySelector(`link[data-molstar="${href}"]`)) return;
  const link = document.createElement("link");
  link.rel = "stylesheet";
  link.href = href;
  link.dataset.molstar = href;
  document.head.appendChild(link);
}

function loadPlugin(): Promise<void> {
  if (window.PDBeMolstarPlugin) return Promise.resolve();
  if (pluginLoading) return pluginLoading;
  pluginLoading = new Promise((resolve, reject) => {
    loadCss(PLUGIN_CSS);
    const existing = document.querySelector(`script[data-molstar="${PLUGIN_JS}"]`);
    if (existing) {
      existing.addEventListener("load", () => resolve());
      existing.addEventListener("error", () => reject(new Error("molstar script failed")));
      return;
    }
    const script = document.createElement("script");
    script.src = PLUGIN_JS;
    script.defer = true;
    script.async = true;
    script.dataset.molstar = PLUGIN_JS;
    script.onload = () => resolve();
    script.onerror = () => reject(new Error("molstar script failed"));
    document.head.appendChild(script);
  });
  return pluginLoading;
}

function residueFromClick(ev: Record<string, unknown> | undefined): number | undefined {
  if (!ev) return undefined;
  const direct = ev.residueNumber ?? ev.seq_id ?? ev.auth_seq_id;
  if (typeof direct === "number") return direct;
  const seq = (ev.seq_id ?? ev.residue) as { seq_number?: number; auth_seq_id?: number } | undefined;
  if (seq && typeof seq.seq_number === "number") return seq.seq_number;
  if (seq && typeof seq.auth_seq_id === "number") return seq.auth_seq_id;
  return undefined;
}

function selectResidue(
  plugin: Plugin,
  residue: number | undefined,
  chain: string | undefined,
  pocketResidues?: number[],
  pocketColor?: string,
  fly = true,
  alphafoldView = false,
) {
  if (!plugin.visual?.select) return;
  const data: Array<Record<string, unknown>> = [];
  for (const pos of pocketResidues ?? []) {
    if (residue && pos === residue) continue;
    data.push({
      struct_asym_id: chain || "A",
      start_residue_number: pos,
      end_residue_number: pos,
      color: pocketColor || "#3bc9db",
      focus: false,
    });
  }
  if (residue) {
    data.push({
      struct_asym_id: chain || "A",
      start_residue_number: residue,
      end_residue_number: residue,
      color: MUT_COLOR,
      focus: false,
      sideChain: true,
      representation: "ball-and-stick",
      tooltip: `p.${residue}`,
    });
  }
  if (!data.length) return;
  // alphafoldView paints pLDDT on load. keepColors tries to preserve it.
  // nonSelectedColor is only used for experimental CIFs (no pLDDT theme).
  const opts: Record<string, unknown> = { data, keepColors: true, keepRepresentations: alphafoldView };
  if (!alphafoldView) {
    opts.nonSelectedColor = { r: 148, g: 156, b: 166 };
  }
  plugin.visual.select(opts);
  if (fly && residue && plugin.visual.focus) {
    try {
      plugin.visual.focus(
        [
          {
            struct_asym_id: chain || "A",
            start_residue_number: Math.max(1, residue - 14),
            end_residue_number: residue + 14,
          },
        ],
        { durationMs: 280 },
      );
    } catch {
      plugin.visual.select({ ...opts, data: data.map((row) => ({ ...row, focus: row.color === MUT_COLOR })) });
    }
  }
}

export function MolCanvas({
  cifUrl,
  residue,
  chain,
  alphafoldView = false,
  pocketResidues,
  pocketColor,
  fallback,
  onResidueClick,
}: {
  cifUrl?: string | null;
  residue?: number;
  chain?: string;
  alphafoldView?: boolean;
  pocketResidues?: number[];
  pocketColor?: string;
  fallback: string;
  onResidueClick?: (pos: number) => void;
}) {
  const host = useRef<HTMLDivElement>(null);
  const pluginRef = useRef<Plugin | null>(null);
  const loadedUrl = useRef<string | null>(null);
  const reducedMotion = useWorkspace((s) => s.reducedMotion);
  const onClickRef = useRef(onResidueClick);
  onClickRef.current = onResidueClick;

  useEffect(() => {
    if (!cifUrl || !host.current) return;
    let cancelled = false;
    loadPlugin()
      .then(() => {
        if (cancelled || !host.current || !window.PDBeMolstarPlugin) return;
        const fly = !useWorkspace.getState().reducedMotion;
        if (loadedUrl.current === cifUrl && pluginRef.current) {
          selectResidue(pluginRef.current, residue, chain, pocketResidues, pocketColor, fly, alphafoldView);
          return;
        }
        host.current.innerHTML = "";
        const plugin = new window.PDBeMolstarPlugin();
        pluginRef.current = plugin;
        loadedUrl.current = cifUrl;
        const paint = () => {
          if (cancelled) return;
          resizePlugin(plugin);
          selectResidue(plugin, residue, chain, pocketResidues, pocketColor, fly, alphafoldView);
        };
        const sub = plugin.events?.loadComplete?.subscribe(() => {
          window.setTimeout(paint, alphafoldView ? 360 : 80);
        });
        const clickSub = plugin.events?.click?.subscribe((ev) => {
          const pos = residueFromClick(ev);
          if (pos) onClickRef.current?.(pos);
        });
        plugin.render(host.current, {
          customData: { url: cifUrl, format: "cif", binary: false },
          alphafoldView,
          bgColor: { r: 5, g: 7, b: 10 },
          hideControls: true,
          pdbeLink: false,
          sequencePanel: false,
          selectColor: { r: 201, g: 164, b: 106 },
          highlightColor: { r: 227, g: 109, b: 74 },
        });
        const ro = new ResizeObserver(() => resizePlugin(plugin));
        ro.observe(host.current);
        return () => {
          ro.disconnect();
          sub?.unsubscribe?.();
          clickSub?.unsubscribe?.();
        };
      })
      .catch(() => {
        /* keep fallback text; do not invent a structure */
      });
    return () => {
      cancelled = true;
    };
  }, [alphafoldView, chain, cifUrl, pocketColor, pocketResidues, residue, reducedMotion]);

  if (!cifUrl) {
    return <p>{fallback}</p>;
  }

  return <div className="mol-host" data-testid="mol-host" ref={host} />;
}
