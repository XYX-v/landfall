import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import type { GeneBundle, StructurePayload } from "../lib/types";
import { useApp } from "../lib/store";
import { fmt, plddtHex } from "../lib/format";
import { drawMutationPin, isLightTheme } from "../lib/drawPin";
import { loadCifAtoms, type CifAtom } from "../lib/mmcif";
import { neighborResidues } from "../lib/landing";
import { prefersReducedMotion } from "../lib/motion";
import { cx } from "./ui";

type Mode = "af" | "xp";
type ColorMode = "plddt" | "l2";

type Pt = { x: number; y: number; z: number; plddt?: number | null; pos: number };

/** One settling turn on arrival, then the model rests. Never a permanent loop. */
const SPIN_START = 0.0075;
const SPIN_DECAY = 0.976;
const SPIN_STOP = 0.00022;

const LIGAND_COLORS = ["#ffb35c", "#6fe0c8", "#9aa8ff", "#ff8f8f", "#d3a4ff", "#f2e27a", "#8fd0ff", "#ff9ad5"];

function l2Color(v: number | null | undefined): string {
  if (v === null || v === undefined) return "rgba(150,150,150,0.35)";
  const stops: Array<[number, [number, number, number]]> = [
    [0, [70, 120, 200]],
    [0.4, [90, 200, 190]],
    [0.7, [240, 200, 90]],
    [1, [255, 90, 54]],
  ];
  let a = stops[0];
  let b = stops[stops.length - 1];
  for (let i = 0; i < stops.length - 1; i++) {
    if (v >= stops[i][0] && v <= stops[i + 1][0]) {
      a = stops[i];
      b = stops[i + 1];
      break;
    }
  }
  const f = (v - a[0]) / Math.max(1e-6, b[0] - a[0]);
  const c = a[1].map((x, i) => Math.round(x + (b[1][i] - x) * f));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}

export function StructureViewer({
  structure,
  gene,
  pos,
  l2Map,
  mutationLabel,
  neighborPos,
}: {
  structure: StructurePayload | null;
  gene: GeneBundle;
  pos: number | null;
  l2Map: Map<number, number> | null;
  mutationLabel?: string | null;
  neighborPos?: number[] | null;
}) {
  const { t } = useApp();
  const wrapRef = useRef<HTMLDivElement>(null);
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const stateRef = useRef({ rx: -0.35, ry: 0.6, zoom: 1, spin: 0, dirty: true, dragging: false, lastX: 0, lastY: 0 });
  const touch = useCallback(() => {
    stateRef.current.dirty = true;
  }, []);
  const sizeRef = useRef({ w: 640, h: 520, dpr: 2 });
  const ptsRef = useRef<Array<{ x: number; y: number; z: number; pos: number; plddt?: number | null }>>([]);
  const hoverRef = useRef<{ x: number; y: number; pos: number; plddt?: number | null } | null>(null);
  const [mode, setMode] = useState<Mode>(structure?.af ? "af" : "xp");
  const [colorMode, setColorMode] = useState<ColorMode>("plddt");
  const [showMutation, setShowMutation] = useState(true);
  const [showNeighbors, setShowNeighbors] = useState(true);
  const [showPockets, setShowPockets] = useState(true);
  const [showLigands, setShowLigands] = useState(true);
  const [pocketSource, setPocketSource] = useState<"experimental" | "fpocket" | "p2rank" | "landfall">("experimental");
  const [hover, setHover] = useState<{ x: number; y: number; pos: number; plddt?: number | null } | null>(null);
  const [ready, setReady] = useState(false);
  const [dragHint, setDragHint] = useState(true);
  const [showAtoms, setShowAtoms] = useState(false);
  const [atomStatus, setAtomStatus] = useState<"idle" | "loading" | "ok" | "fail">("idle");
  const atomsRef = useRef<CifAtom[]>([]);

  useEffect(() => {
    if (!structure) return;
    setMode(structure.af ? "af" : structure.xp ? "xp" : "af");
  }, [structure]);

  const geometry = useMemo(() => {
    if (!structure) return null;
    if (mode === "af" && structure.af) {
      const raw = structure.af.ca;
      if (!raw.length) return null;
      const cx = raw.reduce((s, a) => s + a[1], 0) / raw.length;
      const cy = raw.reduce((s, a) => s + a[2], 0) / raw.length;
      const cz = raw.reduce((s, a) => s + a[3], 0) / raw.length;
      let r = 1;
      for (const a of raw) r = Math.max(r, Math.hypot(a[1] - cx, a[2] - cy, a[3] - cz));
      const pts: Pt[] = raw.map((a) => ({ pos: a[0], x: (a[1] - cx) / r, y: (a[2] - cy) / r, z: (a[3] - cz) / r, plddt: a[4] }));
      return {
        pts,
        radius: r,
        center: { x: cx, y: cy, z: cz },
        ligands: [] as Array<{ comp: string; name: string | null; atoms: Array<[number, number, number]> }>,
        meanPlddt: structure.af.mean_plddt,
        model: structure.af.model_id,
      };
    }
    if (structure.xp) {
      const raw = structure.xp.ca;
      if (!raw.length) return null;
      const cx = raw.reduce((s, a) => s + a[3], 0) / raw.length;
      const cy = raw.reduce((s, a) => s + a[4], 0) / raw.length;
      const cz = raw.reduce((s, a) => s + a[5], 0) / raw.length;
      let r = 1;
      for (const a of raw) r = Math.max(r, Math.hypot(a[3] - cx, a[4] - cy, a[5] - cz));
      const pts: Pt[] = raw.map((a) => ({ pos: a[0], x: (a[3] - cx) / r, y: (a[4] - cy) / r, z: (a[5] - cz) / r, plddt: null }));
      return {
        pts,
        radius: r,
        center: { x: cx, y: cy, z: cz },
        ligands: structure.xp.ligands,
        meanPlddt: null,
        model: structure.xp.pdb_id,
      };
    }
    return null;
  }, [structure, mode]);

  const pockets = useMemo(() => {
    const pred = gene.structure?.predicted;
    const map: Record<string, Array<{ id: string; center: { x: number; y: number; z: number } | null; residues: number[] }>> = {
      fpocket: (pred?.fpocket?.pockets ?? []).map((p) => ({ id: p.id ?? "", center: p.center ?? null, residues: (p.residues ?? []).map((r) => r.uniprot_pos ?? 0) })),
      p2rank: (pred?.p2rank?.pockets ?? []).map((p) => ({ id: p.id ?? "", center: p.center ?? null, residues: (p.residues ?? []).map((r) => r.uniprot_pos ?? 0) })),
      landfall: (pred?.landfall?.pockets ?? []).map((p) => ({ id: p.id ?? "", center: p.center ?? null, residues: (p.residues ?? []).map((r) => r.uniprot_pos ?? 0) })),
      experimental: (gene.structure?.experimental?.pockets?.pockets ?? []).map((p) => ({ id: p.comp_id ?? "", center: null, residues: (p.residues ?? []).map((r) => r.uniprot_pos ?? 0) })),
    };
    return map;
  }, [gene]);

  const neighborSet = useMemo(() => new Set(neighborResidues(neighborPos, pos)), [neighborPos, pos]);

  useEffect(() => {
    if (!showAtoms) {
      atomsRef.current = [];
      setAtomStatus("idle");
      return;
    }
    const url = mode === "af" ? structure?.af?.source_url : null;
    if (!url) {
      setAtomStatus("fail");
      return;
    }
    let alive = true;
    setAtomStatus("loading");
    loadCifAtoms(url)
      .then((rows) => {
        if (!alive) return;
        atomsRef.current = rows.filter((a) => a.atom !== "CA").slice(0, 12000);
        setAtomStatus("ok");
      })
      .catch(() => {
        if (!alive) return;
        atomsRef.current = [];
        setAtomStatus("fail");
      });
    return () => {
      alive = false;
    };
  }, [showAtoms, mode, structure?.af?.source_url]);

  useEffect(() => {
    const el = wrapRef.current;
    if (!el) return;
    const ro = new ResizeObserver(() => {
      const rect = el.getBoundingClientRect();
      const dpr = Math.min(2, window.devicePixelRatio || 1);
      sizeRef.current = { w: rect.width, h: rect.height, dpr };
      stateRef.current.dirty = true;
      const c = canvasRef.current;
      if (c) {
        c.width = Math.round(rect.width * dpr);
        c.height = Math.round(rect.height * dpr);
        c.style.width = `${rect.width}px`;
        c.style.height = `${rect.height}px`;
      }
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  const draw = useCallback(
    (time: number) => {
      const canvas = canvasRef.current;
      if (!canvas || !geometry) return;
      const ctx = canvas.getContext("2d");
      if (!ctx) return;
      const { w, h, dpr } = sizeRef.current;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, w, h);
      const st = stateRef.current;
      if (st.spin > 0 && !st.dragging) {
        st.ry += st.spin;
        st.spin = st.spin * SPIN_DECAY < SPIN_STOP ? 0 : st.spin * SPIN_DECAY;
      }
      const { rx, ry, zoom } = st;
      const cosX = Math.cos(rx);
      const sinX = Math.sin(rx);
      const cosY = Math.cos(ry);
      const sinY = Math.sin(ry);
      const base = Math.min(w, h) * 0.62 * zoom;
      const cx = w / 2;
      const cy = h / 2;
      const project = (p: { x: number; y: number; z: number }) => {
        const y1 = p.y * cosX - p.z * sinX;
        const z1 = p.y * sinX + p.z * cosX;
        const x2 = p.x * cosY + z1 * sinY;
        const z2 = -p.x * sinY + z1 * cosY;
        const persp = 1 / (1 + z2 * 0.22);
        return { x: cx + x2 * base * persp, y: cy + y1 * base * persp, z: z2, s: persp };
      };

      const projected = geometry.pts.map((p) => ({ ...project(p), pos: p.pos, plddt: p.plddt }));
      ptsRef.current = projected;

      // pocket centres / residues first (behind)
      if (showPockets) {
        const list = pockets[pocketSource] ?? [];
        for (const p of list) {
          const pv = p.center
            ? project({
                x: (p.center.x - geometry.center.x) / geometry.radius,
                y: (p.center.y - geometry.center.y) / geometry.radius,
                z: (p.center.z - geometry.center.z) / geometry.radius,
              })
            : null;
          if (!pv) continue;
          ctx.beginPath();
          ctx.arc(pv.x, pv.y, Math.max(2.4, 3.4 * pv.s), 0, Math.PI * 2);
          ctx.fillStyle = pocketSource === "landfall" ? "rgba(183,156,255,0.9)" : pocketSource === "fpocket" ? "rgba(245,198,107,0.9)" : pocketSource === "p2rank" ? "rgba(122,162,255,0.9)" : "rgba(255,90,54,0.9)";
          ctx.fill();
        }
      }

      // backbone
      const segs: Array<{ a: (typeof projected)[0]; b: (typeof projected)[0]; z: number }> = [];
      for (let i = 0; i < projected.length - 1; i++) {
        const a = projected[i];
        const b = projected[i + 1];
        // skip chain breaks
        if (Math.abs(b.pos - a.pos) > 4) continue;
        segs.push({ a, b, z: (a.z + b.z) / 2 });
      }
      segs.sort((u, v) => u.z - v.z);
      for (const s of segs) {
        const p = (s.a.pos + s.b.pos) / 2;
        let color: string;
        if (colorMode === "l2" && l2Map) color = l2Color(l2Map.get(Math.round(p)));
        else color = s.a.plddt !== null && s.a.plddt !== undefined ? plddtHex(s.a.plddt) : isLightTheme() ? "rgba(90,100,112,0.78)" : "rgba(186,198,214,0.88)";
        ctx.strokeStyle = color;
        ctx.globalAlpha =
          colorMode === "plddt" && (s.a.plddt ?? 100) < 50
            ? isLightTheme()
              ? 0.34
              : 0.16
            : 0.5 + 0.5 * ((s.z + 1) / 2);
        ctx.lineWidth = Math.max(1.6, 3.1 * ((s.a.s + s.b.s) / 2));
        ctx.lineCap = "round";
        ctx.beginPath();
        ctx.moveTo(s.a.x, s.a.y);
        ctx.lineTo(s.b.x, s.b.y);
        ctx.stroke();
      }
      ctx.globalAlpha = 1;

      if (showAtoms && atomsRef.current.length && geometry) {
        for (const a of atomsRef.current) {
          const pv = project({
            x: (a.x - geometry.center.x) / geometry.radius,
            y: (a.y - geometry.center.y) / geometry.radius,
            z: (a.z - geometry.center.z) / geometry.radius,
          });
          ctx.beginPath();
          ctx.arc(pv.x, pv.y, Math.max(0.6, 1.15 * pv.s), 0, Math.PI * 2);
          ctx.fillStyle =
            a.group === "HETATM"
              ? "#ffb35c"
              : a.plddt != null
                ? plddtHex(a.plddt)
                : isLightTheme()
                  ? "rgba(70,80,90,0.35)"
                  : "rgba(200,210,220,0.28)";
          ctx.globalAlpha = 0.45;
          ctx.fill();
        }
        ctx.globalAlpha = 1;
      }

      // ligands
      if (mode === "xp" && showLigands && geometry.ligands.length) {
        geometry.ligands.forEach((lig, li) => {
          const color = LIGAND_COLORS[li % LIGAND_COLORS.length];
          for (const atom of lig.atoms) {
            const pv = project({
              x: (atom[0] - geometry.center.x) / geometry.radius,
              y: (atom[1] - geometry.center.y) / geometry.radius,
              z: (atom[2] - geometry.center.z) / geometry.radius,
            });
            ctx.beginPath();
            ctx.arc(pv.x, pv.y, Math.max(1.4, 2.7 * pv.s), 0, Math.PI * 2);
            ctx.fillStyle = color;
            ctx.globalAlpha = 0.9;
            ctx.fill();
          }
        });
        ctx.globalAlpha = 1;
      }

      if (showNeighbors && neighborSet.size) {
        for (const p of projected) {
          if (!neighborSet.has(p.pos)) continue;
          ctx.beginPath();
          ctx.arc(p.x, p.y, Math.max(2.4, 3.6 * p.s), 0, Math.PI * 2);
          ctx.fillStyle = "#5eead4";
          ctx.globalAlpha = 0.88;
          ctx.fill();
          ctx.strokeStyle = "rgba(14, 116, 144, 0.9)";
          ctx.lineWidth = 1;
          ctx.globalAlpha = 1;
          ctx.stroke();
        }
      }

      // mutation pin — same mark as the home canvas
      if (showMutation && pos !== null) {
        const pt = projected.find((p) => p.pos === pos);
        if (pt) {
          const aa = gene.transcripts.find((tr) => tr.is_mane_select)?.protein?.[pos - 1]
            ?? gene.transcripts.find((tr) => tr.protein?.[pos - 1])?.protein?.[pos - 1]
            ?? "";
          drawMutationPin(ctx, pt.x, pt.y, {
            time: stateRef.current.spin > 0 ? time : 0,
            label: mutationLabel || (aa ? `p.${aa}${pos}` : `p.${pos}`),
            maxX: w - 86,
          });
        }
      }

      // hover halo
      if (hoverRef.current) {
        const hp = hoverRef.current;
        ctx.beginPath();
        ctx.arc(hp.x, hp.y, 5.5, 0, Math.PI * 2);
        ctx.strokeStyle = isLightTheme() ? "rgba(18, 23, 30, 0.85)" : "rgba(255,255,255,0.85)";
        ctx.lineWidth = 1.2;
        ctx.stroke();
      }

      setReady(true);
    },
    [geometry, colorMode, l2Map, showMutation, showNeighbors, neighborSet, pos, showPockets, pockets, pocketSource, mode, showLigands, gene, mutationLabel, showAtoms],
  );

  // Redraw on demand only: a resting canvas should not hold a frame loop.
  useEffect(() => {
    stateRef.current.dirty = true;
    let raf = 0;
    const loop = (time: number) => {
      const st = stateRef.current;
      if (st.dirty || st.spin > 0 || st.dragging) {
        st.dirty = false;
        draw(time);
      }
      raf = requestAnimationFrame(loop);
    };
    raf = requestAnimationFrame(loop);
    return () => cancelAnimationFrame(raf);
  }, [draw]);

  useEffect(() => {
    touch();
  }, [atomStatus, touch]);
  useEffect(() => {
    const mo = new MutationObserver(touch);
    mo.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    return () => mo.disconnect();
  }, [touch]);

  // Arrival turn, so the shape reads as three-dimensional without looping.
  useEffect(() => {
    if (!geometry) return;
    stateRef.current.spin = prefersReducedMotion() ? 0 : SPIN_START;
    stateRef.current.dirty = true;
  }, [geometry]);

  const onPointerDown = (e: React.PointerEvent) => {
    (e.target as HTMLElement).setPointerCapture?.(e.pointerId);
    stateRef.current.dragging = true;
    stateRef.current.spin = 0;
    stateRef.current.lastX = e.clientX;
    stateRef.current.lastY = e.clientY;
    setDragHint(false);
  };
  const onPointerMove = (e: React.PointerEvent) => {
    const st = stateRef.current;
    if (st.dragging) {
      const dx = e.clientX - st.lastX;
      const dy = e.clientY - st.lastY;
      st.lastX = e.clientX;
      st.lastY = e.clientY;
      st.ry += dx * 0.008;
      st.rx = Math.max(-1.5, Math.min(1.5, st.rx + dy * 0.008));
      st.spin = 0;
      st.dirty = true;
      return;
    }
    const rect = canvasRef.current?.getBoundingClientRect();
    if (!rect) return;
    const mx = ((e.clientX - rect.left) / rect.width) * sizeRef.current.w;
    const my = ((e.clientY - rect.top) / rect.height) * sizeRef.current.h;
    let best: (typeof ptsRef.current)[0] | null = null;
    let bestD = 100;
    for (const p of ptsRef.current) {
      const d = (p.x - mx) ** 2 + (p.y - my) ** 2;
      if (d < bestD) {
        bestD = d;
        best = p;
      }
    }
    if (best && bestD < 81) {
      const next = { x: mx, y: my, pos: best.pos, plddt: best.plddt };
      if (hoverRef.current?.pos !== next.pos) touch();
      hoverRef.current = next;
      setHover(next);
    } else {
      if (hoverRef.current) touch();
      hoverRef.current = null;
      setHover(null);
    }
  };
  const onPointerUp = () => {
    stateRef.current.dragging = false;
  };
  const onWheel = (e: React.WheelEvent) => {
    e.preventDefault();
    stateRef.current.zoom = Math.max(0.5, Math.min(2.6, stateRef.current.zoom * (e.deltaY > 0 ? 0.92 : 1.08)));
    touch();
  };
  const reset = () => {
    stateRef.current = { ...stateRef.current, rx: -0.35, ry: 0.6, zoom: 1, dirty: true };
  };

  if (!structure || !geometry) {
    return (
      <div className="viewer viewer--empty">
        <div className="viewer__empty-note">
          <span className="eyebrow">{t("variant.structureViewer")}</span>
          <p>{t("variant.structureMissing")}</p>
          <p className="muted">{t("state.fileMissing")}</p>
        </div>
      </div>
    );
  }

  const hoverL2 = hover && l2Map ? l2Map.get(hover.pos) : null;
  return (
    <div className="viewer">
      <div className="viewer__canvas-wrap" ref={wrapRef} data-tour="viewer">
        <canvas
          ref={canvasRef}
          className="viewer__canvas"
          onPointerDown={onPointerDown}
          onPointerMove={onPointerMove}
          onPointerUp={onPointerUp}
          onPointerLeave={() => {
            onPointerUp();
            touch();
            hoverRef.current = null;
            setHover(null);
          }}
          onWheel={onWheel}
          role="img"
          aria-label={`${t("variant.structureViewer")} ${geometry.model}`}
        />
        <div className="viewer__hud">
          <span className="mono">{mode === "af" ? "AlphaFold" : "PDB"}</span>
          <strong className="mono">{geometry.model}</strong>
          <span className="mono">{geometry.pts.length} Cα</span>
          {mode === "af" && geometry.meanPlddt !== null && (
            <span className="mono">pLDDT {fmt(geometry.meanPlddt, 1)}</span>
          )}
          {mode === "xp" && <span className="mono">{t("variant.chain")} {structure.xp?.chain}</span>}
          {showNeighbors && neighborSet.size > 0 && (
            <span className="mono">{neighborSet.size} 10Å</span>
          )}
        </div>
        {dragHint && (
          <div className="viewer__drag" aria-hidden="true">
            {t("variant.dragNeed")}
          </div>
        )}
        {hover && (
          <div className="viewer__tip" style={{ left: `${(hover.x / sizeRef.current.w) * 100}%`, top: `${(hover.y / sizeRef.current.h) * 100}%` }}>
            <b className="mono">
              p.{gene.transcripts.find((tr) => tr.is_mane_select)?.protein?.[hover.pos - 1]
                ?? gene.transcripts.find((tr) => tr.protein?.[hover.pos - 1])?.protein?.[hover.pos - 1]
                ?? ""}
              {hover.pos}
            </b>
            {hover.plddt !== null && hover.plddt !== undefined && <span>pLDDT {fmt(hover.plddt, 1)}</span>}
            {hoverL2 !== null && hoverL2 !== undefined && <span>L2 {fmt(hoverL2, 3)}</span>}
            {showNeighbors && neighborSet.has(hover.pos) && <span>{t("variant.layerNeighbors")}</span>}
          </div>
        )}
        {!ready && <div className="viewer__boot">{t("state.loading")}</div>}
      </div>

      <div className="viewer__bar">
        <div className="seg" data-tour="viewmode">
          {structure.af && (
            <button type="button" className={cx(mode === "af" && "is-on")} onClick={() => setMode("af")}>
              {t("variant.viewAF")}
            </button>
          )}
          {structure.xp && (
            <button type="button" className={cx(mode === "xp" && "is-on")} onClick={() => setMode("xp")}>
              {t("variant.viewXP")}
            </button>
          )}
        </div>
        <div className="seg" data-tour="color">
          <button type="button" className={cx(colorMode === "plddt" && "is-on")} onClick={() => setColorMode("plddt")} disabled={mode === "xp"}>
            {t("variant.colorPlddt")}
          </button>
          <button type="button" className={cx(colorMode === "l2" && "is-on")} onClick={() => setColorMode("l2")} disabled={!l2Map}>
            {t("variant.colorL2")}
          </button>
        </div>
        <div className="viewer__toggles" data-tour="layers">
          <label className="mini-check">
            <input type="checkbox" checked={showMutation} onChange={(e) => setShowMutation(e.target.checked)} />
            <span>{t("variant.layerMutation")}</span>
          </label>
          {neighborSet.size > 0 ? (
            <label className="mini-check">
              <input type="checkbox" checked={showNeighbors} onChange={(e) => setShowNeighbors(e.target.checked)} />
              <span>{t("variant.layerNeighbors")}</span>
            </label>
          ) : null}
          {mode === "xp" && structure.xp?.ligands?.length ? (
            <label className="mini-check">
              <input type="checkbox" checked={showLigands} onChange={(e) => setShowLigands(e.target.checked)} />
              <span>{t("variant.layerLigand")}</span>
            </label>
          ) : null}
          <label className="mini-check">
            <input type="checkbox" checked={showPockets} onChange={(e) => setShowPockets(e.target.checked)} />
            <span>{t("variant.layerPocket")}</span>
          </label>
          {mode === "af" && structure.af?.source_url ? (
            <label className="mini-check">
              <input type="checkbox" checked={showAtoms} onChange={(e) => setShowAtoms(e.target.checked)} />
              <span>{t("variant.layerAtoms")}</span>
            </label>
          ) : null}
        </div>
        <div className="viewer__pocketctl" data-tour="pocketctl">
          {showPockets && (
            <select
              className="viewer__select"
              value={pocketSource}
              onChange={(e) => setPocketSource(e.target.value as any)}
              aria-label={t("variant.pockets")}
            >
              <option value="experimental">{t("variant.pocketExperimental")}</option>
              <option value="fpocket">fpocket</option>
              <option value="p2rank">P2Rank</option>
              <option value="landfall">{t("variant.pocketLandfall")}</option>
            </select>
          )}
          <button type="button" className="btn btn--ghost btn--tiny" onClick={reset}>
            {t("action.reset")}
          </button>
        </div>
      </div>
      {showAtoms && atomStatus === "loading" && <p className="viewer__atom-note muted tiny">{t("variant.atomsLoading")}</p>}
      {showAtoms && atomStatus === "fail" && <p className="viewer__atom-note muted tiny">{t("variant.atomsFail")}</p>}
      {showAtoms && atomStatus === "ok" && <p className="viewer__atom-note muted tiny">{t("variant.atomsOk")}</p>}

      <div className="viewer__legend">
        <span className="viewer__legend-title mono">{colorMode === "plddt" ? t("variant.legendPlddt") : "L2"}</span>
        {colorMode === "plddt" ? (
          <span className="plddt-scale">
            {[40, 60, 80, 95].map((v) => (
              <i key={v} style={{ background: plddtHex(v) }} title={`pLDDT ${v}`} />
            ))}
            <em>{t("variant.legendLow")}</em>
            <em>{t("variant.legendHigh")}</em>
          </span>
        ) : (
          <span className="plddt-scale">
            {[0, 0.4, 0.7, 1].map((v) => (
              <i key={v} style={{ background: l2Color(v) }} />
            ))}
            <em>0</em>
            <em>1</em>
          </span>
        )}
      </div>
    </div>
  );
}
