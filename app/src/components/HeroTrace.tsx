import { useEffect, useRef } from "react";
import { useStructure } from "../lib/data";
import { useApp } from "../lib/store";
import { plddtHex } from "../lib/format";
import { drawMutationPin, isLightTheme } from "../lib/drawPin";

export function HeroTrace({
  symbol = "BRAF",
  pos = 600,
  mutation = "V600E",
  fill = false,
  showPin = true,
}: {
  symbol?: string;
  pos?: number;
  mutation?: string;
  fill?: boolean;
  showPin?: boolean;
}) {
  const { t } = useApp();
  const { data } = useStructure(symbol);
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const wrapRef = useRef<HTMLDivElement>(null);
  const state = useRef({ rx: -0.3, ry: 0.4, spin: 0.006 });
  const parsed = mutation.match(/^([A-Z])(\d+)([A-Z])$/i);

  useEffect(() => {
    const canvas = canvasRef.current;
    const wrap = wrapRef.current;
    if (!canvas || !wrap || !data?.af?.ca.length) return;
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    const raw = data.af.ca;
    const cx = raw.reduce((s, a) => s + a[1], 0) / raw.length;
    const cy = raw.reduce((s, a) => s + a[2], 0) / raw.length;
    const cz = raw.reduce((s, a) => s + a[3], 0) / raw.length;
    let r = 1;
    for (const a of raw) r = Math.max(r, Math.hypot(a[1] - cx, a[2] - cy, a[3] - cz));
    const pts = raw.map((a) => ({ pos: a[0], x: (a[1] - cx) / r, y: (a[2] - cy) / r, z: (a[3] - cz) / r, b: a[4] }));
    let w = 0;
    let h = 0;
    let dpr = 1;
    const resize = () => {
      const rect = wrap.getBoundingClientRect();
      dpr = Math.min(2, window.devicePixelRatio || 1);
      w = rect.width;
      h = rect.height;
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
      canvas.style.width = `${w}px`;
      canvas.style.height = `${h}px`;
    };
    resize();
    let raf = 0;
    const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    const born = performance.now();
    state.current.spin = reduce ? 0 : 0.006;
    const draw = (time: number) => {
      const st = state.current;
      if (st.spin > 0) {
        st.ry += st.spin;
        st.spin = st.spin * 0.978 < 0.0002 ? 0 : st.spin * 0.978;
      }
      const cosX = Math.cos(st.rx);
      const sinX = Math.sin(st.rx);
      const cosY = Math.cos(st.ry);
      const sinY = Math.sin(st.ry);
      const base = Math.min(w * (fill ? 0.62 : 0.48), h * (fill ? 1.08 : 0.96));
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, w, h);
      const proj = pts.map((p) => {
        const y1 = p.y * cosX - p.z * sinX;
        const z1 = p.y * sinX + p.z * cosX;
        const x2 = p.x * cosY + z1 * sinY;
        const z2 = -p.x * sinY + z1 * cosY;
        const s = 1 / (1 + z2 * 0.2);
        return { x: w / 2 + x2 * base * s, y: h / 2 + y1 * base * s, z: z2, s, b: p.b, pos: p.pos };
      });
      const segs: Array<[number, number, number, number, number, number, number, number | null]> = [];
      for (let i = 0; i < proj.length - 1; i++) {
        const a = proj[i];
        const b = proj[i + 1];
        if (Math.abs(b.pos - a.pos) > 4) continue;
        segs.push([a.x, a.y, b.x, b.y, (a.z + b.z) / 2, (a.s + b.s) / 2, a.b ?? 80, ((a.b ?? 80) + (b.b ?? 80)) / 2]);
      }
      segs.sort((u, v) => u[4] - v[4]);
      for (const s of segs) {
        const b = s[7] ?? 80;
        ctx.strokeStyle = plddtHex(b);
        ctx.globalAlpha = b < 50 ? (isLightTheme() ? 0.32 : 0.12) : 0.48 + 0.5 * ((s[4] + 1) / 2);
        ctx.lineWidth = Math.max(1.4, (b < 50 ? 1.6 : 2.9) * s[5]);
        ctx.lineCap = "round";
        ctx.beginPath();
        ctx.moveTo(s[0], s[1]);
        ctx.lineTo(s[2], s[3]);
        ctx.stroke();
      }
      const mut = showPin ? proj.find((p) => p.pos === pos) : undefined;
      if (mut) {
        const drop = reduce ? 1 : Math.min(1, (time - born) / 920);
        const ease = 1 - (1 - drop) ** 3;
        const py = mut.y - (1 - ease) * 78;
        drawMutationPin(ctx, mut.x, mut.y, {
          time: reduce || ease >= 1 ? 0 : time,
          pinY: py,
          alpha: ease,
        });
      }
      const settled = state.current.spin === 0 && time - born > 1400;
      if (settled) {
        raf = 0;
        return;
      }
      raf = requestAnimationFrame(draw);
    };
    raf = requestAnimationFrame(draw);
    const wake = () => {
      if (!raf) raf = requestAnimationFrame(draw);
    };
    const ro = new ResizeObserver(() => {
      resize();
      wake();
    });
    ro.observe(wrap);
    const mo = new MutationObserver(wake);
    mo.observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    return () => {
      mo.disconnect();
      if (raf) cancelAnimationFrame(raf);
      ro.disconnect();
    };
  }, [data, pos, fill, showPin]);

  if (data && !data.af?.ca.length) {
    return (
      <div className={`hero-trace${fill ? " hero-trace--fill" : ""}`}>
        <p className="hero-trace__none">{t("structure.noneFor", { gene: symbol })}</p>
      </div>
    );
  }

  return (
    <div className={`hero-trace${fill ? " hero-trace--fill" : ""}`} ref={wrapRef} aria-hidden="true">
      <canvas ref={canvasRef} />
      <div className="hero-trace__grid" />
      <div className="hero-trace__label hero-trace__label--tl mono">
        <span>{data?.af?.model_id ?? `${symbol} · structure`}</span>
        <span>model_v6 · pLDDT</span>
      </div>
      <div className="hero-trace__label hero-trace__label--br mono">
        {showPin ? (
          <>
            <span>res {pos}</span>
            <span>{parsed ? `${parsed[1].toUpperCase()} → ${parsed[3].toUpperCase()}` : mutation}</span>
          </>
        ) : (
          <span>{symbol}</span>
        )}
      </div>
      <div className="hero-trace__ring" />
    </div>
  );
}
