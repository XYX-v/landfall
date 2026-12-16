import { useEffect, useRef, useState } from "react";
import type { GeneBundle } from "../lib/types";
import { fmt } from "../lib/format";
import { useApp } from "../lib/store";

function scoreColor(v: number | null | undefined): string {
  if (v === null || v === undefined) return "rgba(120,120,120,0.12)";
  const stops: Array<[number, [number, number, number]]> = [
    [0, [30, 54, 92]],
    [0.35, [40, 120, 150]],
    [0.6, [120, 190, 150]],
    [0.8, [235, 190, 70]],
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
  const c = [0, 1, 2].map((i) => Math.round(a[1][i] + (b[1][i] - a[1][i]) * f));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}

export function SaturationMap({ gene, pos, alt }: { gene: GeneBundle; pos: number | null; alt: string | null }) {
  const { t } = useApp();
  const sat = gene.alphamissense?.saturation;
  const scores = sat?.scores;
  const amino = sat?.amino_acids ?? "";
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const wrapRef = useRef<HTMLDivElement>(null);
  const [hover, setHover] = useState<{ pos: number; aa: string; score: number | null; x: number; y: number } | null>(null);

  useEffect(() => {
    const c = canvasRef.current;
    if (!c || !scores) return;
    const rows = scores.length;
    const cols = scores[0]?.length ?? 0;
    const cell = 6.5;
    c.width = rows;
    c.height = Math.round(cols * cell);
    c.style.width = "100%";
    c.style.height = `${cols * cell}px`;
    const ctx = c.getContext("2d");
    if (!ctx) return;
    ctx.clearRect(0, 0, c.width, c.height);
    for (let p = 0; p < rows; p++) {
      const row = scores[p];
      for (let a = 0; a < row.length; a++) {
        ctx.fillStyle = scoreColor(row[a]);
        ctx.fillRect(p, a * cell, 1, cell - 0.4);
      }
    }
    if (pos !== null && pos >= 1 && pos <= rows) {
      ctx.fillStyle = "rgba(255,255,255,0.85)";
      ctx.fillRect(pos - 1, 0, 1, c.height);
      if (alt) {
        const ai = amino.indexOf(alt);
        if (ai >= 0) {
          ctx.strokeStyle = "rgba(255,90,54,0.95)";
          ctx.lineWidth = 1.4;
          ctx.strokeRect(pos - 1.8, ai * cell - 0.8, 2.6, cell + 0.8);
        }
      }
    }
  }, [scores, amino, pos, alt]);

  if (!scores || !sat) {
    return <p className="muted">{t("variant.amNoSat")} · {gene.symbol}</p>;
  }

  const rows = scores.length;
  const onMove = (e: React.PointerEvent) => {
    const rect = wrapRef.current?.getBoundingClientRect();
    if (!rect) return;
    const fx = (e.clientX - rect.left) / rect.width;
    const p = Math.max(1, Math.min(rows, Math.round(fx * rows)));
    const localY = e.clientY - rect.top;
    const aa = amino[Math.max(0, Math.min(19, Math.floor(localY / 6.5)))] ?? "";
    const score = scores[p - 1]?.[amino.indexOf(aa)] ?? null;
    setHover({ pos: p, aa, score, x: e.clientX - rect.left, y: localY });
  };

  return (
    <div className="saturation">
      <div className="saturation__rows" aria-hidden="true">
        {amino.split("").map((aa) => (
          <span key={aa} className="mono">
            {aa}
          </span>
        ))}
      </div>
      <div className="saturation__plot" ref={wrapRef} onPointerMove={onMove} onPointerLeave={() => setHover(null)}>
        <canvas ref={canvasRef} />
        {hover && (
          <div
            className="saturation__tip"
            style={{
              left: `${Math.min(80, (hover.x / (wrapRef.current?.clientWidth ?? 1)) * 100)}%`,
              top: `${Math.max(0, hover.y - 30)}px`,
            }}
          >
            <b className="mono">
              p.{sat.wt?.[hover.pos - 1] ?? "?"}
              {hover.pos}
              {hover.aa}
            </b>
            <span className="mono">AM {hover.score === null || hover.score === undefined ? "—" : fmt(hover.score, 3)}</span>
          </div>
        )}
      </div>
      <div className="saturation__legend mono">
        <span>0</span>
        <i className="saturation__ramp" />
        <span>1</span>
        <span className="muted">· {sat.length} positions × {amino.length} aa · {sat.n_cells} cells</span>
      </div>
    </div>
  );
}
