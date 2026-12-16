import { useId } from "react";
import { fmt, fmtPct } from "../lib/format";
import { cx } from "./ui";

type Point = { x: number; y: number };

export function LineChart({
  series,
  height = 240,
  xLabel = "FPR",
  yLabel = "TPR",
  diagonal = true,
  ariaLabel,
}: {
  series: Array<{ points: Point[]; color: string; label?: string }>;
  height?: number;
  xLabel?: string;
  yLabel?: string;
  diagonal?: boolean;
  ariaLabel: string;
}) {
  const W = 460;
  const H = height;
  const pad = { l: 38, r: 14, t: 14, b: 30 };
  const iw = W - pad.l - pad.r;
  const ih = H - pad.t - pad.b;
  const sx = (v: number) => pad.l + v * iw;
  const sy = (v: number) => pad.t + (1 - v) * ih;
  const ticks = [0, 0.25, 0.5, 0.75, 1];
  return (
    <svg className="line-chart" viewBox={`0 0 ${W} ${H}`} role="img" aria-label={ariaLabel}>
      {ticks.map((v) => (
        <g key={v}>
          <line x1={sx(v)} y1={pad.t} x2={sx(v)} y2={pad.t + ih} stroke="var(--line)" strokeWidth="1" />
          <line x1={pad.l} y1={sy(v)} x2={pad.l + iw} y2={sy(v)} stroke="var(--line)" strokeWidth="1" />
          <text x={sx(v)} y={H - 10} textAnchor="middle" className="chart-tick">
            {v.toFixed(1)}
          </text>
          <text x={pad.l - 8} y={sy(v) + 3} textAnchor="end" className="chart-tick">
            {v.toFixed(1)}
          </text>
        </g>
      ))}
      {diagonal && <line x1={sx(0)} y1={sy(0)} x2={sx(1)} y2={sy(1)} stroke="var(--line-strong)" strokeDasharray="3 4" />}
      {series.map((s, i) => (
        <path
          key={i}
          d={s.points.map((p, j) => `${j === 0 ? "M" : "L"}${sx(p.x).toFixed(2)},${sy(p.y).toFixed(2)}`).join(" ")}
          fill="none"
          stroke={s.color}
          strokeWidth="2"
          strokeLinejoin="round"
          strokeLinecap="round"
        />
      ))}
      <text x={W - pad.r} y={H - 10} textAnchor="end" className="chart-axis">
        {xLabel}
      </text>
      <text x={12} y={pad.t + 10} className="chart-axis">
        {yLabel}
      </text>
    </svg>
  );
}

export function CalibrationChart({
  bins,
  height = 220,
}: {
  bins: Array<{ bin_left: number; bin_right: number; mean_pred: number; frac_pos: number; n: number }>;
  height?: number;
}) {
  const W = 320;
  const H = height;
  const pad = 34;
  const iw = W - pad * 2;
  const ih = H - pad * 1.6;
  const sx = (v: number) => pad + v * iw;
  const sy = (v: number) => H - pad + (0 - v) * ih;
  return (
    <svg className="line-chart" viewBox={`0 0 ${W} ${H}`} role="img" aria-label="Calibration">
      {[0, 0.5, 1].map((v) => (
        <g key={v}>
          <line x1={sx(0)} y1={sy(v)} x2={sx(1)} y2={sy(v)} stroke="var(--line)" />
          <line x1={sx(v)} y1={sy(0)} x2={sx(v)} y2={sy(1)} stroke="var(--line)" />
        </g>
      ))}
      <line x1={sx(0)} y1={sy(0)} x2={sx(1)} y2={sy(1)} stroke="var(--line-strong)" strokeDasharray="3 4" />
      <path
        d={bins
          .map((b, i) => `${i === 0 ? "M" : "L"}${sx(b.mean_pred).toFixed(1)},${sy(b.frac_pos).toFixed(1)}`)
          .join(" ")}
        fill="none"
        stroke="var(--accent)"
        strokeWidth="2"
      />
      {bins.map((b, i) => (
        <circle key={i} cx={sx(b.mean_pred)} cy={sy(b.frac_pos)} r={2.5 + Math.min(3, Math.log10(b.n + 1))} fill="var(--accent)" opacity="0.85">
          <title>{`pred ${fmt(b.mean_pred, 3)} · frac ${fmt(b.frac_pos, 3)} · n=${b.n}`}</title>
        </circle>
      ))}
      <text x={W - 8} y={H - 6} textAnchor="end" className="chart-axis">
        predicted
      </text>
      <text x={8} y={16} className="chart-axis">
        observed
      </text>
    </svg>
  );
}

export type BarRow = {
  label: string;
  value: number | null | undefined;
  ci?: [number, number] | null;
  tone?: "accent" | "teal" | "blue" | "amber" | "muted" | "violet";
  note?: string;
  strong?: boolean;
};

export function BarCompare({
  rows,
  max = 1,
  digits = 3,
  suffix,
}: {
  rows: BarRow[];
  max?: number;
  digits?: number;
  suffix?: string;
}) {
  return (
    <div className="bar-compare">
      {rows.map((r) => {
        const v = r.value;
        const pct = v === null || v === undefined || !Number.isFinite(v) ? 0 : Math.max(0, Math.min(1, v / max));
        return (
          <div className={cx("bar-row", `bar-row--${r.tone ?? "muted"}`, r.strong && "is-strong")} key={r.label}>
            <span className="bar-row__label">{r.label}</span>
            <span className="bar-row__track">
              <span className="bar-row__fill" style={{ width: `${pct * 100}%` }} />
              {r.ci && Number.isFinite(r.ci[0]) && Number.isFinite(r.ci[1]) && (
                <span
                  className="bar-row__ci"
                  style={{ left: `${(r.ci[0] / max) * 100}%`, width: `${((r.ci[1] - r.ci[0]) / max) * 100}%` }}
                />
              )}
            </span>
            <span className="bar-row__value mono">
              {v === null || v === undefined ? "—" : v.toFixed(digits)}
              {suffix}
            </span>
            {r.note && <span className="bar-row__note">{r.note}</span>}
          </div>
        );
      })}
    </div>
  );
}

export function TissueBars({
  tissues,
  max,
  limit = 12,
}: {
  tissues: Array<{ tissue: string; median_tpm: number }>;
  max?: number;
  limit?: number;
}) {
  const top = [...tissues].sort((a, b) => b.median_tpm - a.median_tpm).slice(0, limit);
  const peak = max ?? Math.max(...top.map((t) => t.median_tpm), 1);
  return (
    <div className="tissue-bars">
      {top.map((t) => (
        <div className="tissue-row" key={t.tissue}>
          <span className="tissue-row__name">{t.tissue}</span>
          <span className="tissue-row__track">
            <span className="tissue-row__fill" style={{ width: `${Math.max(1, (t.median_tpm / peak) * 100)}%` }} />
          </span>
          <span className="tissue-row__val mono">{t.median_tpm.toFixed(1)}</span>
        </div>
      ))}
    </div>
  );
}

export function MiniHistogram({ values, height = 34 }: { values: number[]; height?: number }) {
  const id = useId();
  if (!values.length) return null;
  const W = 200;
  const H = height;
  return (
    <svg viewBox={`0 0 ${W} ${H}`} className="mini-hist" aria-hidden="true">
      <defs>
        <linearGradient id={id} x1="0" x2="0" y1="0" y2="1">
          <stop offset="0" stopColor="var(--accent)" stopOpacity="0.9" />
          <stop offset="1" stopColor="var(--accent)" stopOpacity="0.15" />
        </linearGradient>
      </defs>
      {values.map((v, i) => (
        <rect
          key={i}
          x={(i / values.length) * W}
          y={H - Math.max(1, v * H)}
          width={W / values.length - 0.6}
          height={Math.max(1, v * H)}
          fill={`url(#${id})`}
        />
      ))}
    </svg>
  );
}
