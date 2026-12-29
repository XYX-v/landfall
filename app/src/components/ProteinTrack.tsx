import { useMemo, useRef, useState } from "react";
import type { GeneBundle, L1ScoreFile, L2ScoreFile } from "../lib/types";
import { fmtAf, fmt, fmtPct } from "../lib/format";
import { useApp } from "../lib/store";
import { clinvarRows } from "../lib/clinvar";

const DOMAIN_TONES: Record<string, string> = {
  Domain: "var(--accent)",
  Region: "var(--teal)",
  Repeat: "var(--amber)",
  "Zinc finger": "var(--violet)",
  "Coiled coil": "var(--blue)",
  Transmembrane: "var(--blue)",
  "Signal peptide": "var(--muted)",
  Topological: "var(--muted)",
};

function areaPath(values: Array<number | null>, x0: number, x1: number, yTop: number, h: number, scale = 1): string {
  const n = values.length;
  if (!n) return "";
  const x = (i: number) => x0 + (n === 1 ? 0 : (i / (n - 1)) * (x1 - x0));
  let d = "";
  let open = false;
  for (let i = 0; i < n; i++) {
    const v = values[i];
    if (v === null || !Number.isFinite(v)) {
      open = false;
      continue;
    }
    const yy = yTop + h - Math.max(0, Math.min(1, v * scale)) * h;
    d += `${open ? "L" : "M"}${x(i).toFixed(2)},${yy.toFixed(2)}`;
    open = true;
  }
  return d;
}

export function ProteinTrack({
  gene,
  pos,
  l1,
  l2,
}: {
  gene: GeneBundle;
  pos: number | null;
  l1?: L1ScoreFile | null;
  l2?: L2ScoreFile | null;
}) {
  const { t, lang } = useApp();
  const svgRef = useRef<SVGSVGElement>(null);
  const [hover, setHover] = useState<number | null>(null);
  const length = gene.uniprot?.length ?? 0;
  const W = 1000;
  const H = 248;
  const L = 88;
  const R = 14;
  const x0 = L;
  const x1 = W - R;

  const data = useMemo(() => {
    const domains = (gene.uniprot?.features ?? []).filter(
      (f) => f.begin && f.end && f.end <= length && DOMAIN_TONES[f.type],
    );
    const lollipops = clinvarRows(gene);
    const bins = 180;
    const clinvarBins = new Array(bins).fill(0);
    const clinvarPatho = new Array(bins).fill(0);
    for (const l of lollipops) {
      const b = Math.min(bins - 1, Math.max(0, Math.floor(((l.protein_pos - 1) / length) * bins)));
      clinvarBins[b] += 1;
      if ((l.clnsig ?? "").toLowerCase().includes("pathogenic")) clinvarPatho[b] += 1;
    }
    const clinvarMax = Math.max(1, ...clinvarBins);

    const gnomadMaxAf = new Array(bins).fill(0);
    for (const s of gene.gnomad?.strip?.sites ?? []) {
      if (!s.af || !Number.isFinite(s.af)) continue;
      const b = Math.min(bins - 1, Math.max(0, Math.floor(((s.protein_pos - 1) / length) * bins)));
      gnomadMaxAf[b] = Math.max(gnomadMaxAf[b], s.af);
    }
    const gnomadLog = gnomadMaxAf.map((v) => (v > 0 ? Math.min(1, -Math.log10(v) / 6) : null));

    const amByPos = new Map<number, number>();
    for (const s of gene.alphamissense?.strip ?? []) {
      if (s.am_pathogenicity !== null && s.am_pathogenicity !== undefined) {
        amByPos.set(s.protein_pos, Math.max(amByPos.get(s.protein_pos) ?? 0, s.am_pathogenicity));
      }
    }
    const amValues: Array<number | null> = new Array(length).fill(null);
    for (let p = 1; p <= length; p++) if (amByPos.has(p)) amValues[p - 1] = amByPos.get(p)!;

    const l1Max: Array<number | null> = new Array(length).fill(null);
    if (l1?.cells) {
      const acc = new Float32Array(length);
      const seen = new Uint8Array(length);
      for (const c of l1.cells) {
        if (c.pos < 1 || c.pos > length) continue;
        const v = c.p_gbdt;
        if (v === null || v === undefined || !Number.isFinite(v)) continue;
        const i = c.pos - 1;
        if (!seen[i] || v > acc[i]) {
          acc[i] = v;
          seen[i] = 1;
        }
      }
      for (let i = 0; i < length; i++) if (seen[i]) l1Max[i] = acc[i];
    }

    const l2Values: Array<number | null> = new Array(length).fill(null);
    if (l2?.residues) {
      for (const r of l2.residues) {
        if (r.pos >= 1 && r.pos <= length && r.p_gbdt !== null && r.p_gbdt !== undefined) {
          l2Values[r.pos - 1] = r.p_gbdt;
        }
      }
    }

    const gnomadByPos = new Map<number, number>();
    for (const s of gene.gnomad?.strip?.sites ?? []) {
      if (s.af && Number.isFinite(s.af)) gnomadByPos.set(s.protein_pos, Math.max(gnomadByPos.get(s.protein_pos) ?? 0, s.af));
    }
    const clinvarByPos = new Map<number, number>();
    for (const l of lollipops) clinvarByPos.set(l.protein_pos, (clinvarByPos.get(l.protein_pos) ?? 0) + 1);

    return { domains, clinvarBins, clinvarPatho, clinvarMax, gnomadLog, amValues, l1Max, l2Values, gnomadByPos, clinvarByPos };
  }, [gene, length, l1, l2]);

  if (!length) return null;

  const sx = (p: number) => x0 + ((p - 1) / Math.max(1, length - 1)) * (x1 - x0);
  const tracks = [
    { key: "clinvar", label: t("variant.trackClinvar"), y: 44, h: 22 },
    { key: "gnomad", label: t("variant.trackGnomad"), y: 80, h: 22 },
    { key: "am", label: t("variant.trackAM"), y: 116, h: 22 },
    { key: "l1", label: t("variant.trackL1"), y: 152, h: 22 },
    { key: "l2", label: t("variant.trackL2"), y: 188, h: 22 },
  ];

  const active = hover ?? pos;
  const maneProtein = gene.transcripts.find((tr) => tr.is_mane_select)?.protein;
  const hoverInfo =
    active !== null && active >= 1 && active <= length
      ? {
          pos: active,
          aa: maneProtein?.[active - 1] ?? null,
          am: data.amValues[active - 1],
          l1: data.l1Max[active - 1],
          l2: data.l2Values[active - 1],
          af: data.gnomadByPos.get(active),
          clinvar: data.clinvarByPos.get(active),
        }
      : null;

  const onMove = (e: React.PointerEvent) => {
    const rect = svgRef.current?.getBoundingClientRect();
    if (!rect) return;
    const rx = ((e.clientX - rect.left) / rect.width) * W;
    if (rx < x0 || rx > x1) {
      setHover(null);
      return;
    }
    const p = Math.round(((rx - x0) / (x1 - x0)) * (length - 1)) + 1;
    setHover(Math.max(1, Math.min(length, p)));
  };

  return (
    <div className="protein-track" onPointerMove={onMove} onPointerLeave={() => setHover(null)}>
      <div className="protein-track__scroll">
      <svg ref={svgRef} viewBox={`0 0 ${W} ${H}`} role="img" aria-label={t("variant.proteinMap")}>
        <defs>
          <linearGradient id="amGrad" x1="0" y1="0" x2="0" y2="1">
            <stop offset="0" stopColor="var(--amber)" stopOpacity="0.85" />
            <stop offset="1" stopColor="var(--amber)" stopOpacity="0.08" />
          </linearGradient>
          <linearGradient id="l1Grad" x1="0" y1="0" x2="0" y2="1">
            <stop offset="0" stopColor="var(--blue)" stopOpacity="0.75" />
            <stop offset="1" stopColor="var(--blue)" stopOpacity="0.06" />
          </linearGradient>
          <linearGradient id="l2Grad" x1="0" y1="0" x2="0" y2="1">
            <stop offset="0" stopColor="var(--violet)" stopOpacity="0.8" />
            <stop offset="1" stopColor="var(--violet)" stopOpacity="0.05" />
          </linearGradient>
          <linearGradient id="gnGrad" x1="0" y1="0" x2="0" y2="1">
            <stop offset="0" stopColor="var(--teal)" stopOpacity="0.75" />
            <stop offset="1" stopColor="var(--teal)" stopOpacity="0.04" />
          </linearGradient>
        </defs>

        {/* domain bar */}
        <text x={0} y={20} className="track-label">
          {t("variant.trackDomains")}
        </text>
        <rect x={x0} y={8} width={x1 - x0} height={20} fill="var(--bg-soft)" />
        {data.domains.map((d, i) => {
          const x = sx(d.begin);
          const w = Math.max(2, sx(d.end) - sx(d.begin));
          const sameLevel = data.domains.slice(0, i).filter((o) => o.begin < d.end && o.end > d.begin).length;
          return (
            <g key={`${d.type}-${d.begin}-${d.end}`}>
              <rect
                x={x}
                y={8 + (sameLevel % 2) * 10}
                width={w}
                height={10}
                fill={DOMAIN_TONES[d.type]}
                opacity={d.type === "Domain" ? 0.85 : 0.42}
              >
                <title>{`${d.type} ${d.begin}–${d.end}${d.description ? ` · ${d.description}` : ""}`}</title>
              </rect>
            </g>
          );
        })}

        {tracks.map((tr) => (
          <g key={tr.key}>
            <text x={0} y={tr.y + tr.h / 2 + 3} className="track-label">
              {tr.label}
            </text>
            <rect x={x0} y={tr.y} width={x1 - x0} height={tr.h} fill="var(--bg-soft)" opacity="0.55" />
          </g>
        ))}

        {/* ClinVar bins */}
        {data.clinvarBins.map((v, i) => {
          if (!v) return null;
          const bw = (x1 - x0) / data.clinvarBins.length;
          const h = (v / data.clinvarMax) * 20;
          return (
            <rect
              key={i}
              x={x0 + i * bw}
              y={66 - h}
              width={Math.max(1, bw - 0.4)}
              height={h}
              fill={data.clinvarPatho[i] > 0 ? "var(--accent)" : "var(--muted)"}
              opacity={data.clinvarPatho[i] > 0 ? 0.85 : 0.45}
            />
          );
        })}

        <path d={areaPath(data.gnomadLog, x0, x1, 80, 22)} stroke="var(--teal)" strokeWidth="1.4" fill="url(#gnGrad)" />
        <path d={areaPath(data.amValues, x0, x1, 116, 22)} stroke="var(--amber)" strokeWidth="1.6" fill="url(#amGrad)" />
        <path d={areaPath(data.l1Max, x0, x1, 152, 22)} stroke="var(--blue)" strokeWidth="1.4" fill="url(#l1Grad)" />
        <path d={areaPath(data.l2Values, x0, x1, 188, 22)} stroke="var(--violet)" strokeWidth="1.6" fill="url(#l2Grad)" />

        {/* axis */}
        <line x1={x0} y1={220} x2={x1} y2={220} stroke="var(--line-strong)" />
        {[0, 0.25, 0.5, 0.75, 1].map((f) => {
          const p = Math.max(1, Math.round(f * length));
          return (
            <g key={f}>
              <line x1={sx(p)} y1={220} x2={sx(p)} y2={224} stroke="var(--line-strong)" />
              <text x={sx(p)} y={238} textAnchor="middle" className="track-tick mono">
                {p}
              </text>
            </g>
          );
        })}
        <text x={x1} y={238} textAnchor="end" className="track-tick mono" opacity="0">
          {length}
        </text>

        {/* hover line */}
        {hover !== null && (
          <line x1={sx(hover)} y1={4} x2={sx(hover)} y2={220} stroke="var(--ink)" strokeWidth="1" strokeDasharray="2 3" opacity="0.35" />
        )}

        {/* variant marker */}
        {pos !== null && pos >= 1 && pos <= length && (
          <g className="track-marker">
            <line x1={sx(pos)} y1={2} x2={sx(pos)} y2={220} stroke="var(--accent)" strokeWidth="1.6" />
            <path d={`M${sx(pos)},2 l-5,-7 h10 z`} fill="var(--accent)" transform="translate(0,7)" />
            <g transform={`translate(${Math.min(x1 - 4, Math.max(x0 + 4, sx(pos)))}, 12)`}>
              <rect x={-26} y={-10} width={52} height={15} fill="var(--accent)" />
              <text x={0} y={1} textAnchor="middle" className="track-flag mono">
                {pos}
              </text>
            </g>
          </g>
        )}
      </svg>
      </div>

      <div className="track-readout" aria-live="polite">
        {hoverInfo ? (
          <>
            <strong className="mono">p.{hoverInfo.aa}{hoverInfo.pos}</strong>
            <span>AM <b className="mono">{hoverInfo.am === null || hoverInfo.am === undefined ? "—" : fmt(hoverInfo.am)}</b></span>
            <span>L1 <b className="mono">{hoverInfo.l1 === null || hoverInfo.l1 === undefined ? "—" : fmt(hoverInfo.l1)}</b></span>
            <span>L2 <b className="mono">{hoverInfo.l2 === null || hoverInfo.l2 === undefined ? "—" : fmt(hoverInfo.l2)}</b></span>
            <span>gnomAD <b className="mono">{hoverInfo.af ? fmtAf(hoverInfo.af) : "—"}</b></span>
            <span>ClinVar <b className="mono">{hoverInfo.clinvar ?? "—"}</b></span>
          </>
        ) : (
          <span className="muted">{t("variant.mapHint")}</span>
        )}
      </div>

      <div className="track-legend">
        <span><i style={{ background: "var(--accent)" }} />ClinVar</span>
        <span><i style={{ background: "var(--teal)" }} />gnomAD</span>
        <span><i style={{ background: "var(--amber)" }} />AlphaMissense</span>
        <span><i style={{ background: "var(--blue)" }} />L1 max</span>
        <span><i style={{ background: "var(--violet)" }} />L2</span>
        <span className="muted">{t("variant.mapHint")}</span>
      </div>
    </div>
  );
}
