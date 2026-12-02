import { useState } from "react";
import type { AmStripSite, ExonSpan, GnomadPop, GtexTissue } from "../data/types";
import { copy } from "../i18n";
import { formatAf } from "../data/select";
import type { EvidenceTab } from "../store/workspace";
import { useWorkspace } from "../store/workspace";
import { MolCanvas } from "./MolCanvas";

function scale(value: number, min: number, max: number, x0: number, x1: number) {
  if (max <= min) return (x0 + x1) / 2;
  return x0 + ((value - min) / (max - min)) * (x1 - x0);
}

function amFill(cls?: string | null) {
  if (cls === "likely_pathogenic" || cls === "pathogenic") return "var(--danger)";
  if (cls === "likely_benign" || cls === "benign") return "var(--exon)";
  if (cls === "ambiguous") return "#c9a227";
  return "var(--faint)";
}

export function TranscriptTrack({
  title,
  caption,
  chrom,
  geneStart,
  geneEnd,
  exons,
  variantPos,
}: {
  title: string;
  caption: string;
  chrom?: string;
  geneStart?: number;
  geneEnd?: number;
  exons?: ExonSpan[];
  variantPos?: number;
}) {
  const has = Boolean(exons?.length && geneStart != null && geneEnd != null);
  const min = geneStart ?? 0;
  const max = geneEnd ?? 1;
  const xOf = (pos: number) => scale(pos, min, max, 40, 960);
  return (
    <div className="pane">
      <div className="pane-head">
        <b>{title}</b>
        <em>{caption}</em>
      </div>
      <div className="viz" aria-hidden="true">
        <svg viewBox="0 0 1000 88" preserveAspectRatio="none">
          {Array.from({ length: 11 }, (_, i) => (
            <g key={i}>
              <line x1={40 + i * 92} y1="10" x2={40 + i * 92} y2={i % 5 === 0 ? 24 : 16} stroke="var(--line-strong)" strokeWidth="1.2" />
              {i % 5 === 0 && (
                <text x={40 + i * 92} y="34" textAnchor="middle" fill="var(--faint)" fontSize="11" fontFamily="var(--font-mono)">
                  {has && chrom && i === 0 ? `chr${chrom}` : i === 0 ? "—" : ""}
                </text>
              )}
            </g>
          ))}
          <line x1="40" y1="18" x2="960" y2="18" stroke="var(--line-strong)" strokeWidth="1.2" />
          {has ? (
            <>
              <line x1="40" y1="54" x2="960" y2="54" stroke="var(--exon)" strokeWidth="3" />
              {exons!.map((exon) => {
                const x = xOf(exon.start);
                const w = Math.max(2, xOf(exon.end) - x);
                const cds = exon.cds_start != null && exon.cds_end != null;
                return (
                  <g key={`${exon.start}-${exon.end}`}>
                    <rect x={x} y="50" width={w} height="8" rx="1" fill="var(--exon)" opacity="0.45" />
                    {cds && (
                      <rect
                        x={xOf(exon.cds_start!)}
                        y="46"
                        width={Math.max(2, xOf(exon.cds_end!) - xOf(exon.cds_start!))}
                        height="16"
                        rx="2"
                        fill="var(--cds)"
                        opacity="0.55"
                      />
                    )}
                  </g>
                );
              })}
            </>
          ) : (
            <>
              <line x1="80" y1="54" x2="920" y2="54" stroke="var(--exon)" strokeWidth="3" />
              <rect x="140" y="46" width="70" height="16" rx="2" fill="var(--cds)" opacity="0.35" />
              <rect x="230" y="46" width="120" height="16" rx="2" fill="var(--cds)" opacity="0.35" />
              <rect x="380" y="46" width="55" height="16" rx="2" fill="var(--cds)" opacity="0.35" />
              <rect x="470" y="46" width="160" height="16" rx="2" fill="var(--cds)" opacity="0.55" />
              <rect x="660" y="46" width="90" height="16" rx="2" fill="var(--cds)" opacity="0.35" />
              <rect x="780" y="46" width="50" height="16" rx="2" fill="var(--cds)" opacity="0.35" />
            </>
          )}
          {(() => {
            const x = has && variantPos != null ? xOf(variantPos) : 500;
            return (
              <>
                <line x1={x} y1="8" x2={x} y2="80" stroke="var(--danger)" strokeDasharray="3 3" />
                <circle cx={x} cy="54" r="4" fill="var(--danger)" />
              </>
            );
          })()}
        </svg>
      </div>
    </div>
  );
}

export function ProteinStrip({
  title,
  caption,
  length,
  features,
  lollipops,
  gnomadDots,
  amStrip,
  activePos,
  onPickPos,
}: {
  title: string;
  caption: string;
  length?: number;
  features?: Array<{ type: string; begin: number; end: number }>;
  lollipops?: Array<{ protein_pos: number }>;
  gnomadDots?: Array<{ protein_pos: number }>;
  amStrip?: AmStripSite[];
  activePos?: number;
  onPickPos?: (pos: number) => void;
}) {
  const has = Boolean(length && length > 0);
  const xOf = (pos: number) => scale(pos, 1, length ?? 1, 48, 952);
  const domains = (features ?? []).filter((f) => f.type === "Domain" || f.type === "Repeat" || f.type === "Region");
  return (
    <div className="pane">
      <div className="pane-head">
        <b>{title}</b>
        <em>{caption}</em>
      </div>
      <div className="viz">
        <svg
          viewBox="0 0 1000 96"
          preserveAspectRatio="none"
          data-testid="protein-svg"
          onClick={(e) => {
            if (!onPickPos || !has) return;
            const svg = e.currentTarget;
            const rect = svg.getBoundingClientRect();
            const x = ((e.clientX - rect.left) / Math.max(1, rect.width)) * 1000;
            const pos = Math.round(1 + ((x - 48) / (952 - 48)) * ((length ?? 1) - 1));
            onPickPos(Math.min(length ?? 1, Math.max(1, pos)));
          }}
        >
          <line x1="48" y1="58" x2="952" y2="58" stroke="var(--line-strong)" strokeWidth="6" strokeLinecap="round" />
          {has
            ? domains.slice(0, 12).map((d) => (
                <rect
                  key={`${d.type}-${d.begin}-${d.end}`}
                  x={xOf(d.begin)}
                  y="48"
                  width={Math.max(4, xOf(d.end) - xOf(d.begin))}
                  height="20"
                  rx="4"
                  fill="var(--domain)"
                  opacity="0.85"
                />
              ))
            : (
              <>
                <rect x="80" y="48" width="140" height="20" rx="4" fill="var(--domain)" />
                <rect x="250" y="48" width="90" height="20" rx="4" fill="var(--domain)" />
                <rect x="430" y="48" width="210" height="20" rx="4" fill="var(--accent)" opacity="0.28" />
                <rect x="680" y="48" width="160" height="20" rx="4" fill="var(--domain)" />
              </>
            )}
          {(has ? (lollipops ?? []).slice(0, 40) : [180, 310, 500, 610, 760].map((x) => ({ protein_pos: x }))).map(
            (item, i) => {
              const x = has ? xOf(item.protein_pos) : (item.protein_pos as number);
              return (
                <g key={`${item.protein_pos}-${i}`}>
                  <line x1={x} y1="58" x2={x} y2="24" stroke="var(--faint)" strokeWidth="1.2" />
                  <circle cx={x} cy="20" r="4" fill="var(--line-strong)" />
                </g>
              );
            },
          )}
          {has && (amStrip ?? []).length > 0 && (
            <g data-testid="am-strip">
              {(amStrip ?? []).map((item) => {
                const x = xOf(item.protein_pos);
                return (
                  <rect
                    key={`am-${item.protein_pos}`}
                    x={x}
                    y="68"
                    width="1.6"
                    height="8"
                    fill={amFill(item.am_class)}
                    opacity="0.9"
                  />
                );
              })}
            </g>
          )}
          {has && (gnomadDots ?? []).length > 0 && (
            <g data-testid="gnomad-dots">
              {(gnomadDots ?? []).slice(0, 250).map((item, i) => {
                const x = xOf(item.protein_pos);
                return <circle key={`g-${item.protein_pos}-${i}`} cx={x} cy="86" r="2.4" fill="var(--accent)" opacity="0.85" />;
              })}
            </g>
          )}
          {(() => {
            const x = has && activePos != null ? xOf(activePos) : 500;
            return (
              <g
                className="protein-needle"
                data-testid="protein-needle"
                style={{ transform: `translate(${x}px, 0)` }}
              >
                <line x1="0" y1="8" x2="0" y2="88" stroke="var(--danger)" strokeWidth="2" />
                <circle cx="0" cy="18" r="5.5" fill="var(--danger)" stroke="var(--surface)" strokeWidth="1.5" />
              </g>
            );
          })()}
        </svg>
      </div>
    </div>
  );
}

export function StructureView({
  title,
  caption,
  body,
  cifUrl,
  residue,
  alphafold,
  experimental,
  forceModel,
  pocketResidues,
  pocketColor,
  residueLabel,
  onResidueClick,
  onMakeCandidate,
}: {
  title: string;
  caption: string;
  body: string;
  cifUrl?: string | null;
  residue?: number;
  alphafold?: { url?: string | null; residue?: number; label?: string };
  experimental?: { url?: string | null; residue?: number; chain?: string | null; label?: string };
  forceModel?: "pdb" | "af";
  pocketResidues?: number[];
  pocketColor?: string;
  residueLabel?: string | null;
  onResidueClick?: (pos: number) => void;
  onMakeCandidate?: () => void;
}) {
  const t = copy[useWorkspace((s) => s.lang)];
  const pdbUrl = experimental?.url;
  const afUrl = alphafold?.url ?? cifUrl;
  const [source, setSource] = useState<"pdb" | "af" | null>(afUrl ? "af" : null);
  const resolved = source ?? forceModel ?? (afUrl ? "af" : "pdb");
  const usePdb = resolved === "pdb" && Boolean(pdbUrl);
  const activeUrl = usePdb ? pdbUrl : afUrl;
  const activeResidue = usePdb ? experimental?.residue : (alphafold?.residue ?? residue);
  const activeChain = usePdb ? experimental?.chain ?? undefined : "A";
  const activeCaption = usePdb ? experimental?.label ?? caption : alphafold?.label ?? caption;
  const focusLabel = residueLabel || (activeResidue != null ? `p.${activeResidue}` : null);
  return (
    <div className="pane">
      <div className="pane-head">
        <b>{title}</b>
        <em>{activeCaption}</em>
        {pdbUrl && afUrl && (
          <span className="chip-row" style={{ margin: 0 }}>
            <button className="chip" type="button" aria-pressed={usePdb} onClick={() => setSource("pdb")}>
              PDB
            </button>
            <button className="chip" type="button" aria-pressed={!usePdb} onClick={() => setSource("af")}>
              AF
            </button>
          </span>
        )}
        {onMakeCandidate && (
          <button className="chip" type="button" data-testid="mol-pick-residue" onClick={onMakeCandidate}>
            residue
          </button>
        )}
      </div>
      <div className={activeUrl ? "mol has-viewer" : "mol"}>
        {!activeUrl && (
          <svg className="mol-axis" viewBox="0 0 56 56" aria-hidden="true">
            <line x1="8" y1="48" x2="48" y2="48" stroke="#ff6b6b" strokeWidth="2" />
            <line x1="8" y1="48" x2="8" y2="10" stroke="#69db7c" strokeWidth="2" />
            <line x1="8" y1="48" x2="36" y2="22" stroke="#74c0fc" strokeWidth="2" />
            <text x="50" y="52" fontSize="8" fill="#ff6b6b">x</text>
            <text x="2" y="9" fontSize="8" fill="#69db7c">y</text>
            <text x="38" y="20" fontSize="8" fill="#74c0fc">z</text>
          </svg>
        )}
        <MolCanvas
          cifUrl={activeUrl}
          residue={activeResidue}
          chain={activeChain}
          alphafoldView={!usePdb}
          pocketResidues={pocketResidues}
          pocketColor={pocketColor}
          fallback={body}
          onResidueClick={onResidueClick}
        />
        {activeUrl ? (
          <div className="mol-hud" data-testid="mol-legend">
            {focusLabel ? <div className="mol-focus-tag">{focusLabel}</div> : null}
            <div className="mol-legend">
              {focusLabel ? (
                <span className="legend-item">
                  <i className="swatch swatch-mut" />
                  {t.mutFocus}
                </span>
              ) : null}
              {!usePdb ? (
                <span className="legend-item legend-plddt" title={t.plddt}>
                  <i className="plddt-bar" aria-hidden="true" />
                  {t.plddt}
                </span>
              ) : (
                <span className="legend-item">
                  <i className="swatch swatch-lig" />
                  {t.ligandLegend}
                </span>
              )}
              {pocketResidues && pocketResidues.length > 0 ? (
                <span className="legend-item">
                  <i className="swatch" style={{ background: pocketColor || "#3bc9db" }} />
                  {t.layerPockets}
                </span>
              ) : null}
            </div>
          </div>
        ) : null}
      </div>
    </div>
  );
}

const CHEM_ROWS = 8;

export function CompoundTable({
  title,
  caption,
  columns,
  rows,
  rowKinds,
  selectedIndex,
  onRowClick,
  detail,
  testIdRows,
}: {
  title: string;
  caption: string;
  columns: string[];
  rows?: string[][];
  rowKinds?: Array<string | null | undefined>;
  selectedIndex?: number | null;
  onRowClick?: (index: number) => void;
  detail?: string | null;
  testIdRows?: boolean;
}) {
  const body =
    rows && rows.length > 0
      ? rows
      : Array.from({ length: CHEM_ROWS }, () => columns.map(() => "—"));
  return (
    <div className="pane">
      <div className="pane-head">
        <b>{title}</b>
        <em>{caption}</em>
      </div>
      <div className="table-wrap">
        <table className="data-table">
          <thead>
            <tr>
              {columns.map((col) => (
                <th key={col}>{col}</th>
              ))}
            </tr>
          </thead>
          <tbody>
            {body.map((row, i) => (
              <tr
                key={i}
                className={[rowKinds?.[i] ? `row-${rowKinds[i]}` : "", selectedIndex === i ? "row-selected" : ""]
                  .filter(Boolean)
                  .join(" ")}
                onClick={onRowClick ? () => onRowClick(i) : undefined}
                data-testid={(testIdRows ?? Boolean(onRowClick)) ? `chem-row-${i}` : undefined}
              >
                {columns.map((col, j) => (
                  <td key={col}>{row[j] ?? "—"}</td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {detail ? <p className="empty" data-testid="chem-row-detail">{detail}</p> : null}
    </div>
  );
}

export function EvidenceMetrics({
  tab,
  labels,
  note,
}: {
  tab: EvidenceTab;
  labels: Record<EvidenceTab, { k: string; v: string }[]>;
  note: string;
}) {
  return (
    <>
      <dl className="metrics">
        {labels[tab].map((row) => (
          <div key={row.k} title={`${row.k}: ${row.v}`}>
            <dt>{row.k}</dt>
            <dd>{row.v}</dd>
          </div>
        ))}
      </dl>
      <p className="note">{note}</p>
    </>
  );
}

export function AncestryBars({
  populations,
  empty,
}: {
  populations: GnomadPop[];
  empty: string;
}) {
  if (!populations.length) return <p className="note">{empty}</p>;
  const maxAf = Math.max(...populations.map((row) => row.af ?? 0), 0);
  return (
    <div className="bar-list" data-testid="gnomad-ancestry">
      {populations.map((row) => {
        const af = row.af ?? 0;
        const width = maxAf > 0 ? Math.max(2, (af / maxAf) * 100) : 0;
        return (
          <div className="bar-row" key={row.id}>
            <span className="bar-label">{row.id.toUpperCase()}</span>
            <span className="bar-track" aria-hidden="true">
              <span className="bar-fill ancestry" style={{ width: `${af > 0 ? width : 0}%` }} />
            </span>
            <span className="bar-value">{formatAf(row.af) ?? "—"}</span>
          </div>
        );
      })}
    </div>
  );
}

export function SaturationHeatmap({
  symbol,
  aminoAcids,
  wt,
  scores,
  classes,
  activePos,
  onPick,
  empty,
}: {
  symbol?: string;
  aminoAcids?: string;
  wt?: string;
  scores?: Array<Array<number | null | undefined>>;
  classes?: Array<Array<string | null | undefined>>;
  activePos?: number;
  onPick?: (query: string) => void;
  empty: string;
}) {
  const aa = aminoAcids || "ACDEFGHIKLMNPQRSTVWY";
  const length = scores?.length ?? 0;
  if (!length || !scores) return <p className="note">{empty}</p>;
  const window = 48;
  const center = Math.max(1, activePos ?? 1);
  let start = Math.max(1, center - Math.floor(window / 2));
  const end = Math.min(length, start + window - 1);
  start = Math.max(1, end - window + 1);
  const cols: number[] = [];
  for (let p = start; p <= end; p += 1) cols.push(p);
  return (
    <div className="sat-wrap" data-testid="am-saturation">
      <div className="sat-grid" style={{ gridTemplateColumns: `28px repeat(${cols.length}, minmax(10px, 1fr))` }}>
        <span />
        {cols.map((pos) => (
          <span key={`h-${pos}`} className={pos === activePos ? "sat-head active" : "sat-head"}>
            {pos === start || pos === end || pos === activePos ? pos : ""}
          </span>
        ))}
        {aa.split("").map((letter, i) => (
          <div key={letter} className="sat-row">
            <span className="sat-aa">{letter}</span>
            {cols.map((pos) => {
              const score = scores[pos - 1]?.[i];
              const cls = classes?.[pos - 1]?.[i];
              const ref = wt?.[pos - 1] ?? "";
              const self = ref === letter;
              const query = symbol && ref ? `${symbol} ${ref}${pos}${letter}` : "";
              return (
                <button
                  key={`${pos}-${letter}`}
                  type="button"
                  className={pos === activePos ? "sat-cell active" : "sat-cell"}
                  data-testid={query ? `am-cell-${ref}${pos}${letter}` : undefined}
                  disabled={self || score == null || !onPick || !query}
                  title={score == null || self ? undefined : `${ref}${pos}${letter} ${score} ${cls ?? ""}`.trim()}
                  style={{ background: self ? "transparent" : amFill(cls) }}
                  onClick={() => query && onPick?.(query)}
                />
              );
            })}
          </div>
        ))}
      </div>
    </div>
  );
}

export function GtexHeatmap({
  groups,
  empty,
  caption,
  usage,
  usageLabel,
  selectedId,
  onPickIsoform,
}: {
  groups: Array<{ system: string; tissues: GtexTissue[] }>;
  empty: string;
  caption?: string;
  usage?: Array<{ transcript_id: string; median_tpm: number }>;
  usageLabel?: string;
  selectedId?: string | null;
  onPickIsoform?: (id: string) => void;
}) {
  const max = Math.max(...groups.flatMap((g) => g.tissues.map((t) => t.median_tpm)), 0);
  if (!groups.length || max <= 0) return <p className="note">{empty}</p>;
  const usageMax = Math.max(...(usage ?? []).map((row) => row.median_tpm), 0);
  return (
    <div className="bar-list" data-testid="gtex-heatmap">
      {caption ? <div className="bar-system">{caption}</div> : null}
      {usage && usage.length > 0 ? (
        <div className="bar-group" data-testid="gtex-isoform-usage">
          <div className="bar-system">{usageLabel}</div>
          {usage.map((row) => {
            const width = usageMax > 0 ? Math.max(2, (row.median_tpm / usageMax) * 100) : 0;
            const selected = selectedId?.split(".")[0] === row.transcript_id.split(".")[0];
            return (
              <button
                className="bar-row gtex-iso"
                type="button"
                key={row.transcript_id}
                data-testid={`gtex-iso-${row.transcript_id}`}
                aria-pressed={selected}
                onClick={() => onPickIsoform?.(row.transcript_id)}
              >
                <span className="bar-label" title={row.transcript_id}>
                  {row.transcript_id.replace("ENST", "")}
                </span>
                <span className="bar-track" aria-hidden="true">
                  <span className="bar-fill gtex" style={{ width: `${width}%` }} />
                </span>
                <span className="bar-value">{row.median_tpm.toPrecision(4)}</span>
              </button>
            );
          })}
        </div>
      ) : null}
      {groups.map((group) => (
        <div key={group.system} className="bar-group">
          <div className="bar-system">{group.system}</div>
          {group.tissues.map((row) => {
            const short = row.tissue.startsWith(`${group.system} - `)
              ? row.tissue.slice(group.system.length + 3)
              : row.tissue;
            const width = max > 0 ? Math.max(2, (row.median_tpm / max) * 100) : 0;
            return (
              <div className="bar-row" key={row.tissue}>
                <span className="bar-label" title={row.tissue}>
                  {short}
                </span>
                <span className="bar-track" aria-hidden="true">
                  <span className="bar-fill gtex" style={{ width: `${width}%` }} />
                </span>
                <span className="bar-value">{row.median_tpm.toPrecision(4)}</span>
              </div>
            );
          })}
        </div>
      ))}
    </div>
  );
}
