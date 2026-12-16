import type { ExonSpan } from "../../lib/types";

function scale(value: number, min: number, max: number, x0: number, x1: number) {
  if (max <= min) return (x0 + x1) / 2;
  return x0 + ((value - min) / (max - min)) * (x1 - x0);
}

export function TranscriptTrack({
  chrom,
  geneStart,
  geneEnd,
  exons,
  variantPos,
  transcriptId,
}: {
  chrom?: string;
  geneStart?: number;
  geneEnd?: number;
  exons?: ExonSpan[];
  variantPos?: number;
  transcriptId?: string;
}) {
  const has = Boolean(exons?.length && geneStart != null && geneEnd != null);
  const min = geneStart ?? 0;
  const max = geneEnd ?? 1;
  const xOf = (pos: number) => scale(pos, min, max, 40, 960);
  return (
    <div className="viz" data-testid="view-track" data-transcript={transcriptId ?? ""}>
      <svg viewBox="0 0 1000 72" preserveAspectRatio="none">
        <line x1="40" y1="40" x2="960" y2="40" stroke="var(--line-strong)" strokeWidth="1" />
        {has ? (
          <>
            {exons!.map((exon) => {
              const x = xOf(exon.start);
              const w = Math.max(2, xOf(exon.end) - x);
              const cds = exon.cds_start != null && exon.cds_end != null;
              return (
                <g key={`${exon.start}-${exon.end}`}>
                  <rect x={x} y="36" width={w} height="8" rx="1" fill="var(--line-strong)" />
                  {cds && (
                    <rect
                      x={xOf(exon.cds_start!)}
                      y="32"
                      width={Math.max(2, xOf(exon.cds_end!) - xOf(exon.cds_start!))}
                      height="16"
                      rx="2"
                      fill="var(--plddt-70)"
                      opacity="0.85"
                    />
                  )}
                </g>
              );
            })}
            {chrom && (
              <text x="40" y="18" fill="var(--faint)" fontSize="11" fontFamily="var(--font-mono)">
                chr{chrom}
              </text>
            )}
          </>
        ) : (
          <line x1="80" y1="40" x2="920" y2="40" stroke="var(--line)" strokeWidth="2" strokeDasharray="4 6" />
        )}
        {(() => {
          const x = has && variantPos != null ? xOf(variantPos) : 500;
          return (
            <>
              <line x1={x} y1="8" x2={x} y2="64" stroke="var(--accent)" strokeWidth="1.4" />
              <circle cx={x} cy="40" r="3.5" fill="var(--accent)" />
            </>
          );
        })()}
      </svg>
    </div>
  );
}
