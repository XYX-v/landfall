function scale(value: number, min: number, max: number, x0: number, x1: number) {
  if (max <= min) return (x0 + x1) / 2;
  return x0 + ((value - min) / (max - min)) * (x1 - x0);
}

export function ProteinRuler({
  length,
  features,
  activePos,
  onPickPos,
}: {
  length?: number;
  features?: Array<{ type: string; begin: number; end: number; description?: string | null }>;
  activePos?: number;
  onPickPos?: (pos: number) => void;
}) {
  const has = Boolean(length && length > 0);
  const xOf = (pos: number) => scale(pos, 1, length ?? 1, 48, 952);
  const domains = (features ?? []).filter((f) => f.type === "Domain" || f.type === "Repeat");
  const x = has && activePos != null ? xOf(activePos) : 500;
  return (
    <div className="viz" data-testid="view-protein">
      <svg
        viewBox="0 0 1000 88"
        preserveAspectRatio="none"
        data-testid="protein-ruler"
        onClick={(e) => {
          if (!onPickPos || !has) return;
          const svg = e.currentTarget;
          const rect = svg.getBoundingClientRect();
          const px = ((e.clientX - rect.left) / Math.max(1, rect.width)) * 1000;
          const pos = Math.round(1 + ((px - 48) / (952 - 48)) * ((length ?? 1) - 1));
          onPickPos(Math.min(length ?? 1, Math.max(1, pos)));
        }}
      >
        <line x1="48" y1="52" x2="952" y2="52" stroke="var(--line-strong)" strokeWidth="2" />
        {domains.slice(0, 8).map((d) => (
          <g key={`${d.type}-${d.begin}-${d.end}`}>
            <rect
              x={xOf(d.begin)}
              y="40"
              width={Math.max(4, xOf(d.end) - xOf(d.begin))}
              height="24"
              rx="3"
              fill="var(--accent-soft)"
              stroke="var(--accent)"
              strokeWidth="0.8"
              opacity="0.9"
            />
            {d.description && (
              <text x={xOf(d.begin) + 6} y="34" fill="var(--ink-muted)" fontSize="11" fontFamily="var(--font-mono)">
                {d.description}
              </text>
            )}
          </g>
        ))}
        <text x="48" y="78" fill="var(--faint)" fontSize="11" fontFamily="var(--font-mono)">
          N
        </text>
        <text x="940" y="78" fill="var(--faint)" fontSize="11" fontFamily="var(--font-mono)" textAnchor="end">
          C · {length ?? "—"}
        </text>
        <g className="protein-needle" data-testid="protein-needle" style={{ transform: `translate(${x}px, 0)` }}>
          <line x1="0" y1="10" x2="0" y2="78" stroke="var(--accent)" strokeWidth="1.6" />
          <circle cx="0" cy="18" r="4.5" fill="var(--accent)" />
        </g>
      </svg>
    </div>
  );
}
