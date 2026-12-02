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
  const domains = (features ?? []).filter((f) => f.type === "Domain" || f.type === "Repeat" || f.type === "Region");
  const x = has && activePos != null ? xOf(activePos) : 500;
  return (
    <div className="viz" data-testid="view-protein">
      <svg
        viewBox="0 0 1000 96"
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
        <line x1="48" y1="58" x2="952" y2="58" stroke="var(--line-strong)" strokeWidth="6" strokeLinecap="round" />
        {domains.slice(0, 12).map((d) => (
          <rect
            key={`${d.type}-${d.begin}-${d.end}`}
            x={xOf(d.begin)}
            y="48"
            width={Math.max(4, xOf(d.end) - xOf(d.begin))}
            height="20"
            rx="4"
            fill="var(--surface-2)"
            opacity="0.95"
          />
        ))}
        <g className="protein-needle" data-testid="protein-needle" style={{ transform: `translate(${x}px, 0)` }}>
          <line x1="0" y1="8" x2="0" y2="88" stroke="var(--danger)" strokeWidth="2" />
          <circle cx="0" cy="18" r="5.5" fill="var(--danger)" />
        </g>
      </svg>
    </div>
  );
}
