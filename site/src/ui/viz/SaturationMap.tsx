const AA = "ACDEFGHIKLMNPQRSTVWY";

function color(v: number | null | undefined) {
  if (v == null) return "transparent";
  if (v >= 0.79) return "var(--path-path)";
  if (v >= 0.56) return "var(--path-likely)";
  if (v >= 0.34) return "var(--path-vus)";
  return "var(--path-benign)";
}

export function SaturationMap({
  scores,
  wt,
  center,
  window = 18,
  onPick,
}: {
  scores?: Array<Array<number | null>>;
  wt?: string;
  center?: number;
  window?: number;
  onPick?: (pos: number, aa: string) => void;
}) {
  if (!scores?.length) return <p data-testid="sat-empty">—</p>;
  const len = scores.length;
  const mid = center ?? Math.ceil(len / 2);
  const a = Math.max(1, mid - window);
  const b = Math.min(len, mid + window);
  const cols: number[] = [];
  for (let p = a; p <= b; p++) cols.push(p);
  return (
    <div className="sat" data-testid="sat-map">
      <table>
        <thead>
          <tr>
            <th />
            {cols.map((p) => (
              <th key={p}>{p === mid ? p : ""}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {AA.split("").map((aa, i) => (
            <tr key={aa}>
              <th>{aa}</th>
              {cols.map((p) => {
                const cell = scores[p - 1]?.[i];
                const isWt = wt && wt[p - 1] === aa;
                return (
                  <td
                    key={`${aa}-${p}`}
                    style={{ background: isWt ? "var(--line)" : color(cell) }}
                    title={`${p}${aa}${cell == null ? " missing" : ` ${cell}`}`}
                    onClick={() => onPick?.(p, aa)}
                  />
                );
              })}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
