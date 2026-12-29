/** Values appear as recorded. No count-up: a score must never show a number it is not. */
export function ScoreStrip({
  items,
  label = "Scores",
}: {
  items: Array<{ label: string; value: string }>;
  label?: string;
}) {
  if (!items.length) return null;
  return (
    <div className="desk__scores" data-tour="scores" role="group" aria-label={label}>
      {items.map((x) => (
        <div className="desk__score" key={x.label}>
          <span>{x.label}</span>
          <b>{x.value}</b>
        </div>
      ))}
    </div>
  );
}
