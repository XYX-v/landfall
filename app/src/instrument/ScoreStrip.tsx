import { useEffect, useState } from "react";
import { prefersReducedMotion } from "../lib/motion";

function TickValue({ value }: { value: string }) {
  const [shown, setShown] = useState(value);

  useEffect(() => {
    if (prefersReducedMotion() || value === "—" || value === "") {
      setShown(value);
      return;
    }
    const target = Number(value);
    if (!Number.isFinite(target)) {
      setShown(value);
      return;
    }
    const decimals = (value.split(".")[1] ?? "").length;
    const from = 0;
    const t0 = performance.now();
    const dur = 520;
    let raf = 0;
    const step = (now: number) => {
      const k = Math.min(1, (now - t0) / dur);
      const ease = 1 - (1 - k) ** 3;
      setShown((from + (target - from) * ease).toFixed(decimals));
      if (k < 1) raf = requestAnimationFrame(step);
      else setShown(value);
    };
    raf = requestAnimationFrame(step);
    return () => cancelAnimationFrame(raf);
  }, [value]);

  return <>{shown}</>;
}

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
          <b>
            <TickValue value={x.value} />
          </b>
        </div>
      ))}
    </div>
  );
}
