import { useState, type ReactNode } from "react";
import { createPortal } from "react-dom";

export function Tip({
  text,
  children,
}: {
  text?: string | null;
  children: ReactNode;
}) {
  const [box, setBox] = useState<{ left: number; top: number } | null>(null);
  if (!text) return <>{children}</>;
  return (
    <span
      className="tip-anchor"
      onMouseEnter={(e) => {
        const r = e.currentTarget.getBoundingClientRect();
        const width = 280;
        const left = Math.min(window.innerWidth - width - 12, Math.max(12, r.left + r.width / 2 - width / 2));
        const top = Math.min(window.innerHeight - 72, r.bottom + 8);
        setBox({ left, top });
      }}
      onMouseLeave={() => setBox(null)}
      onFocus={(e) => {
        const r = e.currentTarget.getBoundingClientRect();
        setBox({ left: Math.max(12, r.left), top: r.bottom + 8 });
      }}
      onBlur={() => setBox(null)}
    >
      {children}
      {box
        ? createPortal(
            <div className="float-tip" role="tooltip" style={{ left: box.left, top: box.top }}>
              {text}
            </div>,
            document.body,
          )
        : null}
    </span>
  );
}
