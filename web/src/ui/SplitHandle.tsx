import { useRef } from "react";

type Props = {
  axis: "x" | "y";
  onDelta: (delta: number) => void;
  label: string;
};

export function SplitHandle({ axis, onDelta, label }: Props) {
  const last = useRef<number | null>(null);

  const onPointerDown = (e: React.PointerEvent<HTMLDivElement>) => {
    e.currentTarget.setPointerCapture(e.pointerId);
    last.current = axis === "x" ? e.clientX : e.clientY;
  };

  const onPointerMove = (e: React.PointerEvent<HTMLDivElement>) => {
    if (last.current == null) return;
    const now = axis === "x" ? e.clientX : e.clientY;
    onDelta(now - last.current);
    last.current = now;
  };

  const onPointerUp = () => {
    last.current = null;
  };

  return (
    <div
      className={axis === "x" ? "split-h" : "split-v"}
      role="separator"
      aria-orientation={axis === "x" ? "vertical" : "horizontal"}
      aria-label={label}
      tabIndex={0}
      onPointerDown={onPointerDown}
      onPointerMove={onPointerMove}
      onPointerUp={onPointerUp}
    />
  );
}
