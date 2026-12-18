import { useLayoutEffect, useRef, useState } from "react";
import { useApp } from "../lib/store";
import type { TourStepDef } from "../lib/tour";

const CARD_W = 400;
const GAP = 16;

function placeCard(target: DOMRect | null, cardH: number): { top: number; left: number } {
  const vw = window.innerWidth;
  const vh = window.innerHeight;
  const nav = 56;
  const width = Math.min(CARD_W, vw - 24);
  const height = Math.max(cardH, 180);
  const report = document.querySelector(".desk__report")?.getBoundingClientRect() ?? null;
  const reportLeft = report?.left ?? vw;

  let left = 12;
  let top = nav + 12;

  if (reportLeft > width + 40) {
    left = Math.max(12, reportLeft - width - GAP);
    if (target) {
      top = Math.min(Math.max(nav + 12, target.top), vh - height - 12);
    } else {
      top = nav + 12;
    }
    return { top, left };
  }

  if (target) {
    if (target.top - nav > height + GAP + 8) {
      return { top: target.top - height - GAP, left: 12 };
    }
    if (vh - target.bottom > height + GAP + 8) {
      return { top: target.bottom + GAP, left: 12 };
    }
  }
  return { top: nav + 8, left: 12 };
}

export function Tour({
  steps,
  step,
  onStep,
  onClose,
}: {
  steps: TourStepDef[];
  step: number;
  onStep: (n: number) => void;
  onClose: () => void;
}) {
  const { t } = useApp();
  const current = steps[step];
  const last = step === steps.length - 1;
  const cardRef = useRef<HTMLDivElement>(null);
  const [pos, setPos] = useState({ top: 68, left: 16 });

  useLayoutEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key !== "Escape") return;
      e.preventDefault();
      onClose();
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onClose]);

  useLayoutEffect(() => {
    if (!current) return;
    let target: Element | null = null;
    const apply = () => {
      target = document.querySelector(current.anchor);
      target?.classList.add("is-tour-target");
      target?.scrollIntoView({ block: "nearest", inline: "nearest", behavior: "smooth" });
      const rect = target?.getBoundingClientRect() ?? null;
      const h = cardRef.current?.offsetHeight ?? 220;
      setPos(placeCard(rect && rect.height > 0 ? rect : null, h));
    };
    const frame = window.requestAnimationFrame(() => {
      apply();
      window.requestAnimationFrame(apply);
    });
    const scroller = document.querySelector(".desk__scroll");
    scroller?.addEventListener("scroll", apply, { passive: true });
    window.addEventListener("resize", apply);
    return () => {
      window.cancelAnimationFrame(frame);
      scroller?.removeEventListener("scroll", apply);
      window.removeEventListener("resize", apply);
      document.querySelectorAll(".is-tour-target").forEach((el) => el.classList.remove("is-tour-target"));
    };
  }, [current]);

  if (!current) return null;
  return (
    <div
      ref={cardRef}
      className="tour"
      role="dialog"
      aria-modal="true"
      aria-live="polite"
      aria-label={t("variant.tour")}
      style={{ top: pos.top, left: pos.left }}
    >
      <div className="tour__inner">
        <div className="tour__top">
          <span className="mono tour__count">
            {t("tour.step", { n: step + 1, total: steps.length })} · {t("variant.tour")}
          </span>
          <button type="button" className="icon-btn tour__close" onClick={onClose} aria-label={t("tour.close")}>
            ✕
          </button>
        </div>
        <h3 className="tour__title">{current.title}</h3>
        <p className="tour__body">{current.body}</p>
        <div className="tour__hint mono">{t(`variant.${current.id}`)}</div>
        <div className="tour__progress" aria-hidden="true">
          <span style={{ width: `${((step + 1) / steps.length) * 100}%` }} />
        </div>
        <div className="tour__actions">
          <button type="button" className="btn btn--ghost btn--tiny tour__skip" onClick={onClose}>
            {t("tour.skip")}
          </button>
          <div className="tour__nav">
            <button type="button" className="btn btn--ghost btn--tiny" onClick={() => onStep(Math.max(0, step - 1))} disabled={step === 0}>
              ← {t("tour.prev")}
            </button>
            <button
              type="button"
              className="btn btn--solid btn--tiny"
              onClick={() => (last ? onClose() : onStep(step + 1))}
            >
              {last ? t("tour.done") : t("tour.next")} {last ? "✓" : "→"}
            </button>
          </div>
        </div>
      </div>
    </div>
  );
}
