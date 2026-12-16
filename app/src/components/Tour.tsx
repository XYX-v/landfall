import { useEffect } from "react";
import { useApp } from "../lib/store";
import type { TourStepDef } from "../lib/tour";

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

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key !== "Escape") return;
      e.preventDefault();
      onClose();
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onClose]);

  if (!current) return null;
  return (
    <div className="tour" role="dialog" aria-modal="true" aria-live="polite" aria-label={t("variant.tour")}>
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
        <div className="tour__hint mono">{t("tour.hint", { section: t(`variant.${current.id}`) })}</div>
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
