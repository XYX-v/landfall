import { useLayoutEffect, useRef, useState } from "react";
import { createPortal } from "react-dom";
import { useApp } from "../lib/store";
import { TOUR_MOBILE, TOUR_PAD, placeTourCard, type TourSide, type TourStepDef } from "../lib/tour";

function navHeight(): number {
  const raw = getComputedStyle(document.documentElement).getPropertyValue("--nav-h");
  const n = Number.parseFloat(raw);
  return Number.isFinite(n) && n > 0 ? n : 60;
}

function queryTourAnchor(sel: string): Element | null {
  const nodes = document.querySelectorAll(sel);
  for (const el of nodes) {
    const r = el.getBoundingClientRect();
    const style = getComputedStyle(el);
    if (style.display === "none" || style.visibility === "hidden") continue;
    if (r.width > 2 && r.height > 2) return el;
  }
  return nodes[0] ?? null;
}

function revealTarget(el: Element, cardH: number, mobile: boolean) {
  const scroller = el.closest(".desk__scroll") as HTMLElement | null;
  if (!scroller || getComputedStyle(scroller).overflowY === "visible") {
    const top = el.getBoundingClientRect().top - navHeight() - 96;
    if (Math.abs(top) > 1) window.scrollBy({ top, behavior: "instant" });
    return;
  }
  const s = scroller.getBoundingClientRect();
  const t = el.getBoundingClientRect();
  const topPad = 20;
  let delta = t.top - (s.top + topPad);
  if (mobile) {
    const limit = window.innerHeight - cardH - 28;
    if (t.bottom - delta > limit) delta = t.bottom - limit;
  } else if (t.height < s.height * 0.62) {
    const need = t.bottom + 12 + Math.min(cardH, 240) - s.bottom;
    if (need > 0) delta += need;
  }
  if (Math.abs(delta) > 1) scroller.scrollTop += delta;
}

function caretOffset(
  side: TourSide,
  target: DOMRect,
  pos: { top: number; left: number },
  cardW: number,
  cardH: number,
): number {
  if (side === "left" || side === "right") {
    return Math.min(Math.max(16, target.top + target.height / 2 - pos.top), Math.max(16, cardH - 16));
  }
  return Math.min(Math.max(16, target.left + target.width / 2 - pos.left), Math.max(16, cardW - 16));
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
  const [pos, setPos] = useState({ top: 72, left: 16, side: "bottom" as TourSide, caret: 28 });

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
    let cancelled = false;
    let tries = 0;
    let frame = 0;

    const scroller = document.querySelector(".desk__scroll");
    if (scroller instanceof HTMLElement) scroller.scrollTop = 0;

    const measure = (target: Element) => {
      const card = cardRef.current;
      const cardW = card?.offsetWidth ?? 360;
      const cardH = card?.offsetHeight ?? 220;
      const rect = target.getBoundingClientRect();
      const placed = placeTourCard(
        rect.height > 0 ? { top: rect.top, left: rect.left, width: rect.width, height: rect.height } : null,
        { width: cardW, height: cardH },
        { width: window.innerWidth, height: window.innerHeight, nav: navHeight() },
      );
      const caret = rect.height > 0 ? caretOffset(placed.side, rect, placed, cardW, cardH) : 28;
      setPos({ ...placed, caret });
    };

    const apply = () => {
      if (cancelled) return;
      document.querySelectorAll(".is-tour-target").forEach((el) => el.classList.remove("is-tour-target"));
      const target = queryTourAnchor(current.anchor);
      if (!target) {
        if (tries < 90) {
          tries += 1;
          frame = window.requestAnimationFrame(apply);
        }
        return;
      }
      target.classList.add("is-tour-target");
      const cardH = cardRef.current?.offsetHeight ?? 220;
      revealTarget(target, cardH, window.innerWidth < TOUR_MOBILE);
      measure(target);
    };

    apply();
    frame = window.requestAnimationFrame(() => {
      apply();
      frame = window.requestAnimationFrame(apply);
    });
    const onScrollOrResize = () => {
      const target = queryTourAnchor(current.anchor);
      if (target) measure(target);
    };
    scroller?.addEventListener("scroll", onScrollOrResize, { passive: true });
    window.addEventListener("resize", onScrollOrResize);
    window.addEventListener("scroll", onScrollOrResize, { passive: true });
    const stage = document.querySelector(".desk__stage");
    const mo = new MutationObserver(() => apply());
    if (stage) mo.observe(stage, { childList: true });
    return () => {
      cancelled = true;
      mo.disconnect();
      window.cancelAnimationFrame(frame);
      scroller?.removeEventListener("scroll", onScrollOrResize);
      window.removeEventListener("resize", onScrollOrResize);
      window.removeEventListener("scroll", onScrollOrResize);
      document.querySelectorAll(".is-tour-target").forEach((el) => el.classList.remove("is-tour-target"));
    };
  }, [current]);

  if (!current) return null;
  return createPortal(
    <div
      ref={cardRef}
      className="tour"
      data-side={pos.side}
      role="dialog"
      aria-modal="true"
      aria-live="polite"
      aria-label={t("variant.tour")}
      style={{
        top: pos.top,
        left: pos.left,
        ["--caret" as string]: `${pos.caret}px`,
        ["--tour-pad" as string]: `${TOUR_PAD}px`,
      }}
    >
      <span className="tour__caret" aria-hidden="true" />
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
    </div>,
    document.body,
  );
}
