import { useEffect, useState } from "react";
import { copy } from "../i18n";
import { useWorkspace } from "../store/workspace";
import { Tip } from "./Tip";

export const ONBOARD_KEY = "landfall.onboarded";

export function readOnboarded() {
  try {
    return localStorage.getItem(ONBOARD_KEY) === "1";
  } catch {
    return true;
  }
}

export function writeOnboarded() {
  try {
    localStorage.setItem(ONBOARD_KEY, "1");
  } catch {
    /* ignore quota */
  }
}

export function Onboarding() {
  const t = copy[useWorkspace((s) => s.lang)];
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const open = useWorkspace((s) => s.guideOpen);
  const setOpen = useWorkspace((s) => s.setGuideOpen);
  const [step, setStep] = useState(0);
  const steps = [t.onboard1, t.onboard2, t.onboard3, t.onboard4];
  const glossary = [
    { k: t.isoforms, v: t.glossIsoform },
    { k: "MANE", v: t.glossMane },
    { k: t.plddt, v: t.glossPlddt },
    { k: t.secPockets, v: t.glossPocket },
    { k: "pChEMBL", v: t.glossPchembl },
    { k: t.metricAuroc, v: t.glossAuroc },
    { k: t.failedGates, v: t.glossFrozen },
  ];

  useEffect(() => {
    if (open) setStep(0);
  }, [open]);

  if (!open) return null;

  const finish = () => {
    writeOnboarded();
    setOpen(false);
  };

  return (
    <div className="onboard-scrim" onClick={finish} role="presentation">
      <div
        className="onboard"
        data-testid="onboarding"
        role="dialog"
        aria-labelledby="onboard-title"
        onClick={(e) => e.stopPropagation()}
      >
        <p className="onboard-kicker">
          {step + 1} / 4
          {activeQuery ? ` · ${activeQuery}` : ""}
        </p>
        <div className="onboard-dots" aria-hidden="true">
          {steps.map((_, i) => (
            <span key={i} className={i === step ? "on" : i < step ? "done" : ""} />
          ))}
        </div>
        <h2 id="onboard-title">{t.onboardTitle}</h2>
        <p>{steps[step]}</p>
        <div className="glossary" data-testid="glossary">
          <h3>{t.glossaryTitle}</h3>
          <dl>
            {glossary.map((row) => (
              <div key={row.k}>
                <dt>
                  <Tip text={row.v}>
                    <span>{row.k}</span>
                  </Tip>
                </dt>
                <dd>{row.v}</dd>
              </div>
            ))}
          </dl>
        </div>
        <div className="onboard-actions">
          <button className="icon-btn" type="button" data-testid="onboard-skip" onClick={finish}>
            {t.skip}
          </button>
          {step < 3 ? (
            <button
              className="primary-btn"
              type="button"
              data-testid="onboard-next"
              onClick={() => setStep((n) => n + 1)}
            >
              {t.next}
            </button>
          ) : (
            <button className="primary-btn" type="button" data-testid="onboard-done" onClick={finish}>
              {t.close}
            </button>
          )}
        </div>
      </div>
    </div>
  );
}
