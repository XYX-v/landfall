import { useState } from "react";
import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Guide() {
  const open = useSession((s) => s.guideOpen);
  const setOpen = useSession((s) => s.setGuideOpen);
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  const [step, setStep] = useState(0);
  const lines = [t.guide1, t.guide2, t.guide3, t.guide4];
  if (!open) return null;
  return (
    <>
      <div className="backdrop" onClick={() => setOpen(false)} />
      <div className="guide" role="dialog" data-testid="guide">
        <h2>{t.guideTitle}</h2>
        <p>{lines[step]}</p>
        <div className="report-actions">
          <button type="button" className="ghost" onClick={() => setOpen(false)}>
            {t.skip}
          </button>
          {step < 3 ? (
            <button type="button" className="cta" onClick={() => setStep(step + 1)}>
              {t.next}
            </button>
          ) : (
            <button type="button" className="cta" onClick={() => setOpen(false)}>
              {t.close}
            </button>
          )}
        </div>
      </div>
    </>
  );
}
