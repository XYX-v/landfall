import { copy, LANDING_ENTRIES } from "../i18n";
import { useWorkspace } from "../store/workspace";

export function LandingStage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const pinQuery = useWorkspace((s) => s.pinQuery);
  return (
    <div className="landing-stage" data-testid="landing-stage">
      <p className="landing-lead">{t.landingLead}</p>
      <p className="landing-hint">{t.emptyStageHint}</p>
      <div className="landing-orbs">
        {LANDING_ENTRIES.map((entry) => (
          <button key={entry} className="landing-orb" type="button" onClick={() => pinQuery(entry)}>
            <span className="landing-dot" aria-hidden="true" />
            {entry}
          </button>
        ))}
      </div>
    </div>
  );
}
