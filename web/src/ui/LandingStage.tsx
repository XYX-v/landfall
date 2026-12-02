import { copy, LANDING_ENTRIES } from "../i18n";
import { useWorkspace } from "../store/workspace";

export function LandingStage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const pinQuery = useWorkspace((s) => s.pinQuery);
  return (
    <div className="landing-stage" data-testid="landing-stage">
      <div className="landing-copy">
        <p className="landing-kicker">{t.tagline}</p>
        <p className="landing-lead">{t.landingLead}</p>
        <p className="landing-hint">{t.emptyStageHint}</p>
      </div>
      <div className="landing-orbs">
        {LANDING_ENTRIES.map((entry, i) => {
          const [gene, mut] = entry.split(" ");
          return (
            <button
              key={entry}
              className="landing-orb"
              type="button"
              aria-label={entry}
              title={entry}
              style={{ ["--orb-delay" as string]: `${i * 160}ms` }}
              onClick={() => pinQuery(entry)}
            >
              <span className="landing-ring" aria-hidden="true" />
              <span className="landing-dot" aria-hidden="true" />
              <span className="landing-gene">{gene}</span>
              <span className="landing-mut">{mut}</span>
            </button>
          );
        })}
      </div>
    </div>
  );
}
