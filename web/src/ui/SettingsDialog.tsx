import { copy } from "../i18n";
import { useWorkspace } from "../store/workspace";

export function SettingsDialog() {
  const open = useWorkspace((s) => s.settingsOpen);
  const setOpen = useWorkspace((s) => s.setSettingsOpen);
  const t = copy[useWorkspace((s) => s.lang)];
  const reduced = useWorkspace((s) => s.reducedMotion);
  const setReduced = useWorkspace((s) => s.setReducedMotion);
  if (!open) return null;
  return (
    <div className="scrim" onClick={() => setOpen(false)} role="presentation" style={{ zIndex: 50 }}>
      <div
        className="about"
        role="dialog"
        aria-labelledby="settings-title"
        data-testid="settings-dialog"
        onClick={(e) => e.stopPropagation()}
      >
        <h2 id="settings-title">{t.settings}</h2>
        <label className="settings-row">
          <input
            type="checkbox"
            data-testid="settings-reduced-motion"
            checked={reduced}
            onChange={(e) => setReduced(e.target.checked)}
          />
          <span>
            {t.reduceMotion}
            <small>{t.reduceMotionHint}</small>
          </span>
        </label>
        <button className="menu-btn" type="button" onClick={() => setOpen(false)}>
          {t.close}
        </button>
      </div>
    </div>
  );
}
