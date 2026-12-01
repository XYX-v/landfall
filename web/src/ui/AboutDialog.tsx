import { copy } from "../i18n";
import { useWorkspace } from "../store/workspace";

export function AboutDialog() {
  const open = useWorkspace((s) => s.aboutOpen);
  const setOpen = useWorkspace((s) => s.setAboutOpen);
  const t = copy[useWorkspace((s) => s.lang)];
  if (!open) return null;
  return (
    <div className="scrim" onClick={() => setOpen(false)} role="presentation" style={{ zIndex: 50 }}>
      <div className="about" role="dialog" aria-labelledby="about-title" onClick={(e) => e.stopPropagation()}>
        <h2 id="about-title">{t.aboutTitle}</h2>
        <p>{t.aboutBody}</p>
        <p>{t.aboutLicense}</p>
        <p>{t.statusDisclaimer}</p>
        <button className="menu-btn" type="button" onClick={() => setOpen(false)}>
          {t.close}
        </button>
      </div>
    </div>
  );
}
