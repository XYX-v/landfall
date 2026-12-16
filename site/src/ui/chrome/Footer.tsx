import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Footer() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const reduced = useSession((s) => s.reducedMotion);
  const setReducedMotion = useSession((s) => s.setReducedMotion);
  const t = copy(lang);
  const index = demo?.index;
  return (
    <footer className="footer" data-testid="site-footer">
      <p className="footer-legal">
        <strong>{t.statusDisclaimer}</strong>
      </p>
      <p className="footer-meta">
        <span>
          {t.assembly} {index?.assembly ?? t.unwritten}
        </span>
        <span>
          {t.dataVersion} {index?.built_at ?? t.unwritten}
        </span>
        <span>
          {t.license}: MIT · ChEMBL CC BY-SA · AlphaFold / AM CC BY 4.0 · IBM Plex OFL 1.1
        </span>
        <button
          type="button"
          className="ghost"
          aria-pressed={reduced}
          onClick={() => setReducedMotion(!reduced)}
          data-testid="reduce-motion"
        >
          {t.reduceMotion}
        </button>
      </p>
    </footer>
  );
}
