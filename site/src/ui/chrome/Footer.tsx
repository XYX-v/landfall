import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Footer() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const t = copy(lang);
  const index = demo?.index;
  return (
    <footer className="footer" data-testid="site-footer">
      <span>
        <strong>{t.statusDisclaimer}</strong>
      </span>
      <span>
        {t.assembly} {index?.assembly ?? t.unwritten}
      </span>
      <span>
        {t.dataVersion} {index?.built_at ?? t.unwritten}
      </span>
      <span>
        {t.license}: MIT · ChEMBL CC BY-SA · AM CC BY 4.0 · IBM Plex OFL 1.1
      </span>
    </footer>
  );
}
