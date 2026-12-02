import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function About() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-about">
      <div className="page-head">
        <h1>{t.navAbout}</h1>
        <p>{t.aboutLead}</p>
      </div>
      <p>
        {t.assembly}: {demo?.index.assembly ?? t.unwritten}
      </p>
      <p>
        {t.dataVersion}: {demo?.index.built_at ?? t.unwritten}
      </p>
      <p>{t.statusDisclaimer}</p>
      <div className="w2">{t.placeholderFill}</div>
    </div>
  );
}
