import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function About() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-about">
      <h1 className="display display-page">{t.navAbout}</h1>
      <p className="lede">{t.aboutLead}</p>
      <dl className="spec">
        <div>
          <dt>{t.assembly}</dt>
          <dd>{demo?.index.assembly ?? t.unwritten}</dd>
        </div>
        <div>
          <dt>{t.dataVersion}</dt>
          <dd>{demo?.index.built_at ?? t.unwritten}</dd>
        </div>
      </dl>
      <p>{t.statusDisclaimer}</p>
      <p className="missing">{t.placeholderFill}</p>
    </div>
  );
}
