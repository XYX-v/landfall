import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Process() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-process">
      <h1 className="display display-page">{t.navProcess}</h1>
      <p className="lede">{t.processLead}</p>
      <p className="missing">{t.placeholderFill}</p>
    </div>
  );
}
