import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Process() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-process">
      <div className="page-head">
        <h1>{t.navProcess}</h1>
        <p>{t.processLead}</p>
      </div>
      <div className="w2">{t.placeholderFill}</div>
    </div>
  );
}
