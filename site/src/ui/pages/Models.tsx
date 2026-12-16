import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Models() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-models">
      <h1 className="display display-page">{t.navModels}</h1>
      <p className="lede">{t.modelsLead}</p>
      <p className="missing">{t.placeholderFill} · L1 l1-evo-0.1 · L2 l2-evo-0.3 · L3 volume rule</p>
    </div>
  );
}
