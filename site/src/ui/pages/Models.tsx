import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function Models() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-models">
      <div className="page-head">
        <h1>{t.navModels}</h1>
        <p>{t.modelsLead}</p>
      </div>
      <div className="w2">{t.placeholderFill} · L1 l1-evo-0.1 · L2 l2-evo-0.3 · L3 volume rule</div>
    </div>
  );
}
