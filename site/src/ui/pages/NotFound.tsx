import { Link } from "react-router-dom";
import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function NotFound() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page" data-testid="page-404">
      <div className="page-head">
        <h1>404</h1>
        <p>{t.notFound}</p>
      </div>
      <Link className="cta" to="/">
        {t.backHome}
      </Link>
    </div>
  );
}
