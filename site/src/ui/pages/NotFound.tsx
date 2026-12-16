import { Link } from "react-router-dom";
import { copy } from "../../i18n";
import { useSession } from "../../store/session";

export function NotFound() {
  const lang = useSession((s) => s.lang);
  const t = copy(lang);
  return (
    <div className="page skeleton-page" data-testid="page-404">
      <h1 className="display display-page">404</h1>
      <p className="lede">{t.notFound}</p>
      <Link className="cta" to="/">
        {t.backHome}
      </Link>
    </div>
  );
}
