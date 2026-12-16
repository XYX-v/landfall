import { useEffect, useState } from "react";
import { Link, useNavigate, useSearchParams } from "react-router-dom";
import { copy } from "../../i18n";
import { demoUrl } from "../../lib/assets";
import { findQuery } from "../../lib/select";
import { reportPath } from "../../lib/parseQuery";
import { HERO_PROTEINS, PANEL_CANDIDATE_PATHS } from "../../lib/structures";
import { useSession } from "../../store/session";
import { Omnibox } from "../chrome/Omnibox";

export function Explore() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const status = useSession((s) => s.demoStatus);
  const t = copy(lang);
  const nav = useNavigate();
  const [params] = useSearchParams();
  const [text, setText] = useState(params.get("q") ?? "");
  const [panel, setPanel] = useState<"unknown" | "missing" | "ok">("unknown");
  const queries = demo?.queries ?? [];

  useEffect(() => {
    let cancelled = false;
    (async () => {
      for (const path of PANEL_CANDIDATE_PATHS) {
        try {
          const res = await fetch(demoUrl(path));
          if (res.ok) {
            if (!cancelled) setPanel("ok");
            return;
          }
        } catch {
          /* missing */
        }
      }
      if (!cancelled) setPanel("missing");
    })();
    return () => {
      cancelled = true;
    };
  }, []);

  return (
    <div className="page explore" data-testid="page-explore">
      <h1 className="display display-page">{t.exploreLead}</h1>
      <Omnibox value={text} onChange={setText} onPick={(q) => nav(reportPath(q))} size="page" autoFocus />

      {status === "loading" && (
        <div data-testid="explore-loading">
          <div className="skel" />
        </div>
      )}
      {status === "error" && <p className="err">{t.loadError}</p>}

      <h2 className="subhead">{t.examplesTitle}</h2>
      <div className="examples" data-testid="specimen-scale">
        {HERO_PROTEINS.map((s) => {
          const q = findQuery(queries, s.query);
          const st = q?.status === "resolved" ? t.resolved : q ? t.unresolved : t.unwritten;
          return (
            <Link
              key={s.query}
              to={reportPath(s.query)}
              className="example-row"
              data-testid={`specimen-${s.query.replace(/\s+/g, "-")}`}
              data-status={q?.status ?? "missing"}
            >
              <span className="hgvs">{s.query}</span>
              <span className="st">{st}</span>
            </Link>
          );
        })}
      </div>

      <section className="panel-block" data-testid="gene-panel">
        <h2 className="subhead">{t.panelTitle}</h2>
        {panel !== "ok" && (
          <p className="missing" data-testid="panel-missing">
            {t.panelMissing}
          </p>
        )}
        <p className="lede">{t.panelNote}</p>
        <div className="gene-index">
          {(demo?.index.genes ?? []).map((g) => (
            <Link key={g} to={`/explore?q=${encodeURIComponent(g)}`}>
              {g}
            </Link>
          ))}
        </div>
      </section>
    </div>
  );
}
