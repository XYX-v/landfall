import { useMemo, useState } from "react";
import { Link, useNavigate, useSearchParams } from "react-router-dom";
import { copy } from "../../i18n";
import { findQuery } from "../../lib/select";
import { parseOmnibox, reportPath } from "../../lib/parseQuery";
import { useSession } from "../../store/session";

const SPECIMENS = [
  { query: "BRAF V600E", zh: "激酶激活环上的经典落点，演示切片已解析。", en: "Classic kinase activation-loop landing. Resolved in the demo slice." },
  { query: "EGFR T790M", zh: "门卫残基。看异构体一切，密码子就换位置。", en: "Gatekeeper residue. Switch isoform and the codon moves." },
  { query: "ABL1 T315I", zh: "另一枚门卫。对照口袋距离，不编造姿势。", en: "Another gatekeeper. Compare pocket distance; no invented pose." },
];

export function Explore() {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const status = useSession((s) => s.demoStatus);
  const t = copy(lang);
  const nav = useNavigate();
  const [params] = useSearchParams();
  const [text, setText] = useState(params.get("q") ?? "");
  const queries = demo?.queries ?? [];

  const parsed = useMemo(() => parseOmnibox(text, queries), [text, queries]);

  function go(query: string) {
    nav(reportPath(query));
  }

  function onSubmit(e: React.FormEvent) {
    e.preventDefault();
    if (parsed.kind === "exact") go(parsed.hit.query);
  }

  return (
    <div className="page explore" data-testid="page-explore">
      <h1>{t.exploreLead}</h1>
      <form className="omnibox-wrap" onSubmit={onSubmit}>
        <input
          className="omnibox"
          data-testid="omnibox"
          value={text}
          onChange={(e) => setText(e.target.value)}
          placeholder={t.omnibox}
          aria-label={t.omnibox}
          autoComplete="off"
        />
        {parsed.kind === "candidates" && (
          <div className="candidates" role="listbox" data-testid="omnibox-candidates">
            {parsed.hits.map((hit) => (
              <button key={hit.query} type="button" onClick={() => go(hit.query)}>
                {hit.query}
                <span style={{ color: "var(--faint)", marginLeft: 8 }}>{hit.gene}</span>
              </button>
            ))}
          </div>
        )}
        <p className="parse-msg" data-testid="omnibox-msg">
          {parsed.kind === "none" && t.noMatch}
          {parsed.kind === "candidates" && t.ambiguous}
          {parsed.kind === "exact" && `${parsed.hit.query} · ${parsed.hit.status === "resolved" ? t.resolved : t.unresolved}`}
          {parsed.kind === "empty" && t.omniboxHint}
        </p>
      </form>

      {status === "loading" && (
        <div data-testid="explore-loading">
          <div className="skel" />
          <div className="skel" />
        </div>
      )}
      {status === "error" && <p className="err">{t.loadError}</p>}

      <div className="specimen-scale" data-testid="specimen-scale">
        {SPECIMENS.map((s) => {
          const q = findQuery(queries, s.query);
          const st = q?.status === "resolved" ? t.resolved : q ? t.unresolved : t.unwritten;
          return (
            <Link
              key={s.query}
              to={reportPath(s.query)}
              className="specimen"
              data-testid={`specimen-${s.query.replace(/\s+/g, "-")}`}
              data-status={q?.status ?? "missing"}
            >
              <div className="st">{st}</div>
              <div className="hgvs">{s.query}</div>
              <div className="said">{lang === "zh" ? s.zh : s.en}</div>
            </Link>
          );
        })}
      </div>

      <p className="panel-note">{t.panelNote}</p>
      <div className="gene-index" data-testid="gene-panel">
        {(demo?.index.genes ?? []).map((g) => (
          <Link key={g} to={`/explore?q=${encodeURIComponent(g)}`}>
            {g}
          </Link>
        ))}
      </div>
    </div>
  );
}
