import { useEffect, useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { parseHash, navigate } from "../lib/url";
import {
  findQuery,
  geneQueries,
  mutationOf,
  parseInput,
  queryHref,
  searchDestination,
  searchFormatHints,
  searchQueries,
} from "../lib/query";
import { resolveMutation, suggestAlts, type Suggestion } from "../lib/lookup";
import { enableLocalApi, isPublicHost, liveLookup, wantsLocalApi, type LiveLookup } from "../lib/api";
import { fmt } from "../lib/format";
import { Loading } from "../components/ui";
import { HeroTrace } from "../components/HeroTrace";
import { AtlasList } from "../atlas/AtlasList";
import { markTourSeen, tourSeen } from "../lib/tour";
import { groupQueries, withEmptyGenes } from "../atlas/group";

type LiveState =
  | { status: "idle" }
  | { status: "need" }
  | { status: "probing" }
  | { status: "off" }
  | { status: "hit" | "miss" | "unrecognized"; payload: LiveLookup };

export function SearchPage() {
  const { t, lang, index, queries, lookup, fullSet } = useApp();
  const initial = parseHash().params.get("q") ?? "";
  const [text, setText] = useState(initial);
  const [q, setQ] = useState(initial);
  const [sel, setSel] = useState(0);
  const [live, setLive] = useState<LiveState>({ status: "idle" });
  const [showTourInvite, setShowTourInvite] = useState(() => !tourSeen());

  useEffect(() => {
    setText(initial);
    setQ(initial);
    setSel(0);
  }, [initial]);

  const hits = useMemo(() => (q ? searchQueries(q, queries) : []), [q, queries]);
  const list = useMemo(() => (q ? hits.map((h) => h.query) : queries), [q, hits, queries]);
  const parsed = useMemo(() => parseInput(q), [q]);
  const sameGene = useMemo(
    () => (parsed.gene ? geneQueries(queries, parsed.gene) : []),
    [parsed.gene, queries],
  );
  /** Any missense the bundled sequence can place, including half-typed "TP53 R175". */
  const openable = useMemo<Suggestion[]>(() => {
    if (!lookup || !q) return [];
    if (parsed.gene && parsed.mut) {
      const r = resolveMutation(lookup, parsed.gene, parsed.mut);
      if (!r.ok) return [];
      const full = fullSet.has(`${r.gene.symbol} ${r.mutation}`);
      return full ? [] : [{ symbol: r.gene.symbol, mutation: r.mutation, pos: r.pos, wt: r.wt, alt: r.alt, full }];
    }
    const half = q.trim().match(/^([A-Z][A-Z0-9-]{1,9})[\s:]+(?:p\.)?([A-Z])?(\d{1,5})$/i);
    if (!half) return [];
    return suggestAlts(lookup, half[1], Number(half[3]), half[2]?.toUpperCase() ?? null, fullSet, 19);
  }, [lookup, q, parsed.gene, parsed.mut, fullSet]);
  const exactOpen = parsed.mut && openable.length === 1 ? openable[0] : null;
  const formatHints = useMemo(
    () => (parsed.gene && sameGene.length > 0 ? [] : searchFormatHints(queries, parsed.gene)),
    [queries, parsed.gene, sameGene.length],
  );
  const preview = list[Math.min(sel, Math.max(0, list.length - 1))] ?? null;
  const grouped = !q;
  const groups = useMemo(() => {
    const g = groupQueries(list);
    return q ? g : withEmptyGenes(g, index?.genes ?? []);
  }, [list, q, index?.genes]);

  useEffect(() => {
    setSel(0);
  }, [q]);

  useEffect(() => {
    if (!q || hits.length > 0 || openable.length > 0) {
      setLive({ status: "idle" });
      return;
    }
    if (isPublicHost() && !wantsLocalApi()) {
      setLive({ status: "need" });
      return;
    }
    let alive = true;
    setLive({ status: "probing" });
    liveLookup(q).then((r) => {
      if (!alive) return;
      if (!r.base || !r.payload) {
        setLive({ status: "off" });
        return;
      }
      const p = r.payload;
      if (p.gene && p.aa_ref && p.protein_pos != null && p.aa_alt) {
        const found = findQuery(queries, p.gene, `${p.aa_ref}${p.protein_pos}${p.aa_alt}`);
        if (found) {
          navigate(queryHref(found));
          return;
        }
      }
      if (p.status === "resolved" || p.status === "scored") setLive({ status: "hit", payload: p });
      else if (p.status === "not_in_demo" || p.missing) setLive({ status: "miss", payload: p });
      else setLive({ status: "unrecognized", payload: p });
    });
    return () => {
      alive = false;
    };
  }, [q, hits.length, openable.length, queries]);

  const submit = (e: React.FormEvent) => {
    e.preventDefault();
    if (exactOpen) {
      navigate(`/v/${exactOpen.symbol}/${exactOpen.mutation}`);
      return;
    }
    if (preview) {
      navigate(queryHref(preview));
      return;
    }
    if (parsed.gene && parsed.mut && index?.genes.includes(parsed.gene)) {
      navigate(`/v/${parsed.gene}/${parsed.mut}`);
      return;
    }
    const next = text.trim();
    const dest = searchDestination(next, queries, index?.genes ?? []);
    if (!dest.startsWith("/search")) {
      navigate(dest);
      return;
    }
    setQ(next);
    const p = new URLSearchParams();
    if (next) p.set("q", next);
    navigate(`/search${p.toString() ? `?${p}` : ""}`, { replace: true });
  };

  if (!index || !queries.length) return <div className="container page"><Loading /></div>;

  const mut = preview ? mutationOf(preview) : "";
  const pos = preview?.parsed.aa_pos ?? 1;

  return (
    <div className="desk desk--atlas">
      <aside className="desk__stage" aria-hidden={!preview}>
        {preview ? (
          <HeroTrace key={preview.gene} symbol={preview.gene} pos={pos} mutation={mut || preview.query} fill />
        ) : null}
      </aside>
      <div className="desk__report atlas-report">
        <h1 className="atlas-title display">{q ? `“${q}”` : t("search.browse")}</h1>
        <p className="atlas-sub muted">
          {q
            ? list.length || openable.length
              ? t("search.candidates")
              : t("search.noRecord")
            : t("search.atlasCount", { genes: String(index.genes.length), n: String(queries.length) })}
        </p>
        {!q && showTourInvite && (
          <p className="first-run">
            <span>{t("search.firstTime")}</span>
            <a className="btn btn--ghost btn--tiny" href="#/v/BRAF/V600E?tour=1">{t("search.firstTimeCta")}</a>
            <button
              type="button"
              className="btn btn--ghost btn--tiny"
              onClick={() => {
                markTourSeen();
                setShowTourInvite(false);
              }}
            >
              {t("search.firstTimeDismiss")}
            </button>
          </p>
        )}
        <form className="atlas-form" onSubmit={submit} role="search">
          <input
            id="landfall-search"
            value={text}
            onChange={(e) => {
              const v = e.target.value;
              setText(v);
              setQ(v);
            }}
            onKeyDown={(e) => {
              if (e.key === "ArrowDown") {
                e.preventDefault();
                setSel((s) => Math.min(list.length - 1, s + 1));
              } else if (e.key === "ArrowUp") {
                e.preventDefault();
                setSel((s) => Math.max(0, s - 1));
              }
            }}
            placeholder={t("home.searchPlaceholder")}
            aria-label={t("nav.search")}
            autoComplete="off"
            spellCheck={false}
            autoFocus={window.matchMedia("(hover: hover) and (pointer: fine)").matches}
          />
          <button type="submit" className="btn btn--solid">
            {t("home.searchAction")}
          </button>
        </form>

        {openable.length > 0 && (
          <section className="search-open" aria-label={t("search.openAny")}>
            <h2 className="search-open__title">{t("search.openAny")}</h2>
            <div className="alt-grid">
              {openable.map((o) => (
                <a key={o.mutation} className={o.full ? "alt-cell is-full" : "alt-cell"} href={`#/v/${o.symbol}/${o.mutation}`}>
                  <span className="alt-cell__mut mono">{o.symbol} {o.mutation}</span>
                  {o.full && <span className="alt-cell__flag">{t("derived.hasFull")}</span>}
                </a>
              ))}
            </div>
            <p className="muted">{t("search.openAnyNote")}</p>
          </section>
        )}

        {list.length > 0 && (
          <AtlasList groups={groups} flat={list} grouped={grouped} sel={sel} lang={lang} onHover={setSel} />
        )}

        {q && list.length === 0 && openable.length === 0 && (
          <div className="atlas-empty">
            <p>{t("search.supported")}</p>
            {live.status === "need" && (
              <p>
                <button
                  type="button"
                  className="btn btn--ghost"
                  onClick={async () => {
                    setLive({ status: "probing" });
                    await enableLocalApi();
                    const r = await liveLookup(q);
                    if (!r.base || !r.payload) {
                      setLive({ status: "off" });
                      return;
                    }
                    const p = r.payload;
                    if (p.status === "resolved" || p.status === "scored") setLive({ status: "hit", payload: p });
                    else if (p.status === "not_in_demo" || p.missing) setLive({ status: "miss", payload: p });
                    else setLive({ status: "unrecognized", payload: p });
                  }}
                >
                  {t("live.connect")}
                </button>
              </p>
            )}
            {live.status === "off" && <p className="muted tiny">{t("search.liveOff")}</p>}
            {live.status === "hit" && (
              <div className="live-card">
                <p>{t("live.hit")}</p>
                <p className="mono tiny">
                  {t("live.score")} · {live.payload.gene ?? "—"}{" "}
                  {live.payload.aa_ref}
                  {live.payload.protein_pos}
                  {live.payload.aa_alt}
                  {" · L1 "}
                  {live.payload.l1?.missing || live.payload.l1?.p == null ? "—" : fmt(live.payload.l1.p, 3)}
                  {" · L2 "}
                  {live.payload.l2?.missing || live.payload.l2?.p == null ? "—" : fmt(live.payload.l2.p, 3)}
                </p>
              </div>
            )}
            {live.status === "miss" && (
              <p className="mono tiny">{t("search.liveMiss", { gene: live.payload.gene ?? "—", q: live.payload.query ?? q })}</p>
            )}
            {sameGene.length > 0 && (
              <div className="atlas-genes">
                <p className="muted tiny">{t("search.sameGene")}</p>
                {sameGene.map((sq) => (
                  <a key={sq.query} href={queryHref(sq)}>
                    {sq.gene} {mutationOf(sq)}
                  </a>
                ))}
              </div>
            )}
            {formatHints.length > 0 && sameGene.length === 0 && (
              <div className="atlas-genes">
                {formatHints.map((x) => (
                  <button
                    key={x}
                    type="button"
                    onClick={() => {
                      setText(x);
                      setQ(x);
                      navigate(`/search?q=${encodeURIComponent(x)}`, { replace: true });
                    }}
                  >
                    {x}
                  </button>
                ))}
              </div>
            )}
            {sameGene[0] ? (
              <a className="btn btn--solid" href={queryHref(sameGene[0])}>
                {t("search.openRecord", { gene: sameGene[0].gene, mut: mutationOf(sameGene[0]) })}
              </a>
            ) : parsed.gene && index.genes.includes(parsed.gene) ? (
              <a className="btn btn--solid" href={`#/gene/${parsed.gene}`}>
                {t("search.openGene", { gene: parsed.gene })}
              </a>
            ) : (
              <a className="btn btn--ghost" href="#/">
                {t("search.emptyHome")}
              </a>
            )}
          </div>
        )}

        {!grouped && (
          <div className="atlas-genes">
            {index.genes.map((g) => (
              <a key={g} href={`#/gene/${g}`}>
                {g}
              </a>
            ))}
          </div>
        )}
      </div>
    </div>
  );
}
