import { useEffect, useMemo, useRef, useState } from "react";
import { navigate } from "../lib/url";
import { useApp } from "../lib/store";
import { parseInput, queryHref, searchDestination, searchQueries } from "../lib/query";
import { asset } from "../lib/url";
import { cx } from "./ui";
import type { QueryRecord } from "../lib/types";

type Item = {
  id: string;
  group: string;
  title: string;
  sub?: string;
  run: () => void;
};

export function CommandPalette() {
  const { paletteOpen, setPaletteOpen, t, queries, index, toggleTheme, toggleLang, showToast, installAvailable, install, installed } = useApp();
  const [text, setText] = useState("");
  const [sel, setSel] = useState(0);
  const inputRef = useRef<HTMLInputElement>(null);
  const listRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    if (paletteOpen) {
      setText("");
      setSel(0);
      window.setTimeout(() => inputRef.current?.focus(), 20);
    }
  }, [paletteOpen]);

  const pages = useMemo(
    () => [
      { path: "/", label: t("nav.home") },
      { path: "/search", label: t("search.browse") },
      { path: "/models", label: t("nav.models") },
      { path: "/research", label: t("nav.research") },
      { path: "/data", label: t("nav.data") },
      { path: "/about", label: t("nav.about") },
      { path: "/guide", label: t("nav.guide") },
      { path: "/lock", label: t("lock.title") },
      { path: "/pair", label: t("pair.title") },
      { path: "/disagree", label: t("disagree.title") },
    ],
    [t],
  );

  const items = useMemo<Item[]>(() => {
    const q = text.trim();
    const out: Item[] = [];
    if (q) {
      const dest = searchDestination(q, queries, index?.genes ?? []);
      const parsed = parseInput(q);
      if (dest.startsWith("/gene/") && parsed.gene) {
        out.push({
          id: `g-${parsed.gene}`,
          group: t("palette.genes"),
          title: parsed.gene,
          sub: t("search.genePage"),
          run: () => {
            setPaletteOpen(false);
            navigate(dest);
          },
        });
      }
      const hits = searchQueries(q, queries).slice(0, 8);
      for (const h of hits) {
        out.push({
          id: `q-${h.query.query}`,
          group: t("palette.variants"),
          title: `${h.query.gene} ${h.query.query.replace(`${h.query.gene} `, "")}`,
          sub: h.query.coord_lock?.genome ?? "",
          run: () => {
            setPaletteOpen(false);
            navigate(queryHref(h.query));
          },
        });
      }
      if (hits.length === 0 && parsed.rsid) {
        out.push({
          id: `rs-${parsed.rsid}`,
          group: t("palette.variants"),
          title: parsed.rsid,
          sub: t("search.rsidNone"),
          run: () => {
            setPaletteOpen(false);
            navigate(`/search?q=${encodeURIComponent(q)}`);
          },
        });
      }
    }
    for (const p of pages) {
      if (q && !p.label.toLowerCase().includes(q.toLowerCase()) && !p.path.includes(q.toLowerCase())) continue;
      out.push({
        id: `p-${p.path}`,
        group: t("palette.pages"),
        title: p.label,
        sub: undefined,
        run: () => {
          setPaletteOpen(false);
          navigate(p.path);
        },
      });
    }
    const extras = [
      {
        id: "x-compare",
        keys: ["对照", "compare", "并排", "gold"],
        title: t("compare.goldPair"),
        sub: "BRAF V600E vs EGFR T790M",
        path: "/compare?left=BRAF:V600E&right=EGFR:T790M",
      },
      {
        id: "x-lock",
        keys: ["编号", "坐标", "lock", "numbering", "auth", "label"],
        title: t("lock.title"),
        sub: "BRAF V600E",
        path: "/lock/BRAF/V600E",
      },
      {
        id: "x-pair",
        keys: ["化合物", "pair", "chembl", "配对", "pchembl"],
        title: t("pair.title"),
        sub: "BRAF V600E · CHEMBL2348989",
        path: "/pair/BRAF/V600E/CHEMBL2348989",
      },
      {
        id: "x-disagree",
        keys: ["缺", "disagree", "gnn", "矩阵", "missing", "scatter"],
        title: t("disagree.title"),
        sub: t("disagree.headline"),
        path: "/disagree",
      },
      {
        id: "x-panel",
        keys: ["250", "panel", "面板"],
        title: t("data.panel"),
        sub: t("data.panelSub"),
        path: "/data?view=panel",
      },
      {
        id: "x-install",
        keys: ["安装", "install", "pwa", "桌面"],
        title: installed ? t("install.done") : t("palette.install"),
        sub: installAvailable ? t("install.body") : t("install.howShort"),
        path: "/about?view=install",
      },
    ];
    for (const x of extras) {
      if (q && !x.keys.some((k) => k.includes(q.toLowerCase()) || q.toLowerCase().includes(k.toLowerCase())) && !x.title.toLowerCase().includes(q.toLowerCase())) continue;
      out.push({
        id: x.id,
        group: t("palette.continue"),
        title: x.title,
        sub: x.sub,
        run: () => {
          setPaletteOpen(false);
          if (x.id === "x-install" && installAvailable && !installed) install();
          else navigate(x.path);
        },
      });
    }
    if (!q) {
      out.push({
        id: "a-theme",
        group: t("palette.actions"),
        title: t("palette.toggleTheme"),
        sub: "T",
        run: () => {
          toggleTheme();
          setPaletteOpen(false);
        },
      });
      out.push({
        id: "a-lang",
        group: t("palette.actions"),
        title: t("palette.toggleLang"),
        sub: "L",
        run: () => {
          toggleLang();
          setPaletteOpen(false);
        },
      });
      out.push({
        id: "a-link",
        group: t("palette.actions"),
        title: t("palette.copyLink"),
        sub: "⌘C",
        run: async () => {
          await navigator.clipboard.writeText(window.location.href);
          showToast(t("action.copied"));
          setPaletteOpen(false);
        },
      });
    }
    return out;
  }, [text, queries, index, pages, t, toggleTheme, toggleLang, showToast, installAvailable, install, installed, setPaletteOpen]);

  useEffect(() => {
    setSel(0);
  }, [text]);

  useEffect(() => {
    const el = listRef.current?.querySelector<HTMLElement>(`[data-idx="${sel}"]`);
    el?.scrollIntoView({ block: "nearest" });
  }, [sel]);

  if (!paletteOpen) return null;

  const onKeyDown = (e: React.KeyboardEvent) => {
    if (e.key === "ArrowDown") {
      e.preventDefault();
      setSel((i) => (items.length ? (i + 1) % items.length : 0));
    } else if (e.key === "ArrowUp") {
      e.preventDefault();
      setSel((i) => (items.length ? (i - 1 + items.length) % items.length : 0));
    } else if (e.key === "Enter") {
      e.preventDefault();
      items[sel]?.run();
    } else if (e.key === "Escape") {
      setPaletteOpen(false);
    }
  };

  let lastGroup = "";
  return (
    <div className="palette-backdrop" onMouseDown={() => setPaletteOpen(false)}>
      <div className="palette" role="dialog" aria-modal="true" aria-label={t("palette.title")} onMouseDown={(e) => e.stopPropagation()}>
        <div className="palette__input-row">
          <span className="palette__icon" aria-hidden="true">⌕</span>
          <input
            ref={inputRef}
            value={text}
            onChange={(e) => setText(e.target.value)}
            onKeyDown={onKeyDown}
            placeholder={t("palette.placeholder")}
            aria-label={t("palette.placeholder")}
          />
          <kbd>Esc</kbd>
        </div>
        <div className="palette__list" ref={listRef}>
          {items.length === 0 && <div className="palette__empty">{t("palette.none")}</div>}
          {items.map((it, idx) => {
            const header = it.group !== lastGroup ? it.group : null;
            lastGroup = it.group;
            return (
              <div key={it.id}>
                {header && <div className="palette__group">{header}</div>}
                <button
                  type="button"
                  data-idx={idx}
                  className={cx("palette__item", idx === sel && "is-sel")}
                  onMouseEnter={() => setSel(idx)}
                  onClick={it.run}
                >
                  <span className="palette__title">{it.title}</span>
                  {it.sub && <span className="palette__sub mono">{it.sub}</span>}
                </button>
              </div>
            );
          })}
        </div>
        <div className="palette__foot mono">{t("palette.hint")}</div>
      </div>
    </div>
  );
}

export function SourceDrawer() {
  const { source, closeSource, t } = useApp();
  const [body, setBody] = useState<string | null>(null);
  const [loadError, setLoadError] = useState<string | null>(null);
  const href = source
    ? source.kind === "results" || source.kind === "docs"
      ? asset(`reference/${source.path}`)
      : asset(source.path)
    : "";

  useEffect(() => {
    if (!source || !href) {
      setBody(null);
      setLoadError(null);
      return;
    }
    let cancelled = false;
    setBody(null);
    setLoadError(null);
    fetch(href)
      .then((r) => {
        if (!r.ok) throw new Error(`${r.status}`);
        return r.arrayBuffer();
      })
      .then((buf) => {
        if (cancelled) return;
        setBody(new TextDecoder("utf-8").decode(buf));
      })
      .catch((e) => {
        if (!cancelled) setLoadError(String(e));
      });
    return () => {
      cancelled = true;
    };
  }, [source, href]);

  if (!source) return null;
  return (
    <div className="drawer-backdrop" onMouseDown={closeSource}>
      <aside className="drawer" role="dialog" aria-modal="true" aria-label={t("source.title")} onMouseDown={(e) => e.stopPropagation()}>
        <div className="drawer__top">
          <div>
            <span className="eyebrow">{t("source.title")}</span>
            <h3 className="drawer__title mono">{source.path.split("/").pop()}</h3>
          </div>
          <button type="button" className="icon-btn" onClick={closeSource} aria-label={t("action.close")}>
            ✕
          </button>
        </div>
        <div className="drawer__body">
          <dl>
            <dt>{t("source.path")}</dt>
            <dd className="mono">{source.path}</dd>
            {source.field && (
              <>
                <dt>{t("source.field")}</dt>
                <dd className="mono">{source.field}</dd>
              </>
            )}
            {source.note && (
              <>
                <dt>{t("source.note")}</dt>
                <dd>{source.note}</dd>
              </>
            )}
          </dl>
          {loadError && <p className="notice notice--amber">{loadError}</p>}
          {body && (
            <pre className="drawer-preview" tabIndex={0}>
              {body.length > 24000 ? `${body.slice(0, 24000)}\n…` : body}
            </pre>
          )}
          <a className="btn btn--solid" href={href} target="_blank" rel="noreferrer">
            {t("source.raw")} ↗
          </a>
        </div>
      </aside>
    </div>
  );
}

export function Toast() {
  const { toast } = useApp();
  return (
    <div className={cx("toast", toast && "is-on")} role="status" aria-live="polite">
      {toast}
    </div>
  );
}

export function QueryHits({ hits }: { hits: QueryRecord[] }) {
  return null;
}
