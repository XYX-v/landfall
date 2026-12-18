import { useEffect, useMemo, useRef, useState } from "react";
import { useApp } from "../lib/store";
import {
  disableLocalApi,
  enableLocalApi,
  liveAnnotate,
  probeApi,
  subscribeLocalApi,
  wantsLocalApi,
} from "../lib/api";
import {
  annotateStatic,
  parseBatchText,
  payloadCsv,
  payloadJson,
  scoreText,
  type AnnStatus,
  type AnnotatePayload,
  type LabRow,
} from "../lib/batch";
import { download } from "../lib/export";
import { fmtAf } from "../lib/format";
import { Badge, cx } from "../components/ui";
import { LabStrip } from "../components/LabStrip";

const STATUSES: AnnStatus[] = ["ok", "partial", "unsupported", "ambiguous", "missing"];

function statusTone(status: AnnStatus): "good" | "amber" | "line" | "bad" {
  if (status === "ok") return "good";
  if (status === "partial" || status === "ambiguous") return "amber";
  if (status === "unsupported" || status === "missing") return "bad";
  return "line";
}

export function LabPage() {
  const { t, queries, index, showToast } = useApp();
  const [text, setText] = useState("");
  const [live, setLive] = useState<"off" | "on" | "probing">("off");
  const [busy, setBusy] = useState(false);
  const [payload, setPayload] = useState<AnnotatePayload | null>(null);
  const [mode, setMode] = useState<"static" | "api" | null>(null);
  const [filter, setFilter] = useState<AnnStatus | "all">("all");
  const [q, setQ] = useState("");
  const [sortKey, setSortKey] = useState<keyof LabRow | "l1" | "am" | "l2">("input_id");
  const [sortDir, setSortDir] = useState<"asc" | "desc">("asc");
  const [scope, setScope] = useState<"demo" | "panel">("demo");
  const fileRef = useRef<HTMLInputElement>(null);

  useEffect(() => {
    const refresh = () => {
      if (!wantsLocalApi()) {
        setLive("off");
        return;
      }
      setLive("probing");
      probeApi().then((base) => setLive(base ? "on" : "off"));
    };
    refresh();
    return subscribeLocalApi(refresh);
  }, []);

  const demoText = (index?.queries ?? []).join("\n");

  const onConnect = async () => {
    if (live === "on") {
      disableLocalApi();
      setLive("off");
      return;
    }
    setLive("probing");
    const base = await enableLocalApi();
    setLive(base ? "on" : "off");
    if (!base) showToast(t("lab.connectFail"));
  };

  const onFile = async (file: File | null) => {
    if (!file) return;
    const body = await file.text();
    setText(body.trim());
  };

  const run = async () => {
    const items = parseBatchText(text);
    if (!items.length) {
      showToast(t("lab.empty"));
      return;
    }
    if (scope === "panel" && live !== "on") {
      showToast(t("lab.panelNeedsApi"));
      return;
    }
    setBusy(true);
    try {
      if (live === "on") {
        const res = await liveAnnotate(
          items.map((item) => ({ id: item.input_id, query: item.query })),
          { scope },
        );
        if (res.payload && typeof res.payload === "object") {
          const body = res.payload as AnnotatePayload;
          if (Array.isArray(body.rows)) {
            setPayload(body);
            setMode("api");
            return;
          }
        }
        showToast(t("lab.apiFail"));
        if (scope === "panel") return;
      }
      const staticPayload = await annotateStatic(items, queries);
      setPayload(staticPayload);
      setMode("static");
    } finally {
      setBusy(false);
    }
  };

  const rows = useMemo(() => {
    if (!payload) return [];
    const needle = q.trim().toLowerCase();
    let list = payload.rows.filter((row) => (filter === "all" ? true : row.status === filter));
    if (needle) {
      list = list.filter((row) =>
        [row.query, row.gene, row.mutation, row.input_id, row.status].some((v) => String(v || "").toLowerCase().includes(needle)),
      );
    }
    const dir = sortDir === "asc" ? 1 : -1;
    const value = (row: LabRow) => {
      if (sortKey === "l1") return row.l1_p;
      if (sortKey === "am") return row.am_p;
      if (sortKey === "l2") return row.l2_p;
      return row[sortKey as keyof LabRow];
    };
    return [...list].sort((a, b) => {
      const av = value(a);
      const bv = value(b);
      if (av == null && bv == null) return 0;
      if (av == null) return 1;
      if (bv == null) return -1;
      if (typeof av === "number" && typeof bv === "number") return (av - bv) * dir;
      return String(av).localeCompare(String(bv), undefined, { numeric: true }) * dir;
    });
  }, [payload, filter, q, sortKey, sortDir]);

  const toggleSort = (key: typeof sortKey) => {
    if (sortKey === key) setSortDir((d) => (d === "asc" ? "desc" : "asc"));
    else {
      setSortKey(key);
      setSortDir("asc");
    }
  };

  const exportCsv = () => {
    if (!payload) return;
    download("landfall-lab.csv", payloadCsv(payload), "text/csv;charset=utf-8");
  };
  const exportJson = () => {
    if (!payload) return;
    download("landfall-lab.json", payloadJson(payload), "application/json");
  };

  const counts = useMemo(() => {
    const map: Record<string, number> = { all: payload?.rows.length ?? 0 };
    for (const row of payload?.rows ?? []) map[row.status] = (map[row.status] || 0) + 1;
    return map;
  }, [payload]);

  return (
    <div className="container page lab-page">
      <header className="data-hero">
        <LabStrip />
        <h1 className="display">{t("lab.title")}</h1>
        <p className="lede">{t("lab.sub")}</p>
        <p><a className="btn btn--ghost" href="#/graph">{t("nav.graph")}</a></p>
        <div className="lab-toolbar">
          <button
            type="button"
            className={cx("btn", live === "on" ? "btn--solid" : "btn--ghost")}
            onClick={onConnect}
            disabled={live === "probing"}
          >
            {live === "on" ? t("live.on") : live === "probing" ? t("live.connecting") : t("live.connect")}
          </button>
          <p className="lab-connect-hint">{live === "on" ? t("lab.connectedHint") : t("lab.connectHint")}</p>
        </div>
        <div className="lab-scope" role="group" aria-label={t("lab.scope")}>
          <button type="button" className={cx("chip", scope === "demo" && "is-on")} onClick={() => setScope("demo")}>
            {t("lab.scope.demo")}
          </button>
          <button type="button" className={cx("chip", scope === "panel" && "is-on")} onClick={() => setScope("panel")}>
            {t("lab.scope.panel")}
          </button>
          <p className="lab-connect-hint">{scope === "panel" ? t("lab.scope.panelHint") : t("lab.scope.demoHint")}</p>
        </div>
      </header>

      <section className="lab-compose">
        <label className="lab-label" htmlFor="lab-paste">
          {t("lab.paste")}
        </label>
        <textarea
          id="lab-paste"
          className="lab-paste"
          rows={8}
          value={text}
          onChange={(e) => setText(e.target.value)}
          placeholder={t("lab.placeholder")}
        />
        <div className="lab-actions">
          <input
            ref={fileRef}
            type="file"
            accept=".csv,.tsv,.txt,.json,.vcf,.maf"
            hidden
            onChange={(e) => onFile(e.target.files?.[0] ?? null)}
          />
          <button type="button" className="btn btn--ghost" onClick={() => fileRef.current?.click()}>
            {t("lab.upload")}
          </button>
          <button type="button" className="btn btn--ghost" onClick={() => setText(demoText)} disabled={!demoText}>
            {t("lab.loadDemo")}
          </button>
          <button type="button" className="btn btn--solid" onClick={run} disabled={busy}>
            {busy ? t("state.loading") : t("lab.run")}
          </button>
        </div>
      </section>

      {payload && (
        <section className="lab-results">
          <div className="lab-results__head">
            <h2>{t("lab.results")}</h2>
            <p className="muted">
              {t("lab.nRows", { n: payload.n })} · {payload.release}
              {payload.scope ? ` · ${payload.scope}` : ""}
              {mode === "static" ? ` · ${t("lab.staticMode")}` : ` · ${t("lab.apiMode")}`}
            </p>
          </div>
          <div className="lab-filters">
            <button type="button" className={cx("chip", filter === "all" && "is-on")} onClick={() => setFilter("all")}>
              {t("action.all")} {counts.all ?? 0}
            </button>
            {STATUSES.map((s) => (
              <button
                key={s}
                type="button"
                className={cx("chip", filter === s && "is-on")}
                onClick={() => setFilter(s)}
              >
                {t(`lab.status.${s}`)} {counts[s] ?? 0}
              </button>
            ))}
            <input
              className="lab-search"
              value={q}
              onChange={(e) => setQ(e.target.value)}
              placeholder={t("lab.filter")}
              aria-label={t("lab.filter")}
            />
            <button type="button" className="btn btn--ghost" onClick={exportCsv}>
              {t("lab.exportCsv")}
            </button>
            <button type="button" className="btn btn--ghost" onClick={exportJson}>
              {t("lab.exportJson")}
            </button>
          </div>
          <div className="table-scroll lab-table-wrap">
            <table className="data-table lab-table">
              <thead>
                <tr>
                  <th><button type="button" onClick={() => toggleSort("query")}>{t("lab.col.query")}</button></th>
                  <th><button type="button" onClick={() => toggleSort("gene")}>{t("common.gene")}</button></th>
                  <th><button type="button" onClick={() => toggleSort("status")}>{t("lab.col.status")}</button></th>
                  <th className="num"><button type="button" onClick={() => toggleSort("l1")}>L1</button></th>
                  <th className="num"><button type="button" onClick={() => toggleSort("am")}>AM</button></th>
                  <th className="num"><button type="button" onClick={() => toggleSort("l2")}>L2</button></th>
                  <th>{t("lab.col.clinvar")}</th>
                  <th>{t("lab.col.gnomad")}</th>
                  <th>{t("lab.col.structure")}</th>
                  <th>{t("lab.col.open")}</th>
                </tr>
              </thead>
              <tbody>
                {rows.map((row, i) => (
                  <tr key={`${row.input_id}-${row.query}-${i}`}>
                    <td>
                      <span className="mono">{row.query}</span>
                      {row.reason && <span className="lab-reason">{row.reason}</span>}
                    </td>
                    <td className="mono">{row.gene || "—"}</td>
                    <td>
                      <Badge tone={statusTone(row.status)} title={row.reason ?? undefined}>
                        {t(`lab.status.${row.status}`)}
                      </Badge>
                    </td>
                    <td className="num mono" title={row.l1_reason ?? undefined}>{scoreText(row.scores.l1)}</td>
                    <td className="num mono" title={row.scores.am.reason ?? undefined}>{scoreText(row.scores.am)}</td>
                    <td className="num mono" title={row.l2_reason ?? undefined}>{scoreText(row.scores.l2)}</td>
                    <td>{row.clinvar_summary || "—"}</td>
                    <td className="mono">{fmtAf(row.gnomad_af)}</td>
                    <td>{row.structure_summary || "—"}</td>
                    <td>
                      {row.detail_href && row.catalog_hit ? (
                        <a className="link-arrow" href={row.detail_href}>{t("action.open")}</a>
                      ) : (
                        <span className="muted">—</span>
                      )}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          {!rows.length && <p className="muted">{t("state.empty")}</p>}
          <p className="lab-foot-disc" role="note">{t("footer.disclaimer")}</p>
        </section>
      )}
    </div>
  );
}
