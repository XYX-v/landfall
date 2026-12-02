import { copy } from "../../i18n";
import { findQuery } from "../../lib/select";
import { buildSession, downloadSession } from "../../lib/sessionExport";
import { useSession } from "../../store/session";

export function ExportSheet({ activeQuery, isoform, pocket }: { activeQuery: string | null; isoform?: string | null; pocket?: string | null }) {
  const open = useSession((s) => s.sheetOpen);
  const setOpen = useSession((s) => s.setSheetOpen);
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const pinned = useSession((s) => s.pinned);
  const t = copy(lang);
  if (!open) return null;
  const pins = (pinned.length ? pinned : activeQuery ? [activeQuery] : []).map((q) => ({
    query: q,
    status: findQuery(demo?.queries ?? [], q)?.status ?? "pending",
  }));
  const payload = buildSession({ demo, pinned: pins, activeQuery, lang, isoform, pocket });
  const other = pins.filter((p) => p.query !== activeQuery);
  return (
    <>
      <div className="backdrop" onClick={() => setOpen(false)} />
      <div className="sheet" role="dialog" data-testid="export-sheet">
        <h3>{t.sheetTitle}</h3>
        {pins.length < 2 && <p>{t.needTwo}</p>}
        {other.map((p) => (
          <p key={p.query}>
            {p.query} · {p.status}
          </p>
        ))}
        <div className="report-actions">
          <button type="button" className="chip" onClick={() => downloadSession(payload, "html")}>
            {t.exportHtml}
          </button>
          <button type="button" className="chip" onClick={() => downloadSession(payload, "json")}>
            {t.exportJson}
          </button>
          <button type="button" className="chip" onClick={() => downloadSession(payload, "csv")}>
            {t.exportCsv}
          </button>
          <button type="button" className="chip" onClick={() => downloadSession(payload, "sh")}>
            {t.exportSh}
          </button>
          <button type="button" className="ghost" onClick={() => setOpen(false)}>
            {t.close}
          </button>
        </div>
      </div>
    </>
  );
}
