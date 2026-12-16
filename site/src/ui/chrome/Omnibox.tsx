import { useMemo, useState } from "react";
import { useNavigate } from "react-router-dom";
import { copy } from "../../i18n";
import { parseOmnibox, reportPath } from "../../lib/parseQuery";
import { useSession } from "../../store/session";

export function Omnibox({
  value,
  onChange,
  onPick,
  size = "page",
  autoFocus = false,
  testId = "omnibox",
}: {
  value: string;
  onChange: (v: string) => void;
  onPick?: (query: string) => void;
  size?: "hero" | "page";
  autoFocus?: boolean;
  testId?: string;
}) {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const t = copy(lang);
  const nav = useNavigate();
  const [open, setOpen] = useState(true);
  const queries = demo?.queries ?? [];
  const parsed = useMemo(() => parseOmnibox(value, queries), [value, queries]);

  function go(query: string) {
    if (onPick) onPick(query);
    else nav(reportPath(query));
  }

  function onSubmit(e: React.FormEvent) {
    e.preventDefault();
    if (parsed.kind === "exact") go(parsed.hit.query);
  }

  return (
    <form className={`omnibox-wrap ${size}`} onSubmit={onSubmit} data-testid="omnibox-wrap">
      <input
        className="omnibox"
        data-testid={testId}
        value={value}
        onChange={(e) => {
          onChange(e.target.value);
          setOpen(true);
        }}
        placeholder={t.omnibox}
        aria-label={t.omnibox}
        autoComplete="off"
        autoFocus={autoFocus}
      />
      {open && parsed.kind === "candidates" && (
        <div className="candidates" role="listbox" data-testid="omnibox-candidates">
          {parsed.hits.map((hit) => (
            <button
              key={hit.query}
              type="button"
              onClick={() => {
                onChange(hit.query);
                setOpen(false);
                go(hit.query);
              }}
            >
              <span>{hit.query}</span>
              <span className="hit-meta">{hit.gene}</span>
            </button>
          ))}
        </div>
      )}
      <p className="parse-msg" data-testid="omnibox-msg">
        {parsed.kind === "none" && t.noMatch}
        {parsed.kind === "candidates" && t.ambiguous}
        {parsed.kind === "exact" &&
          `${parsed.hit.query} · ${parsed.hit.status === "resolved" ? t.resolved : t.unresolved}`}
        {parsed.kind === "empty" && t.omniboxHint}
      </p>
    </form>
  );
}
