import { useEffect, useRef, useState } from "react";
import type { ReactNode } from "react";
import { useApp } from "../lib/store";
import { asset } from "../lib/url";

export function cx(...parts: Array<string | false | null | undefined>): string {
  return parts.filter(Boolean).join(" ");
}

export function Badge({
  children,
  tone = "line",
  title,
}: {
  children: ReactNode;
  tone?: "line" | "accent" | "teal" | "amber" | "good" | "bad";
  title?: string;
}) {
  return (
    <span className={cx("badge", `badge--${tone}`)} title={title}>
      {children}
    </span>
  );
}

export function CopyButton({ value, label }: { value: string; label?: string }) {
  const { t, showToast } = useApp();
  const [done, setDone] = useState(false);
  const copy = async () => {
    try {
      await navigator.clipboard.writeText(value);
    } catch {
      const ta = document.createElement("textarea");
      ta.value = value;
      document.body.appendChild(ta);
      ta.select();
      document.execCommand("copy");
      ta.remove();
    }
    setDone(true);
    showToast(label ? `${t("action.copied")} · ${label}` : t("action.copied"));
    window.setTimeout(() => setDone(false), 1400);
  };
  return (
    <button type="button" className={cx("copy-btn", done && "is-done")} onClick={copy} aria-label={t("action.copy")}>
      <span className="copy-btn__icon" aria-hidden="true">
        {done ? "✓" : "⧉"}
      </span>
      <span className="copy-btn__text">{done ? t("action.copied") : label ?? t("action.copy")}</span>
    </button>
  );
}

const RESULT_PREFIX = "results/";
const DOC_PREFIX = "docs/";

export function sourceHref(path: string): string {
  if (path.startsWith(RESULT_PREFIX)) return asset(`reference/${path}`);
  if (path.startsWith(DOC_PREFIX)) return asset(`reference/${path}`);
  if (path.startsWith("reference/")) return asset(path);
  if (path.startsWith("demo-data/")) return asset(path);
  if (path.startsWith("index.json")) return asset("demo-data/index.json");
  return asset(path);
}

function breakAtSlash(text: string) {
  return text.split("/").map((part, i) => (
    <span key={`${i}-${part}`}>
      {i > 0 && (
        <>
          /<wbr />
        </>
      )}
      {part}
    </span>
  ));
}

export function SourceChip({
  path,
  field,
  note,
  kind,
  label,
}: {
  path: string;
  field?: string;
  note?: string;
  kind?: "results" | "docs" | "demo" | "structure";
  label?: string;
}) {
  const { openSource } = useApp();
  const k = kind ?? (path.startsWith("results/") ? "results" : path.startsWith("docs/") ? "docs" : "demo");
  return (
    <button
      type="button"
      className="source-chip"
      onClick={() => openSource({ path, field, note, kind: k })}
      title={field ? `${path} · ${field}` : path}
    >
      <span className="source-chip__dot" aria-hidden="true" />
      <span className="source-chip__path">{label ? breakAtSlash(label) : breakAtSlash(path)}</span>
      {field && <span className="source-chip__field">{breakAtSlash(field)}</span>}
    </button>
  );
}

export function SourceRow({ paths }: { paths: Array<{ path: string; field?: string; note?: string; label?: string }> }) {
  const { t } = useApp();
  return (
    <div className="source-row">
      <span className="source-row__label">{t("common.source")}</span>
      {paths.map((p) => (
        <SourceChip key={`${p.path}-${p.field ?? ""}`} {...p} />
      ))}
    </div>
  );
}

export function SectionHead({
  index,
  title,
  sub,
  actions,
  id,
  heading = "h2",
}: {
  index?: string;
  title: string;
  sub?: string;
  actions?: ReactNode;
  id?: string;
  heading?: "h1" | "h2";
}) {
  const TitleTag = heading;
  return (
    <header className="section-head" id={id}>
      <div className="section-head__main">
        {index && <span className="section-head__index mono">{index}</span>}
        <div>
          <TitleTag className="section-head__title display">{title}</TitleTag>
          {sub && <p className="section-head__sub">{sub}</p>}
        </div>
      </div>
      {actions && <div className="section-head__actions">{actions}</div>}
    </header>
  );
}

export function Stat({
  label,
  value,
  unit,
  hint,
  tone,
}: {
  label: string;
  value: ReactNode;
  unit?: string;
  hint?: ReactNode;
  tone?: "accent" | "teal" | "muted";
}) {
  return (
    <div className={cx("stat", tone && `stat--${tone}`)}>
      <span className="stat__label">{label}</span>
      <span className="stat__value mono">
        {value}
        {unit && <span className="stat__unit">{unit}</span>}
      </span>
      {hint && <span className="stat__hint">{hint}</span>}
    </div>
  );
}

export function Reveal({
  children,
  delay = 0,
  className,
  staged = false,
}: {
  children: ReactNode;
  delay?: number;
  className?: string;
  staged?: boolean;
}) {
  const ref = useRef<HTMLDivElement>(null);
  const [seen, setSeen] = useState(false);
  useEffect(() => {
    const el = ref.current;
    if (!el) return;
    if (typeof IntersectionObserver === "undefined") {
      setSeen(true);
      return;
    }
    const io = new IntersectionObserver(
      (entries) => {
        for (const e of entries) {
          if (e.isIntersecting) {
            setSeen(true);
            io.disconnect();
          }
        }
      },
      { rootMargin: "0px 0px -8% 0px", threshold: 0.05 },
    );
    io.observe(el);
    return () => io.disconnect();
  }, []);
  return (
    <div
      ref={ref}
      className={cx("reveal", staged && "reveal--stage", seen && "is-in", className)}
      style={{ transitionDelay: seen ? `${delay}ms` : undefined }}
    >
      {children}
    </div>
  );
}

export function Loading({ label }: { label?: string }) {
  const { t } = useApp();
  return (
    <div className="loading" role="status">
      <span className="loading__bars" aria-hidden="true">
        <i />
        <i />
        <i />
      </span>
      <span>{label ?? t("state.loading")}</span>
    </div>
  );
}

export function ErrorBox({ error, onRetry }: { error: Error; onRetry?: () => void }) {
  const { t } = useApp();
  return (
    <div className="error-box" role="alert">
      <strong>{t("state.error")}</strong>
      <code className="mono">{error.message}</code>
      {onRetry && (
        <button type="button" className="btn btn--ghost" onClick={onRetry}>
          {t("action.retry")}
        </button>
      )}
    </div>
  );
}

export function Missing({ children }: { children?: ReactNode }) {
  const { t } = useApp();
  return <span className="missing">{children ?? t("state.missing")}</span>;
}

export function Toggle({
  checked,
  onChange,
  label,
}: {
  checked: boolean;
  onChange: (v: boolean) => void;
  label: string;
}) {
  return (
    <label className="switch">
      <input type="checkbox" checked={checked} onChange={(e) => onChange(e.target.checked)} />
      <span className="switch__track" aria-hidden="true">
        <span className="switch__thumb" />
      </span>
      <span className="switch__label">{label}</span>
    </label>
  );
}
