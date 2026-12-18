import { useEffect, useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { useRoute } from "../lib/router";
import { loadJson } from "../lib/data";
import { hrefFor } from "../lib/url";
import { Badge, SourceChip, cx } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import type { Lang } from "../lib/i18n";

type Text = { zh: string; en: string };
type Choice = { id: string; label: Text; correct?: boolean };
type Question = { id: string; prompt: Text; choices: Choice[] };
type Case = {
  id: string;
  query: string;
  href: string;
  title: Text;
  hook: Text;
  questions: Question[];
  reveal: Array<{ title: Text; body: Text; source?: string; field?: string }>;
  sources: string[];
  discuss: Text;
  misread: Text;
  instructor: Text;
};
type Pack = { disclaimer: string; cases: Case[] };

const STORE = "landfall.course.v1";

function tx(lang: Lang, value: Text): string {
  return lang === "en" ? value.en : value.zh;
}

function loadProgress(): Record<string, { answers: Record<string, string>; submitted: boolean; done: boolean }> {
  try {
    return JSON.parse(localStorage.getItem(STORE) || "{}");
  } catch {
    return {};
  }
}

function saveProgress(next: ReturnType<typeof loadProgress>) {
  localStorage.setItem(STORE, JSON.stringify(next));
}

export function CoursePage() {
  const { t, lang, showToast } = useApp();
  const route = useRoute();
  const caseId = route.segments[1] || "";
  const instructor = route.params.get("role") === "instructor";
  const [pack, setPack] = useState<Pack | null>(null);
  const [progress, setProgress] = useState(loadProgress);
  const [picks, setPicks] = useState<Record<string, string>>({});
  const [submitted, setSubmitted] = useState(false);

  useEffect(() => {
    loadJson<Pack>("course/cases.json").then(setPack);
  }, []);

  const current = pack?.cases.find((c) => c.id === caseId) ?? null;

  useEffect(() => {
    const saved = progress[caseId];
    setPicks(saved?.answers ?? {});
    setSubmitted(!!saved?.submitted);
  }, [caseId, progress]);

  const doneCount = useMemo(
    () => (pack ? pack.cases.filter((c) => progress[c.id]?.done).length : 0),
    [pack, progress],
  );

  const studentHref = hrefFor(caseId ? `/course/${caseId}` : "/course");
  const teacherHref = hrefFor(caseId ? `/course/${caseId}` : "/course", { role: "instructor" });

  const copyLink = async (value: string) => {
    const url = `${window.location.origin}${window.location.pathname}${value.startsWith("#") ? value : `#${value}`}`;
    try {
      await navigator.clipboard.writeText(url);
      showToast(t("action.copied"));
    } catch {
      showToast(url);
    }
  };

  const submit = () => {
    if (!current) return;
    const answers = { ...picks };
    const next = {
      ...progress,
      [current.id]: { answers, submitted: true, done: true },
    };
    setProgress(next);
    saveProgress(next);
    setSubmitted(true);
  };

  if (!pack) {
    return (
      <div className="container page">
        <p className="muted">{t("state.loading")}</p>
      </div>
    );
  }

  if (!current) {
    return (
      <div className="container page course-page">
        <header className="data-hero">
          <LabStrip />
          <h1 className="display">{t("course.title")}</h1>
          <p className="lede">{t("course.sub")}</p>
          <p className="muted">{t("course.progress", { n: doneCount, total: pack.cases.length })}</p>
          {instructor && <Badge tone="amber">{t("course.instructor")}</Badge>}
        </header>
        <p className="muted">{t("course.job")}</p>
        <ul className="course-list">
          {pack.cases.map((c) => (
            <li key={c.id}>
              <a className="course-card" href={hrefFor(`/course/${c.id}`, instructor ? { role: "instructor" } : undefined)}>
                <span className="mono">{c.query}</span>
                <strong>{tx(lang, c.title)}</strong>
                <span>{tx(lang, c.hook)}</span>
                {progress[c.id]?.done && <Badge tone="good">{t("course.done")}</Badge>}
              </a>
            </li>
          ))}
        </ul>
        <div className="lab-actions">
          <button type="button" className="btn btn--ghost" onClick={() => copyLink(studentHref)}>
            {t("course.copyStudent")}
          </button>
          <button type="button" className="btn btn--ghost" onClick={() => copyLink(teacherHref)}>
            {t("course.copyTeacher")}
          </button>
        </div>
        <p className="course-cheat">{t("course.notExam")}</p>
        <p className="lab-foot-disc" role="note">
          {t("footer.disclaimer")}
        </p>
      </div>
    );
  }

  const markSeen = () => {
    const next = {
      ...progress,
      [current.id]: { answers: picks, submitted: true, done: true },
    };
    setProgress(next);
    saveProgress(next);
    setSubmitted(true);
    showToast(t("course.seenOk"));
  };

  return (
    <div className="container page course-page">
      <p className="course-nav">
        <a href={hrefFor("/course", instructor ? { role: "instructor" } : undefined)}>{t("course.all")}</a>
        {instructor && <Badge tone="amber">{t("course.instructor")}</Badge>}
      </p>
      <header className="data-hero">
        <p className="mono">{current.query}</p>
        <h1 className="display">{tx(lang, current.title)}</h1>
        <p className="lede">{tx(lang, current.hook)}</p>
        <p className="muted">{t("course.needOpen")}</p>
        <div className="lab-actions">
          <a className="btn btn--solid" href={current.href}>
            {t("course.openRecord")}
          </a>
          <button type="button" className="btn btn--ghost" onClick={() => copyLink(studentHref)}>
            {t("course.copyStudent")}
          </button>
          {instructor && (
            <button type="button" className="btn btn--ghost" onClick={() => copyLink(teacherHref)}>
              {t("course.copyTeacher")}
            </button>
          )}
        </div>
      </header>

      <section className="course-section">
        <h2>{t("course.reveal")}</h2>
        {current.reveal.map((block) => (
          <article key={tx(lang, block.title)}>
            <h3>{tx(lang, block.title)}</h3>
            <p>{tx(lang, block.body)}</p>
            {block.source && <SourceChip path={block.source} field={block.field} />}
          </article>
        ))}
        <div className="source-foot">
          {current.sources.map((s) => (
            <SourceChip key={s} path={s} />
          ))}
        </div>
      </section>
      <section className="course-section">
        <h2>{t("course.misread")}</h2>
        <p>{tx(lang, current.misread)}</p>
        <h3>{t("course.talk")}</h3>
        <p>{tx(lang, current.discuss)}</p>
        {!instructor && (
          <button type="button" className="btn btn--solid" onClick={markSeen} disabled={submitted}>
            {submitted ? t("course.done") : t("course.markSeen")}
          </button>
        )}
      </section>

      <section className="course-section">
        <h2>{t("course.predict")}</h2>
        <p className="muted">{t("course.predictHint")}</p>
        {current.questions.map((q) => (
          <fieldset key={q.id} className="course-q">
            <legend>{tx(lang, q.prompt)}</legend>
            {q.choices.map((ch) => {
              const picked = picks[q.id] === ch.id;
              const correct = !!ch.correct;
              const showMark = instructor || submitted || picked;
              return (
                <label key={ch.id} className={cx("course-choice", showMark && correct && "is-correct", showMark && picked && !correct && "is-wrong")}>
                  <input
                    type="radio"
                    name={q.id}
                    value={ch.id}
                    checked={picked}
                    onChange={() => setPicks((p) => ({ ...p, [q.id]: ch.id }))}
                  />
                  <span>{tx(lang, ch.label)}</span>
                </label>
              );
            })}
          </fieldset>
        ))}
        {!instructor && (
          <button type="button" className="btn btn--ghost" onClick={submit} disabled={submitted}>
            {submitted ? t("course.submitted") : t("course.submit")}
          </button>
        )}
      </section>

      {instructor && (
        <section className="course-section course-instructor">
          <h2>{t("course.notes")}</h2>
          <p>{tx(lang, current.instructor)}</p>
        </section>
      )}

      <p className="course-cheat">{t("course.notExam")}</p>
      <p className="lab-foot-disc" role="note">
        {t("footer.disclaimer")}
      </p>
    </div>
  );
}
