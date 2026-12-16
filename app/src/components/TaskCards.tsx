import { useApp } from "../lib/store";

const TASKS = [
  {
    n: "01",
    title: "task.1.t",
    body: "task.1.d",
    cta: "task.1.cta",
    href: "#/v/BRAF/V600E",
    tone: "accent",
  },
  {
    n: "02",
    title: "task.2.t",
    body: "task.2.d",
    cta: "task.2.cta",
    href: "#/compare?left=BRAF:V600E&right=EGFR:T790M",
    tone: "teal",
  },
  {
    n: "03",
    title: "task.3.t",
    body: "task.3.d",
    cta: "task.3.cta",
    href: "#/v/BRAF/V600E?tour=1",
    tone: "amber",
  },
  {
    n: "04",
    title: "task.4.t",
    body: "task.4.d",
    cta: "task.4.cta",
    href: "#/models",
    tone: "blue",
  },
] as const;

export function TaskCards() {
  const { t } = useApp();
  return (
    <div className="task-grid">
      {TASKS.map((task) => (
        <a className={`task-card task-card--${task.tone}`} href={task.href} key={task.n}>
          <span className="task-card__title">{t(task.title)}</span>
          <span className="task-card__body">{t(task.body)}</span>
          <span className="task-card__cta">{t(task.cta)}</span>
        </a>
      ))}
    </div>
  );
}
