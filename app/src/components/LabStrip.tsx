import { useApp } from "../lib/store";
import { fmt } from "../lib/format";

export function LabStrip() {
  const { t, meta } = useApp();
  const l1 = meta?.l1;
  const am = meta?.l1?.am;
  const l3 = meta?.l3;
  const covered = meta ? meta.dataset.l2_panel.n_covered : null;
  const missing = meta ? meta.dataset.l2_panel.n_missing : null;
  const panelN = covered != null && missing != null ? covered + missing : null;
  const chips = [
    {
      label: l1 && am ? `L1 ${fmt(l1.test.auroc, 3)} < AM ${fmt(am.auroc, 3)}` : "L1",
      title: t("home.honesty.l1"),
    },
    {
      label: `L2 0/${meta?.l2?.pocket?.n_proteins ?? 32}`,
      title: t("home.honesty.l2"),
    },
    {
      label: covered != null && panelN != null ? `${covered}/${panelN}` : "—",
      title: t("home.honesty.cov"),
    },
    {
      label: l3 ? `L3 ${fmt(l3.target.gbdt?.auprc, 3)} vs ${fmt(l3.target.rule?.auprc, 3)}` : "L3",
      title: t("home.honesty.l3"),
    },
  ];
  return (
    <p className="lab-strip" aria-label={t("home.honesty.title")}>
      {chips.map((c) => (
        <span key={c.label} className="lab-strip__chip" title={c.title}>
          <span className="mono">{c.label}</span>
        </span>
      ))}
    </p>
  );
}
