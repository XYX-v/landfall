import { useApp } from "../lib/store";
import { fmt } from "../lib/format";
import { SourceChip } from "./ui";
import type { FiveWay } from "../lib/landing";

function pocketText(t: (k: string) => string, pocket: FiveWay["pocket"]): string {
  if (!pocket) return "—";
  const side =
    pocket.inPocket == null ? "—" : pocket.inPocket ? t("variant.pocketIn") : t("variant.pocketOut");
  if (pocket.dist == null) return side;
  return side === "—" ? `${fmt(pocket.dist, 2)} Å` : `${side} · ${fmt(pocket.dist, 2)} Å`;
}

export function LandingCompare({
  five,
  symbol,
  chemblSource,
  chemblField,
}: {
  five: FiveWay;
  symbol: string;
  chemblSource?: string | null;
  chemblField?: string | null;
}) {
  const { t } = useApp();
  const cells = [
    { id: "gbdt", label: t("landing.gbdt"), value: fmt(five.gbdt, 3) },
    { id: "gnn", label: t("landing.gnn"), value: fmt(five.gnn, 3) },
    { id: "am", label: t("landing.am"), value: fmt(five.am, 3) },
    { id: "pocket", label: t("landing.pocket"), value: pocketText(t, five.pocket) },
    {
      id: "chembl",
      label: t("landing.chembl"),
      value: five.chembl ? `${five.chembl.drop}/${five.chembl.n}` : "—",
    },
  ];
  return (
    <section className="landing-five" data-tour="five" aria-label={t("landing.title")}>
      <div className="landing-five__head">
        <h2 className="landing-five__title">{t("landing.title")}</h2>
        <a className="btn btn--solid" href="#/disagree">
          {t("disagree.open")}
        </a>
      </div>
      <p className="muted">{t("landing.sub")}</p>
      <dl className="landing-five__grid">
        {cells.map((cell) => (
          <div key={cell.id}>
            <dt>{cell.label}</dt>
            <dd className="mono">{cell.value}</dd>
          </div>
        ))}
      </dl>
      <div className="source-foot">
        <SourceChip path={`demo-data/genes/${symbol}.json`} field="models.l1.at_query" />
        <SourceChip path={`demo-data/genes/${symbol}.json`} field="structure.experimental.pockets" />
        <SourceChip
          path={chemblSource ?? `demo-data/genes/${symbol}.json`}
          field={chemblField ?? "chembl.impacts"}
        />
        <SourceChip path={`demo-data/scores/l1_${symbol}.json`} field="p_gbdt" />
        <SourceChip path="demo-data/queries.json" field="alphamissense_at_site" />
      </div>
    </section>
  );
}
