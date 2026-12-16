import { mutationOf, queryHref } from "../lib/query";
import { useApp } from "../lib/store";
import type { QueryRecord } from "../lib/types";
import { bitsOf } from "./bits";
import type { GeneGroup } from "./group";

function AtlasRow({
  item,
  on,
  hideGene,
  lang,
  onHover,
}: {
  item: QueryRecord;
  on: boolean;
  hideGene?: boolean;
  lang: "zh" | "en";
  onHover: () => void;
}) {
  return (
    <a
      href={queryHref(item)}
      className={`atlas-row${on ? " is-on" : ""}`}
      onMouseEnter={onHover}
    >
      <span className="atlas-row__name">
        {!hideGene && <b>{item.gene}</b>}{" "}
        <span className="mono">{mutationOf(item) || item.query}</span>
      </span>
      <span className="atlas-row__meta mono">{bitsOf(item, lang).join(" · ") || item.status}</span>
      <span className="atlas-row__go" aria-hidden="true">→</span>
    </a>
  );
}

export function AtlasList({
  groups,
  flat,
  grouped,
  sel,
  lang,
  onHover,
}: {
  groups: GeneGroup[];
  flat: QueryRecord[];
  grouped: boolean;
  sel: number;
  lang: "zh" | "en";
  onHover: (i: number) => void;
}) {
  if (!grouped) {
    return (
      <div className="atlas-list">
        {flat.map((item, i) => (
          <AtlasRow key={item.query} item={item} on={i === sel} lang={lang} onHover={() => onHover(i)} />
        ))}
      </div>
    );
  }

  const { t } = useApp();
  let n = 0;
  return (
    <div className="atlas-list atlas-list--genes">
      {groups.map((g) => (
        <section key={g.gene} className="atlas-gene">
          <h2 className="atlas-gene__name">
            <a href={`#/gene/${g.gene}`}>{g.gene}</a>
            <span className="mono">{g.items.length}</span>
          </h2>
          {g.items.length === 0 && <p className="atlas-row__meta mono">{t("search.noDemo")}</p>}
          {g.items.map((item) => {
            const i = n++;
            return (
              <AtlasRow
                key={item.query}
                item={item}
                hideGene
                on={i === sel}
                lang={lang}
                onHover={() => onHover(i)}
              />
            );
          })}
        </section>
      ))}
    </div>
  );
}
