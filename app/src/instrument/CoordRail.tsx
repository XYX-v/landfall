import { CopyButton, cx } from "../components/ui";
import { humanStructureLock, mutationOf } from "../lib/query";
import { lockHref } from "../lib/lock";
import { useApp } from "../lib/store";
import type { QueryRecord } from "../lib/types";
import { SourceChip } from "../components/ui";

export function CoordRail({ query }: { query: QueryRecord }) {
  const { t, lang } = useApp();
  const missing = t("state.missing");
  const pending = t("variant.structurePending");
  const cells = [
    { label: t("variant.coordGenome"), value: query.coord_lock?.genome ?? missing, field: "coord_lock.genome" },
    { label: t("variant.coordCdna"), value: query.coord_lock?.cdna ?? missing, field: "coord_lock.cdna" },
    { label: t("variant.coordProtein"), value: query.coord_lock?.uniprot ?? missing, field: "coord_lock.uniprot" },
    {
      label: t("variant.coordStructure"),
      value: humanStructureLock(query.coord_lock?.structure, pending, lang),
      field: "coord_lock.structure",
    },
  ];
  return (
    <>
      <div className="coord-rail">
        {cells.map((c) => (
          <div className="coord-cell" key={c.label}>
            <span className="eyebrow">{c.label}</span>
            <span className={cx("coord-value mono", (c.value === missing || c.value === pending) && "is-missing")}>
              {c.value}
            </span>
            {c.value !== missing && c.value !== pending && (
              <div className="coord-cell__foot">
                <CopyButton value={c.value} label={t("action.copy")} />
              </div>
            )}
          </div>
        ))}
      </div>
      <div className="source-foot">
        <SourceChip path="demo-data/queries.json" field="coord_lock" />
        <a className="link-arrow" href={lockHref(query.gene, mutationOf(query))}>
          {t("lock.open")}
        </a>
      </div>
    </>
  );
}
