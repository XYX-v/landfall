import { useState } from "react";
import type { ChemblImpact, GeneBundle, QueryRecord } from "../lib/types";
import { useApp } from "../lib/store";
import { fmt, fmtDelta } from "../lib/format";
import { mutationOf } from "../lib/query";
import { Badge, Missing, SourceChip } from "./ui";
import { inPairScope, pairHref } from "../lib/pair";

type ImpactInfo = { impacts: ChemblImpact[]; source: string; field?: string; fromL3Examples: boolean };

export function CompoundsSection({
  gene,
  query,
  impactInfo,
}: {
  gene: GeneBundle;
  query: QueryRecord;
  impactInfo: ImpactInfo | null;
}) {
  const { t } = useApp();
  const [tab, setTab] = useState<"activities" | "pairs" | "impacts">("impacts");
  const mutation = mutationOf(query);
  const bundleMatches = !!gene.chembl?.mutation && gene.chembl.mutation === mutation;
  const activities = bundleMatches ? gene.chembl?.activities ?? [] : [];
  const pairs = bundleMatches ? gene.chembl?.pairs ?? [] : [];
  const impacts = impactInfo?.impacts ?? [];
  const experiment = impacts.filter((i) => i.source === "experiment");
  const prediction = impacts.filter((i) => i.source !== "experiment");

  const scope = inPairScope(query.gene, mutation);
  const pairIds = new Set(
    [...impacts, ...pairs]
      .map((x) => x.chembl_id)
      .filter((id): id is string => !!id),
  );
  const compoundHref = (id?: string | null) => (scope && id && pairIds.has(id) ? pairHref(query.gene, mutation, id) : null);

  const CompoundCell = (x: { pref_name?: string | null; chembl_id?: string | null }) => {
    const href = compoundHref(x.chembl_id);
    const label = x.pref_name ?? x.chembl_id ?? "—";
    const showId = !!x.pref_name && !!x.chembl_id && x.pref_name !== x.chembl_id;
    const name = <span className={x.pref_name ? "compound-name" : "compound-name mono"}>{label}</span>;
    const id = showId ? <span className="mono compound-id">{x.chembl_id}</span> : null;
    return (
      <td>
        {href ? (
          <a className="compound-link" href={href}>
            {name}
            {id}
            <span className="btn btn--solid btn--tiny compound-link__btn">{t("pair.open")}</span>
          </a>
        ) : (
          <>
            {name}
            {id}
          </>
        )}
      </td>
    );
  };

  return (
    <div className="compounds">
      {!bundleMatches && gene.chembl?.mutation && (
        <p className="notice notice--amber">
          {t("variant.chemblBundleMismatch", { mut: gene.chembl.mutation, source: t("variant.chemblSourceL3") })}
        </p>
      )}
      <div className="tabs">
        <button type="button" className={tab === "impacts" ? "is-on" : ""} onClick={() => setTab("impacts")}>
          {t("variant.tabImpacts")} <span className="mono">{impacts.length}</span>
        </button>
        <button type="button" className={tab === "activities" ? "is-on" : ""} onClick={() => setTab("activities")}>
          {t("variant.tabActivities")} <span className="mono">{activities.length}</span>
        </button>
        <button type="button" className={tab === "pairs" ? "is-on" : ""} onClick={() => setTab("pairs")}>
          {t("variant.tabPairs")} <span className="mono">{pairs.length}</span>
        </button>
      </div>
      <p className="footnote muted">{t("variant.chemblTabsNote")}</p>
      {scope && <p className="footnote">{t("pair.clickHint")}</p>}

      {tab === "impacts" && (
        <>
          {impacts.length === 0 ? (
            <p className="empty-line">{t("variant.noImpacts")}</p>
          ) : (
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>{t("variant.compound")}</th>
                    <th>{t("variant.type")}</th>
                    <th className="num">{t("variant.wtP")}</th>
                    <th className="num">{t("variant.mutP")}</th>
                    <th className="num">Δ</th>
                    <th>{t("variant.drop")}</th>
                    <th>{t("variant.colOrigin")}</th>
                    <th>{t("variant.colVolume")}</th>
                  </tr>
                </thead>
                <tbody>
                  {experiment.length > 0 && (
                    <tr className="row-group">
                      <td colSpan={8}>
                        <Badge tone="teal">{t("variant.experimentImpact")}</Badge> {t("variant.sameDocument")}
                      </td>
                    </tr>
                  )}
                  {experiment.map((i, idx) => (
                    <tr key={`e-${i.chembl_id}-${idx}`}>
                      <CompoundCell {...i} />
                      <td className="mono">{i.standard_type ?? "—"}</td>
                      <td className="num mono">{fmt(i.wt_pchembl, 2)}</td>
                      <td className="num mono">{fmt(i.mut_pchembl, 2)}</td>
                      <td className={`num mono ${(i.delta_pchembl ?? 0) >= 1 ? "is-bad" : ""}`}>{fmtDelta(i.delta_pchembl, 2)}</td>
                      <td>{i.y === 1 ? <Badge tone="bad">≥10×</Badge> : <span className="muted">—</span>}</td>
                      <td className="mono">experiment</td>
                      <td className="num mono">{i.abs_delta_volume !== null && i.abs_delta_volume !== undefined ? fmt(i.abs_delta_volume, 1) : "—"}</td>
                    </tr>
                  ))}
                  {prediction.length > 0 && (
                    <tr className="row-group">
                      <td colSpan={8}>
                        <Badge tone="amber">{t("variant.predictedImpact")}</Badge> {prediction[0]?.predictor ?? "model"}
                      </td>
                    </tr>
                  )}
                  {prediction.map((i, idx) => (
                    <tr key={`p-${i.chembl_id}-${idx}`}>
                      <CompoundCell {...i} />
                      <td className="mono">{i.standard_type ?? "—"}</td>
                      <td className="num mono">{fmt(i.wt_pchembl, 2)}</td>
                      <td className="num mono">{fmt(i.mut_pchembl, 2)}</td>
                      <td className="num mono">{fmtDelta(i.delta_pchembl, 2)}</td>
                      <td>{i.y === 1 ? <Badge tone="bad">≥10×</Badge> : <span className="muted">—</span>}</td>
                      <td className="mono">{i.source ?? "prediction"}</td>
                      <td className="num mono">{i.p_gbdt !== null && i.p_gbdt !== undefined ? `p=${fmt(i.p_gbdt, 3)}` : "—"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          <p className="footnote">{t("variant.impactNote")} {t("variant.pchemblNote")}</p>
        </>
      )}

      {tab === "activities" && (
        <>
          {activities.length === 0 ? (
            <p className="empty-line">{t("variant.noCompounds")}</p>
          ) : (
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>{t("variant.compound")}</th>
                    <th>{t("variant.type")}</th>
                    <th className="num">pChEMBL</th>
                    <th>units</th>
                    <th>assay</th>
                  </tr>
                </thead>
                <tbody>
                  {activities.slice(0, 80).map((a, idx) => (
                    <tr key={`${a.chembl_id}-${idx}`}>
                      <CompoundCell {...a} />
                      <td className="mono">{a.standard_type ?? "—"}</td>
                      <td className="num mono">{fmt(a.pchembl, 2)}</td>
                      <td className="mono">{a.standard_units ?? "—"}</td>
                      <td className="mono tiny">{a.assay_chembl_id ?? "—"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          <p className="footnote">{t("variant.activitiesCount", { n: activities.length })}</p>
        </>
      )}

      {tab === "pairs" && (
        <>
          {pairs.length === 0 ? (
            <p className="empty-line">{t("variant.noCompounds")}</p>
          ) : (
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>{t("variant.compound")}</th>
                    <th>{t("variant.type")}</th>
                    <th className="num">{t("variant.wtP")}</th>
                    <th className="num">{t("variant.mutP")}</th>
                    <th className="num">Δ</th>
                    <th>{t("variant.drop")}</th>
                  </tr>
                </thead>
                <tbody>
                  {pairs.slice(0, 60).map((p, idx) => (
                    <tr key={`${p.chembl_id}-${idx}`}>
                      <CompoundCell {...p} />
                      <td className="mono">{p.standard_type ?? "—"}</td>
                      <td className="num mono">{fmt(p.wt_pchembl, 2)}</td>
                      <td className="num mono">{fmt(p.mut_pchembl, 2)}</td>
                      <td className={`num mono ${(p.delta_pchembl ?? 0) >= 1 ? "is-bad" : ""}`}>{fmtDelta(p.delta_pchembl, 2)}</td>
                      <td>{(p.delta_pchembl ?? 0) >= 1 ? <Badge tone="bad">≥10×</Badge> : <Missing>—</Missing>}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          <p className="footnote">{t("variant.pairsCount", { n: pairs.length })}</p>
        </>
      )}

      <div className="source-foot">
        <SourceChip path={impactInfo?.source ?? `demo-data/genes/${gene.symbol}.json`} field={impactInfo?.field ?? "chembl.impacts"} />
        <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="chembl.activities / pairs" />
      </div>
    </div>
  );
}
