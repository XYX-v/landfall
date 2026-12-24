import type { ChemblImpact, GeneBundle, L2ScoreFile, QueryRecord } from "../lib/types";
import { useApp } from "../lib/store";
import { fmt, fmtPct } from "../lib/format";
import { mutationOf } from "../lib/query";
import { Badge, Missing, SourceChip } from "./ui";
import { atQueryMatches } from "../lib/landing";

export function ModelsSection({
  gene,
  query,
  pos,
  l1Value,
  l1Origin,
  l2Residue,
  l2Total,
  impacts,
}: {
  gene: GeneBundle;
  query: QueryRecord;
  pos: number | null;
  l1Value: number | null;
  l1Origin: string | null;
  l2Residue: { pos: number; p_gbdt?: number | null } | null;
  l2Total: L2ScoreFile | null;
  impacts: ChemblImpact[];
}) {
  const { t } = useApp();
  const l1Model = gene.models?.l1;
  const l2Model = gene.models?.l2;
  const l3Model = gene.models?.l3;
  const l2Version = l2Total?.model_version ?? l2Model?.model_version ?? "l2-evo-0.3";
  const experiment = impacts.filter((i) => i.source === "experiment");
  const drop = experiment.filter((i) => i.y === 1);
  const mutation = mutationOf(query);
  const atHit = atQueryMatches(l1Model?.at_query, pos, query.parsed.aa_alt ?? null);
  const pGnn = atHit ? l1Model?.at_query?.p_gnn ?? null : null;

  return (
    <div className="model-rows" data-tour="models">
      <article className="model-row">
        <div className="model-row__id">
          <span className="eyebrow">L1</span>
          <span className="mono model-version">{l1Model?.model_version ?? "l1-evo-0.1"}</span>
        </div>
        <div className="model-row__main">
          <h3>{t("variant.modelL1")}</h3>
          <p className="muted">{t("variant.modelL1Sub")}</p>
          <div className="model-row__facts mono">
            {l1Model?.at_query?.uniprot_domain && <span>{l1Model.at_query.uniprot_domain.description} {l1Model.at_query.uniprot_domain.begin}–{l1Model.at_query.uniprot_domain.end}</span>}
            {l1Origin && <span>{t("variant.l1Origin", { v: l1Origin })}</span>}
            {pGnn !== null && <span>GNN {fmt(pGnn, 3)}</span>}
            {l1Model?.at_query?.interval_note && <span>{l1Model.at_query.interval_note}</span>}
          </div>
          <SourceChip path={`demo-data/scores/l1_${gene.symbol}.json`} field={`cells · pos=${pos} · alt=${query.parsed.aa_alt}`} />
        </div>
        <div className="model-row__score">
          {l1Value === null ? <Missing /> : <span className="mono score-big">{fmt(l1Value, 3)}</span>}
          <span className="mono tiny muted">{t("variant.l1Score")}</span>
        </div>
      </article>

      <article className="model-row">
        <div className="model-row__id">
          <span className="eyebrow">L2</span>
          <span className="mono model-version">{l2Version}</span>
        </div>
        <div className="model-row__main">
          <h3>{t("variant.modelL2")}</h3>
          <p className="muted">{t("variant.modelL2Sub")}</p>
          <div className="model-row__facts mono">
            <span>
              {l2Total?.n_missing
                ? t("variant.l2Missing", { n: l2Total.n_missing })
                : t("variant.l2Coverage", { n: l2Total?.n ?? 0 })}
            </span>
            <span>{l2Total?.predictor ?? "mlp_gbdt_blend"}</span>
          </div>
          <SourceChip path={`demo-data/scores/l2_${gene.symbol}.json`} field={`residues · pos=${pos}`} />
        </div>
        <div className="model-row__score">
          {l2Residue?.p_gbdt === null || l2Residue?.p_gbdt === undefined ? (
            <>
              <Missing />
              <span className="mono tiny muted">{t("variant.l2MissingShort")}</span>
            </>
          ) : (
            <span className="mono score-big">{fmt(l2Residue.p_gbdt, 3)}</span>
          )}
          <span className="mono tiny muted">{t("variant.l2Score")}</span>
        </div>
      </article>

      <article className="model-row">
        <div className="model-row__id">
          <span className="eyebrow">L3</span>
          <span className="mono model-version">{l3Model?.model_version ?? "l3-small-0.1"}</span>
        </div>
        <div className="model-row__main">
          <h3>{t("variant.modelL3")}</h3>
          <p className="muted">{t("variant.modelL3Sub")}</p>
          <div className="model-row__facts mono">
            <span>{t("variant.l3Rule")}</span>
            {l3Model?.split && <span>{t("variant.l3Split", { v: l3Model.split })}</span>}
            {l3Model?.n_impacts ? <span>{l3Model.n_impacts} impacts</span> : null}
          </div>
          <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="chembl.impacts / models.l3" />
        </div>
        <div className="model-row__score">
          {experiment.length === 0 ? (
            <Missing />
          ) : (
            <>
              <span className="mono score-big">
                {drop.length}
                <em>/{experiment.length}</em>
              </span>
              <span className="mono tiny muted">{t("variant.drop")}</span>
            </>
          )}
        </div>
      </article>

      <div className="model-note">
        <Badge tone="line">{mutation}</Badge>
        <p>{t("variant.modelsNote")}</p>
      </div>
    </div>
  );
}
