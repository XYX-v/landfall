import type { GeneBundle, Pocket } from "../lib/types";
import { useApp } from "../lib/store";
import { fmt, fmtPct } from "../lib/format";
import { Badge, Missing, SourceChip } from "./ui";

function PocketResidues({ pocket, pos }: { pocket: Pocket; pos: number | null }) {
  const residues = pocket.residues ?? [];
  return (
    <div className="pocket-residues">
      {residues.slice(0, 26).map((r, i) => (
        <span
          key={`${r.uniprot_pos}-${i}`}
          className={`residue-chip mono ${pos !== null && r.uniprot_pos === pos ? "is-current" : ""}`}
          title={r.min_dist !== undefined ? `${fmt(r.min_dist, 2)} Å` : undefined}
        >
          {r.comp ?? "?"}
          {r.uniprot_pos ?? "?"}
        </span>
      ))}
      {residues.length > 26 && <span className="residue-chip residue-chip--more mono">+{residues.length - 26}</span>}
    </div>
  );
}

export function PocketsSection({
  gene,
  pos,
  meta,
}: {
  gene: GeneBundle;
  pos: number | null;
  meta: any;
}) {
  const { t } = useApp();
  const xp = gene.structure?.experimental;
  const xpPockets = xp?.pockets?.pockets ?? [];
  const pred = gene.structure?.predicted;
  const recallRows = (meta?.checks?.pocket_recall?.rows ?? []).filter((r: any) => r.symbol === gene.symbol);

  const distanceFor = (p: Pocket) =>
    p.mutation && pos !== null && p.mutation.uniprot_pos === pos ? p.mutation : null;

  return (
    <div className="pockets" data-tour="pockets">
      <div className="pocket-split">
        <article className="pocket-col">
          <div className="pocket-col__head">
            <div>
              <span className="eyebrow">{t("variant.pocketExperimental")}</span>
              <p className="muted tiny">{t("variant.pocketExperimentalSub")}</p>
            </div>
            <Badge tone="accent">{xp?.pdb_id ?? "—"}</Badge>
          </div>
          {xpPockets.length === 0 ? (
            <p className="empty-line">{t("variant.pocketNone")}</p>
          ) : (
            <div className="pocket-list">
              {xpPockets.map((p, i) => {
                const dist = distanceFor(p);
                return (
                  <div className="pocket-card" key={`${p.comp_id}-${i}`}>
                    <div className="pocket-card__top">
                      <span className="pocket-card__comp mono">{p.comp_id}</span>
                      <span className="pocket-card__name">{p.name ?? "ligand"}</span>
                      <span className="mono tiny muted">
                        {p.n_ligand_atoms ?? 0} atoms · {p.n_residues ?? 0} res
                      </span>
                    </div>
                    <div className="pocket-card__dist">
                      <span className="eyebrow">{t("variant.pocketDistance")}</span>
                      {dist ? (
                        <>
                          <span className="mono pocket-dist">{fmt(dist.min_dist_to_ligand, 2)} Å</span>
                          <Badge tone={dist.in_pocket ? "bad" : "line"}>{dist.in_pocket ? t("variant.pocketIn") : t("variant.pocketOut")}</Badge>
                        </>
                      ) : (
                        <span className="muted tiny">
                          {gene.chembl?.mutation && /^[A-Z]\d+[A-Z*]$/i.test(gene.chembl.mutation)
                            ? t("variant.pocketDistanceNa", { mut: gene.chembl.mutation })
                            : t("variant.pocketDistanceOther")}
                        </span>
                      )}
                    </div>
                    <PocketResidues pocket={p} pos={pos} />
                  </div>
                );
              })}
            </div>
          )}
          <div className="source-foot">
            <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="structure.experimental.pockets" />
            <SourceChip path="results/experimental_pockets.json" />
          </div>
        </article>

        <article className="pocket-col">
          <div className="pocket-col__head">
            <div>
              <span className="eyebrow">{t("variant.pocketPredicted")}</span>
              <p className="muted tiny">{t("variant.pocketPredictedTools")}</p>
            </div>
            <span className="mono tiny muted">{pred?.model ?? "AF"}</span>
          </div>
          <div className="pred-grid">
            {[
              { key: "fpocket", label: "fpocket", data: pred?.fpocket, tone: "amber" as const },
              { key: "p2rank", label: "P2Rank", data: pred?.p2rank, tone: "blue" as const },
              { key: "landfall", label: "Landfall L2", data: pred?.landfall, tone: "violet" as const },
            ].map((x) => {
              const list = x.data?.pockets ?? [];
              const top = list[0];
              return (
                <div className={`pred-card pred-card--${x.tone}`} key={x.key}>
                  <div className="pred-card__top">
                    <strong>{x.label}</strong>
                    <span className="mono tiny">{x.data?.status ?? "—"}</span>
                  </div>
                  <div className="pred-card__n mono">
                    {x.data?.n_pockets ?? list.length}
                    <span> pockets</span>
                  </div>
                  {top ? (
                    <div className="pred-card__meta mono tiny">
                      {(x.data as { model_version?: string | null } | undefined)?.model_version && (
                        <span>{(x.data as { model_version?: string | null }).model_version}</span>
                      )}
                      <span>top score {fmt(top.score, 3)}</span>
                      <span>{top.n_residues ?? 0} res</span>
                      {top.volume ? <span>{fmt(top.volume, 0)} Å³</span> : null}
                    </div>
                  ) : (
                    <p className="tiny muted">
                      {x.key === "fpocket" ? t("variant.pocketFpNone") : x.key === "p2rank" ? t("variant.pocketP2None") : t("variant.pocketLandfallNone")}
                    </p>
                  )}
                </div>
              );
            })}
          </div>
          <p className="notice notice--violet">
            <strong>{t("variant.pocketLandfall")}:</strong> {t("variant.pocketLandfallNote")}
          </p>
          <div className="pocket-recall">
            <span className="eyebrow">{t("variant.pocketRecall")}</span>
            {meta?.l2?.pocket ? (
              <dl className="pocket-recall__grid">
                <div>
                  <dt>{t("variant.pocketRecallResidue")}</dt>
                  <dd className="mono">{fmt(meta.l2.pocket.mean_residue_recall, 3)}</dd>
                </div>
                <div>
                  <dt>{t("variant.pocketRecallTop20")}</dt>
                  <dd className="mono">{fmt(meta.l2.pocket.mean_top20_hit, 3)}</dd>
                </div>
                <div>
                  <dt>{t("variant.pocketRecallCentre")}</dt>
                  <dd className="mono is-bad">{fmt(meta.l2.pocket.mean_center_hit_4A, 3)}</dd>
                </div>
              </dl>
            ) : (
              <Missing />
            )}
            <p className="muted tiny">{t("variant.pocketCaveat")}</p>
            <SourceChip path="results/l2_pocket_summary.json" field="landfall_pocket_on_frozen_test" />
          </div>
          {recallRows.length > 0 && (
            <div className="drug-recall">
              <span className="eyebrow">pocket_recall_drugs</span>
              {recallRows.map((r: any) => (
                <div className="drug-recall__row mono tiny" key={`${r.label}-${r.pdb_id}`}>
                  <span>{r.label}</span>
                  <span>L2 {fmtPct(r.landfall_recall, 1)}</span>
                  <span>fpocket {fmtPct(r.fpocket_recall, 1)}</span>
                  <span>P2Rank {fmtPct(r.p2rank_recall, 1)}</span>
                </div>
              ))}
              <SourceChip path="results/pocket_recall_drugs.json" />
            </div>
          )}
        </article>
      </div>
    </div>
  );
}
