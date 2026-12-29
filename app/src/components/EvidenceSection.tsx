import type { GeneBundle, QueryRecord } from "../lib/types";
import { useApp } from "../lib/store";
import { amClass, clnsig, fmt, fmtAf, fmtInt } from "../lib/format";
import { TissueBars } from "./Charts";
import { SaturationMap } from "./SaturationMap";
import { Badge, Missing, SourceChip } from "./ui";

export function EvidenceSection({
  gene,
  query,
  pos,
  transcriptId,
  scoresApply = true,
}: {
  gene: GeneBundle;
  query: QueryRecord;
  pos: number | null;
  transcriptId: string;
  scoresApply?: boolean;
}) {
  const { t, lang, meta } = useApp();
  const clinvar = query.clinvar_at_site ?? [];
  const site = query.gnomad_at_site;
  const counts = site?.chosen === "genome" ? site.genome : site?.exome ?? site?.genome ?? null;
  const populations = counts?.populations ?? [];
  const constraint = gene.gnomad?.constraint;
  const isoform = gene.gtex?.isoforms?.transcripts?.find((x) => x.transcript_id === transcriptId);
  const amSite = query.alphamissense_at_site;
  const amStrip = gene.alphamissense?.strip?.find((x) => x.protein_pos === pos);
  const amValue =
    amSite?.found && amSite.protein_pos === pos
      ? { value: amSite.am_pathogenicity ?? null, klass: amSite.am_class ?? null, variant: amSite.protein_variant ?? null, exact: true }
      : amStrip && pos !== null
        ? { value: amStrip.am_pathogenicity ?? null, klass: amStrip.am_class ?? null, variant: amStrip.protein_variant ?? null, exact: false }
        : null;

  return (
    <div className="evidence" data-tour="evidence">
      <div className="evidence__grid">
        <article className="evidence-card">
          <div className="evidence-card__head">
            <span className="eyebrow">{t("variant.clinvar")}</span>
            <span className="mono tiny muted">
              {t("variant.clinvarGene")}: {fmtInt(gene.clinvar?.n_records_in_geneinfo)}
            </span>
          </div>
          {clinvar.length === 0 ? (
            <p className="empty-line">{t("variant.clinvarNone")}</p>
          ) : (
            <div className="clinvar-list">
              {clinvar.map((c) => (
                <div className="clinvar-row" key={`${c.clinvar_id}-${c.pos}`}>
                  <div>
                    <span className="mono clinvar-id">VCV{c.clinvar_id}</span>
                    <Badge tone={(c.clnsig ?? "").toLowerCase().includes("pathogenic") ? "bad" : "teal"}>
                      {clnsig(c.clnsig, lang)}
                    </Badge>
                  </div>
                  <div className="stars" aria-label={`${c.stars ?? 0} ${t("common.stars")}`}>
                    <span className="mono tiny stars__n">{c.stars ?? "—"}</span>
                    {Array.from({ length: 4 }).map((_, i) => (
                      <span key={i} className={i < (c.stars ?? 0) ? "on" : "off"} aria-hidden="true">★</span>
                    ))}
                  </div>
                  <span className="mono tiny">
                    {gene.gene?.chrom ? `chr${gene.gene.chrom.replace(/^chr/i, "")}:${c.pos}` : c.pos} {c.ref}&gt;{c.alt}
                  </span>
                </div>
              ))}
            </div>
          )}
          <SourceChip path="demo-data/queries.json" field={`clinvar_at_site · ${query.query}`} />
        </article>

        <article className="evidence-card">
          <div className="evidence-card__head">
            <span className="eyebrow">{t("variant.gnomad")}</span>
            <span className="mono tiny muted">{gene.gnomad?.dataset ?? "gnomAD"}</span>
          </div>
          {!site?.found || !counts ? (
            <p className="empty-line">{t("variant.gnomadNone")}</p>
          ) : (
            <div className="gnomad-main">
              <div className="gnomad-af">
                <span className="mono big-af">{fmtAf(counts.af)}</span>
                <span className="mono tiny muted">
                  AC {fmtInt(counts.ac)} / AN {fmtInt(counts.an)}
                </span>
              </div>
              {populations.length > 0 && (
                <div className="pop-table">
                  <div className="pop-head mono">
                    <span>{t("variant.gnomadPop")}</span>
                    <span>AF</span>
                  </div>
                  {populations.slice(0, 8).map((p) => (
                    <div className="pop-row" key={p.id}>
                      <span className="mono">{p.id}</span>
                      <span className="mono">{fmtAf(p.af)}</span>
                    </div>
                  ))}
                </div>
              )}
            </div>
          )}
          {constraint?.found && (
            <div className="constraint">
              <span className="eyebrow">{t("variant.gnomadConstraint")}</span>
              <div className="constraint__row mono">
                <span>LOEUF {fmt(constraint.oe_lof_upper, 3)}</span>
                <span>pLI {fmt(constraint.pLI, 3)}</span>
                <span>mis_z {fmt(constraint.mis_z, 2)}</span>
              </div>
            </div>
          )}
          <SourceChip path="demo-data/queries.json" field={`gnomad_at_site · ${query.query}`} />
        </article>
      </div>

      <div className="gtex-block">
        <div className="gtex-head">
          <div>
            <span className="eyebrow">{t("variant.gtex")}</span>
            <p className="muted tiny">{t("variant.gtexSub")}</p>
          </div>
          <span className="mono tiny">
            {gene.gtex?.description ?? "GTEx v8"} · {gene.gtex?.tissues?.length ?? 0} {t("unit.tissues")}
          </span>
        </div>
        <div className="gtex-cols">
          <div>
            <span className="eyebrow">{t("variant.gtexGene")}</span>
            <TissueBars tissues={gene.gtex?.tissues ?? []} limit={10} />
          </div>
          <div>
            <span className="eyebrow">{t("variant.gtexIsoform")}</span>
            {isoform?.found && isoform.tissues?.length ? (
              <>
                <p className="mono tiny muted">
                  {isoform.gtex_id} · {isoform.n_samples ?? "—"} samples
                </p>
                <TissueBars tissues={isoform.tissues} limit={8} />
              </>
            ) : (
              <p className="empty-line">{t("variant.gtexNone")}</p>
            )}
          </div>
        </div>
        <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="gtex.tissues / gtex.isoforms" />
      </div>

      <div className="am-block">
        <div className="am-head">
          <div>
            <span className="eyebrow">{t("variant.am")}</span>
            <p className="muted tiny">{t("variant.amSub")}</p>
          </div>
          {amValue && (
            <div className="am-score">
              <span className="mono am-score__value">{fmt(amValue.value, 4)}</span>
              <Badge tone={(amValue.klass ?? "").includes("pathogenic") ? "bad" : "teal"}>
                {amClass(amValue.klass, lang)}
              </Badge>
              <span className="mono tiny">{amValue.variant ?? "—"}</span>
              {!amValue.exact && <span className="mono tiny muted">{t("variant.amPosition")}</span>}
            </div>
          )}
        </div>
        <SaturationMap gene={gene} pos={pos} alt={query.consequences.find((c) => c.transcript_id === transcriptId)?.aa_alt ?? null} />
        {!scoresApply && <p className="notice notice--amber">{t("variant.scoresTranscriptMismatch")}</p>}
        <div className="source-foot">
          <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="alphamissense.saturation / at_query" />
          <SourceChip path="results/alphamissense_saturation.json" />
          <span className="mono tiny muted">
            {gene.alphamissense?.n_snv ? `${fmtInt(gene.alphamissense.n_snv)} SNVs · ` : ""}
            {gene.alphamissense?.source ?? "AlphaMissense_hg38.tsv.gz"} · CC BY 4.0
          </span>
        </div>
      </div>

      <p className="footnote">{t("variant.evidenceNote")}</p>
      {meta?.dataset?.l2_panel?.n_missing ? (
        <p className="footnote mono">
          {t("variant.l2PanelCov", { ok: meta.dataset.l2_panel.n_covered, missing: meta.dataset.l2_panel.n_missing })} —{" "}
          <SourceChip path="results/panel_l2_evo_precompute.json" field="n_covered / n_missing" />
        </p>
      ) : null}
    </div>
  );
}
