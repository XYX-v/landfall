import { CopyButton } from "../components/ui";
import { clnsigShort, fmtStars } from "../lib/format";
import { mutationOf } from "../lib/query";
import { lockHref } from "../lib/lock";
import { useApp } from "../lib/store";
import type { Consequence, QueryRecord } from "../lib/types";

export function VariantIdent({
  query,
  maneBadge,
  uniprotConsistent,
}: {
  query: QueryRecord;
  maneBadge?: boolean;
  uniprotConsistent: boolean;
}) {
  const { t, lang } = useApp();
  const cv = query.clinvar_at_site?.[0];
  const mut = mutationOf(query);
  const meta = [
    maneBadge ? t("variant.mane") : null,
    uniprotConsistent ? t("variant.matchesUniprot") : t("variant.mismatchUniprot"),
    cv ? `ClinVar ${clnsigShort(cv.clnsig, lang)} · ${fmtStars(cv.stars)}` : null,
  ].filter(Boolean);
  return (
    <div className="desk__ident">
      <h1 className="variant-title display">
        <span className="variant-title__gene">{query.gene}</span>{" "}
        <span className="variant-title__mut mono">{mut}</span>
      </h1>
      <p className="desk__ident-meta">{meta.join(" · ")}</p>
    </div>
  );
}

export function VariantHead({
  query,
  consequence,
  summary,
  partner,
  transcriptId,
  onTour,
}: {
  query: QueryRecord;
  consequence: Consequence | null;
  summary: string;
  partner: { gene: string; mut: string };
  transcriptId: string;
  onTour: () => void;
}) {
  const { t } = useApp();
  const cv = query.clinvar_at_site?.[0];
  const mut = mutationOf(query);
  return (
    <header className="variant-head variant-head--lede">
      <div className="variant-head__main">
        <div className="id-chips">
          {consequence?.hgvs_c && <CopyButton value={consequence.hgvs_c} label={consequence.hgvs_c} />}
          {consequence?.hgvs_p && <CopyButton value={consequence.hgvs_p} label={consequence.hgvs_p} />}
          {cv?.clinvar_id && <CopyButton value={cv.clinvar_id} label={`ClinVar ${cv.clinvar_id}`} />}
          {query.gnomad_at_site?.variant_id && (
            <CopyButton value={query.gnomad_at_site.variant_id} label={query.gnomad_at_site.variant_id} />
          )}
        </div>
        <p className="variant-summary lede">{summary}</p>
        <div className="variant-actions">
          <a
            className="btn btn--solid"
            href={`#/compare?left=${query.gene}:${mut}&right=${partner.gene}:${partner.mut}`}
          >
            {t("variant.compareWith", { gene: partner.gene, mut: partner.mut })}
          </a>
          <a className="btn btn--solid" href={lockHref(query.gene, mut)}>
            {t("lock.open")}
          </a>
          <button type="button" className="btn btn--ghost" onClick={onTour}>
            {t("variant.tour")}
          </button>
          <CopyButton
            value={`${window.location.origin}${window.location.pathname}#/v/${query.gene}/${mut}?t=${transcriptId}`}
            label={t("action.copyLink")}
          />
        </div>
      </div>
    </header>
  );
}
