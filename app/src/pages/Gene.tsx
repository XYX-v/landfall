import { useMemo, useState } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { useGene, useL1, useL2 } from "../lib/data";
import { activeConsequence, geneQueries, mutationOf, queryHref } from "../lib/query";
import { fmt, fmtInt, fmtStars } from "../lib/format";
import { ErrorBox, Loading, SourceChip } from "../components/ui";
import { HeroTrace } from "../components/HeroTrace";
import { AtlasList } from "../atlas/AtlasList";
import { groupQueries } from "../atlas/group";
import { ScoreStrip } from "../instrument/ScoreStrip";
import { ProteinTrack } from "../components/ProteinTrack";

export function GenePage() {
  const route = useRoute();
  const { t, lang, index, queries } = useApp();
  const symbol = (route.segments[1] ?? "").toUpperCase();
  const known = !!index?.genes.includes(symbol);
  const geneState = useGene(known ? symbol : null);
  const l1State = useL1(known ? symbol : null);
  const l2State = useL2(known ? symbol : null);
  const gene = geneState.data;
  const rows = useMemo(() => geneQueries(queries, symbol), [queries, symbol]);
  const [sel, setSel] = useState(0);
  const preview = rows[Math.min(sel, Math.max(0, rows.length - 1))] ?? null;
  const groups = useMemo(() => groupQueries(rows), [rows]);

  if (!index) return <div className="container page"><Loading /></div>;

  if (!known) {
    return (
      <div className="desk desk--atlas">
        <aside className="desk__stage" />
        <div className="desk__report atlas-report">
          <h1 className="atlas-title display">{symbol || t("gene.title")}</h1>
          <p className="atlas-sub muted">{t("gene.notFound")}</p>
          <a className="btn btn--solid" href="#/">{t("gene.back")}</a>
        </div>
      </div>
    );
  }

  if (geneState.error) return <div className="container page"><ErrorBox error={geneState.error} /></div>;
  if (!gene) return <div className="container page"><Loading label={symbol} /></div>;

  const mut = preview ? mutationOf(preview) : "";
  const pos = preview ? (activeConsequence(preview)?.protein_pos ?? preview.parsed.aa_pos ?? null) : null;
  const am = preview?.alphamissense_at_site?.am_pathogenicity ?? null;
  const cv = preview?.clinvar_at_site?.[0] ?? null;
  const l1 = pos === null ? null : l1State.data?.cells.find((x) => x.pos === pos && x.alt === preview?.parsed.aa_alt)?.p_gbdt ?? null;
  const l2 = pos === null ? null : l2State.data?.residues.find((x) => x.pos === pos)?.p_gbdt ?? null;
  const partner = rows.length >= 2 ? `${gene.symbol}:${mutationOf(rows[1])}` : null;
  const domains = (gene.uniprot?.features ?? []).filter((f) => f.type === "Domain" || f.type === "domain");
  const domainNames = domains
    .map((f) => f.description || `${f.begin}–${f.end}`)
    .filter(Boolean)
    .slice(0, 4);
  const pdb = gene.structure?.experimental?.pdb_id ?? null;
  const afOk = gene.structure?.alphafold?.ok === true;
  const structureKey = pdb && afOk ? "gene.structureYes" : afOk ? "gene.structureAfOnly" : pdb ? "gene.structureXpOnly" : "gene.structureNo";
  const clinvarN = gene.clinvar?.n_snv_mapped_to_active_isoform ?? gene.clinvar?.lollipops?.length ?? 0;
  const l1N = l1State.data?.cells?.length ?? 0;
  const l2N = l2State.data?.residues?.length ?? 0;
  const drugs = [...new Set((gene.chembl?.impacts ?? []).map((i) => i.pref_name || i.chembl_id).filter(Boolean))] as string[];

  return (
    <div className="desk desk--atlas">
      <aside className="desk__stage" aria-label={gene.symbol}>
        <HeroTrace
          key={preview?.query ?? gene.symbol}
          symbol={gene.symbol}
          pos={pos ?? 1}
          mutation={mut || gene.symbol}
          fill
          showPin={!!preview && pos !== null}
        />
        <ScoreStrip
          label={t("variant.scoreStrip")}
          items={[
            ...(l1 !== null ? [{ label: "L1", value: fmt(l1, 3) }] : []),
            ...(am !== null ? [{ label: "AM", value: fmt(am, 3) }] : []),
            ...(l2 !== null ? [{ label: "L2", value: fmt(l2, 3) }] : []),
            ...(cv ? [{ label: "ClinVar", value: fmtStars(cv.stars) }] : []),
          ]}
        />
      </aside>
      <div className="desk__report atlas-report">
        <nav className="crumb" aria-label="Breadcrumb">
          <a href="#/">Landfall</a>
          <span className="crumb__sep" aria-hidden="true">›</span>
          <span>{gene.symbol}</span>
        </nav>
        <h1 className="atlas-title display">{gene.symbol}</h1>
        <p className="atlas-sub muted">
          {gene.uniprot.accession} · {gene.uniprot.length} aa · {t("gene.nRecords", { n: rows.length })}
        </p>
        <dl className="gene-overview">
          <div>
            <dt>{t("gene.structure")}</dt>
            <dd>
              {t(structureKey)}{pdb ? ` · ${pdb}` : ""}
              <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="structure" />
            </dd>
          </div>
          <div>
            <dt>{t("gene.domains")}</dt>
            <dd>
              <span className="mono">{fmtInt(domains.length)}</span>
              {domainNames.length > 0 && <span className="gene-domain-names">{domainNames.join(" · ")}</span>}
              <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="uniprot.features" />
            </dd>
          </div>
          <div>
            <dt>{t("gene.colClinvar")}</dt>
            <dd>
              <span className="mono">{fmtInt(clinvarN)}</span>
              <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="clinvar" />
            </dd>
          </div>
          <div>
            <dt>{t("gene.coverage")}</dt>
            <dd>
              <span className="mono">
                L1 {fmtInt(l1N)}{l1State.data?.model_version ? ` · ${l1State.data.model_version}` : ""} · L2 {fmtInt(l2N)}
                {l2State.data?.model_version ? ` · ${l2State.data.model_version}` : ""}
              </span>
              <SourceChip path={`demo-data/scores/l1_${gene.symbol}.json`} field="n / model_version" />
              <SourceChip path={`demo-data/scores/l2_${gene.symbol}.json`} field="n / model_version" />
            </dd>
          </div>
        </dl>
        <p className="atlas-sub gene-actions">
          <a className="btn btn--ghost btn--tiny" href={`#/graph?gene=${gene.symbol}`}>
            {t("gene.openGraph")}
          </a>
          {drugs.slice(0, 3).map((name) => (
            <a key={name} className="btn btn--ghost btn--tiny" href={`#/drug/${encodeURIComponent(name)}`}>
              {name}
            </a>
          ))}
        </p>
        {partner && (
          <p className="atlas-sub">
            <a className="btn btn--ghost btn--tiny" href={`#/compare?left=${gene.symbol}:${mutationOf(rows[0])}&right=${partner}`}>
              {t("gene.compare")}
            </a>
          </p>
        )}
        {rows.length > 0 ? (
          <AtlasList groups={groups} flat={rows} grouped sel={sel} lang={lang} onHover={setSel} />
        ) : (
          <div className="atlas-empty">
            <p>{t("gene.noVariants")}</p>
            <p className="muted tiny">{t("gene.noVariantsHint")}</p>
            <div className="track-frame">
              <ProteinTrack gene={gene} pos={null} l1={l1State.data} l2={l2State.data} />
            </div>
            <a className="btn btn--solid" href="#/">{t("gene.back")}</a>
          </div>
        )}
      </div>
    </div>
  );
}
