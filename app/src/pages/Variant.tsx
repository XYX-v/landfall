import { useEffect, type KeyboardEvent } from "react";
import { navigate, patchParams } from "../lib/url";
import { mutationOf, queryHref } from "../lib/query";
import { lockHref } from "../lib/lock";
import { fmt } from "../lib/format";
import { ErrorBox, Loading, SectionHead, SourceChip, SourceRow, cx } from "../components/ui";
import { TranscriptPicker } from "../components/TranscriptPicker";
import { ProteinTrack } from "../components/ProteinTrack";
import { StructureViewer } from "../components/StructureViewer";
import { PocketsSection } from "../components/PocketsSection";
import { CompoundsSection } from "../components/CompoundsSection";
import { EvidenceSection } from "../components/EvidenceSection";
import { ModelsSection } from "../components/ModelsSection";
import { Tour } from "../components/Tour";
import { ScoreStrip } from "../instrument/ScoreStrip";
import { CoordRail } from "../instrument/CoordRail";
import { StructureMeta } from "../instrument/StructureMeta";
import { VariantHead, VariantIdent } from "../instrument/VariantHead";
import { useVariantSession } from "../instrument/useVariantSession";
import { LandingCompare } from "../components/LandingCompare";
import { VARIANT_SECTIONS, type VariantSection } from "../lib/section";
import { DerivedVariant } from "./Derived";

export function Variant() {
  const s = useVariantSession();
  const { t, q, gene, geneState, queries } = s;

  useEffect(() => {
    if (!s.expandAll || !q || s.tourStep !== null) return;
    const root = document.querySelector(".desk__scroll");
    if (!root) return;
    const obs = new IntersectionObserver(
      (entries) => {
        const hit = entries
          .filter((e) => e.isIntersecting)
          .sort((a, b) => Math.abs(a.boundingClientRect.top) - Math.abs(b.boundingClientRect.top))[0];
        const id = hit?.target.getAttribute("data-section");
        if (id) s.setActive(id as VariantSection);
      },
      { root: getComputedStyle(root).overflowY === "visible" ? null : root, rootMargin: "-10% 0px -65% 0px", threshold: [0.08, 0.25, 0.5] },
    );
    for (const id of VARIANT_SECTIONS) {
      const el = document.getElementById(`panel-${id}`);
      if (el) obs.observe(el);
    }
    return () => obs.disconnect();
  }, [s.expandAll, q?.query, s.tourStep]);

  if (!q && queries.length === 0) {
    return <div className="container page"><Loading /></div>;
  }

  if (!q) {
    if (!s.derived && !s.dataError) return <div className="container page"><Loading /></div>;
    if (s.derived?.ok) return <DerivedVariant res={s.derived} />;
    return <VariantMiss s={s} />;
  }

  if (geneState.error) {
    return (
      <div className="container page">
        <ErrorBox error={geneState.error} />
      </div>
    );
  }

  if (!gene) {
    return (
      <div className="container page">
        <Loading label={`${q.gene} ${mutationOf(q)}`} />
      </div>
    );
  }

  const show = (id: VariantSection) => s.expandAll || s.active === id;

  const go = (id: VariantSection) => {
    s.selectSection(id);
    requestAnimationFrame(() => {
      document.getElementById(`tab-${id}`)?.focus();
      const root = document.querySelector(".desk__scroll") as HTMLElement | null;
      const panel = document.getElementById(`panel-${id}`);
      if (s.expandAll && panel && root && getComputedStyle(root).overflowY !== "visible") {
        const y = panel.getBoundingClientRect().top - root.getBoundingClientRect().top + root.scrollTop - 8;
        root.scrollTo({ top: Math.max(0, y), behavior: "smooth" });
        return;
      }
      if (root && getComputedStyle(root).overflowY === "visible") {
        const tabs = document.querySelector(".desk__tabs") as HTMLElement | null;
        const target = (s.expandAll && panel ? panel : root).getBoundingClientRect().top;
        const edge = (tabs?.getBoundingClientRect().height ?? 0) + (Number.parseFloat(getComputedStyle(tabs ?? root).top) || 0);
        if (s.expandAll || target < edge) window.scrollBy({ top: target - edge, behavior: "auto" });
        return;
      }
      root?.scrollTo({ top: 0 });
    });
  };

  const onTabKey = (e: KeyboardEvent) => {
    const i = VARIANT_SECTIONS.indexOf(s.active);
    if (e.key === "ArrowRight") {
      e.preventDefault();
      go(VARIANT_SECTIONS[(i + 1) % VARIANT_SECTIONS.length]);
    } else if (e.key === "ArrowLeft") {
      e.preventDefault();
      go(VARIANT_SECTIONS[(i - 1 + VARIANT_SECTIONS.length) % VARIANT_SECTIONS.length]);
    } else if (e.key === "Home") {
      e.preventDefault();
      go("overview");
    } else if (e.key === "End") {
      e.preventDefault();
      go("export");
    }
  };

  return (
    <div className="desk desk--stack">
      <aside className="desk__stage" aria-label={t("variant.structureViewer")}>
        {s.structureState.loading ? (
          <Loading />
        ) : (
          <StructureViewer
            structure={s.structureState.data}
            gene={gene}
            pos={s.pos}
            l2Map={s.l2Map}
            mutationLabel={s.aaRef && s.pos !== null ? `p.${s.aaRef}${s.pos}${s.aaAlt ?? ""}` : null}
            neighborPos={s.neighbors10A}
          />
        )}
        <ScoreStrip
          label={t("variant.scoreStrip")}
          items={[
            { label: "L1", value: s.l1ForTranscript === null ? "—" : fmt(s.l1ForTranscript, 3) },
            { label: "AM", value: s.amForTranscript === null ? "—" : fmt(s.amForTranscript, 3) },
            { label: "L2", value: s.l2ForTranscript === null ? "—" : fmt(s.l2ForTranscript, 3) },
            ...(s.pocketDistance?.dist != null ? [{ label: "Å", value: fmt(s.pocketDistance.dist, 2) }] : []),
          ]}
        />
      </aside>
      <div className="desk__report">
        <div className="desk__ident-wrap">
          <nav className="crumb" aria-label="Breadcrumb">
            <a href="#/">Landfall</a>
            <span className="crumb__sep" aria-hidden="true">›</span>
            <a href={`#/gene/${q.gene}`}>{q.gene}</a>
            <span className="crumb__sep" aria-hidden="true">›</span>
            <span>{mutationOf(q)}</span>
          </nav>
          <VariantIdent query={q} maneBadge={s.maneBadge} uniprotConsistent={s.uniprotConsistent} />
        </div>
        <div className="desk__tabs">
          <nav className="ot-jump" role="tablist" aria-label={t("variant.sections")} onKeyDown={onTabKey}>
            {VARIANT_SECTIONS.map((id) => (
              <button
                key={id}
                type="button"
                role="tab"
                id={`tab-${id}`}
                aria-selected={s.active === id}
                aria-controls={`panel-${id}`}
                tabIndex={s.active === id ? 0 : -1}
                className={cx(s.active === id && "is-active")}
                ref={(el) => {
                  // keep the current tab visible in the phone tab row
                  const bar = el?.parentElement;
                  if (!el || !bar || s.active !== id || bar.dataset.at === id) return;
                  bar.dataset.at = id;
                  bar.scrollLeft = el.offsetLeft - (bar.clientWidth - el.offsetWidth) / 2;
                }}
                onClick={() => go(id)}
              >
                <span className="ot-jump__label">{t(`variant.${id}`)}</span>
              </button>
            ))}
          </nav>
          <button
            type="button"
            className={cx("ot-jump__all", s.expandAll && "is-active")}
            onClick={s.toggleExpandAll}
          >
            {s.expandAll ? t("variant.tabs") : t("variant.expandAll")}
          </button>
        </div>
        <div className="desk__scroll">
          <div className="variant-grid">
            <div className="variant-main">
              {show("overview") && (
                <section id="panel-overview" data-section="overview" role="tabpanel" aria-labelledby="tab-overview" className="vsection">
                  <VariantHead
                    query={q}
                    consequence={s.consequence}
                    summary={s.summary}
                    partner={s.partner}
                    transcriptId={s.transcriptId}
                    onTour={s.startTour}
                  />
                  <LandingCompare
                    five={s.landingFive}
                    symbol={gene.symbol}
                    chemblSource={s.impactInfo?.source}
                    chemblField={s.impactInfo?.field}
                  />
                  <TranscriptPicker
                    gene={gene}
                    query={q}
                    transcriptId={s.transcript?.transcript_id ?? s.transcriptId}
                    onChange={(id) => {
                      s.setTid(id);
                      patchParams({ t: id });
                    }}
                  />
                  {!s.consequence && <p className="notice notice--amber">{t("variant.transcriptNoConsequence")}</p>}
                  {s.consequence && !s.consequence.in_cds && <p className="notice notice--amber">{t("variant.transcriptOutOfRange")}</p>}
                  {s.consequence?.so_term === "reference_mismatch" && <p className="notice notice--amber">{t("variant.transcriptRefMismatch")}</p>}
                  {s.transcriptScoresApply && !s.uniprotConsistent && (
                    <p className="notice notice--amber">{t("variant.scoresTranscriptMismatch")}</p>
                  )}
                  <CoordRail query={q} />
                  <SourceRow paths={[{ path: "demo-data/queries.json", field: "consequences[]" }]} />
                </section>
              )}

              {show("position") && (
                <section id="panel-position" data-section="position" role="tabpanel" aria-labelledby="tab-position" className="vsection">
                  <SectionHead
                    title={t("variant.proteinMap")}
                    actions={<span className="mono tiny muted">{gene.uniprot.accession} · {gene.uniprot.length} aa</span>}
                  />
                  <div className="track-frame" data-tour="axis">
                    <ProteinTrack gene={gene} pos={s.pos} l1={s.l1State.data} l2={s.l2State.data} />
                  </div>
                  <div className="domain-list">
                    {gene.uniprot.features
                      .filter((f) => f.type === "Domain" || f.type === "Region" || f.type === "Zinc finger" || f.type === "Repeat")
                      .map((f, i) => (
                        <span className={cx("domain-chip", s.pos !== null && f.begin <= s.pos && f.end >= s.pos && "is-current")} key={i}>
                          <span className="mono">{f.type}</span> {f.description ?? "—"}
                          <span className="mono">{f.begin}–{f.end}</span>
                        </span>
                      ))}
                  </div>
                  <div className="source-foot">
                    <SourceChip path={`demo-data/genes/${gene.symbol}.json`} field="uniprot.features / clinvar / gnomad / alphamissense" />
                    <SourceChip path={`demo-data/scores/l1_${gene.symbol}.json`} field="cells · max per position" />
                    <SourceChip path={`demo-data/scores/l2_${gene.symbol}.json`} field="residues" />
                  </div>
                </section>
              )}

              {show("structure") && (
                <section id="panel-structure" data-section="structure" data-tour="structure" role="tabpanel" aria-labelledby="tab-structure" className="vsection">
                  <SectionHead
                    title={t("variant.structureViewer")}
                    actions={
                      <a className="btn btn--solid btn--tiny" href={lockHref(q.gene, mutationOf(q))}>
                        {t("lock.open")}
                      </a>
                    }
                  />
                  {s.structureState.loading ? (
                    <Loading />
                  ) : (
                    <StructureMeta
                      gene={gene}
                      structure={s.structureState.data}
                      rmsd={s.rmsd}
                      afDb={s.afDb}
                      acc={s.acc}
                      pdbe={s.pdbe}
                      pdbId={s.pdbId}
                    />
                  )}
                </section>
              )}

              {show("pockets") && (
                <section id="panel-pockets" data-section="pockets" role="tabpanel" aria-labelledby="tab-pockets" className="vsection">
                  <SectionHead
                    title={t("variant.pockets")}
                    actions={<span className="mono tiny muted">L2 ranks residues</span>}
                  />
                  <PocketsSection gene={gene} pos={s.pos} meta={s.meta} />
                </section>
              )}

              {show("compounds") && (
                <section id="panel-compounds" data-section="compounds" role="tabpanel" aria-labelledby="tab-compounds" className="vsection">
                  <SectionHead
                    title={t("variant.compounds")}
                    actions={<span className="mono tiny muted">{gene.chembl?.release ?? "ChEMBL"}</span>}
                  />
                  <CompoundsSection gene={gene} query={q} impactInfo={s.impactInfo} />
                </section>
              )}

              {show("evidence") && (
                <section id="panel-evidence" data-section="evidence" role="tabpanel" aria-labelledby="tab-evidence" className="vsection">
                  <SectionHead
                    title={t("variant.evidence")}
                    actions={<span className="mono tiny muted">ClinVar · gnomAD · GTEx · AlphaMissense</span>}
                  />
                  <EvidenceSection gene={gene} query={q} pos={s.pos} transcriptId={s.transcriptId} scoresApply={s.transcriptScoresApply} />
                </section>
              )}

              {show("models") && (
                <section id="panel-models" data-section="models" role="tabpanel" aria-labelledby="tab-models" className="vsection">
                  <SectionHead
                    title={t("variant.models")}
                    actions={<a className="link-arrow" href="#/models">{t("nav.models")}</a>}
                  />
                  <ModelsSection
                    gene={gene}
                    query={q}
                    pos={s.pos}
                    l1Value={s.l1ForTranscript}
                    l1Origin={s.l1Origin}
                    l2Residue={s.transcriptScoresApply ? s.l2Residue : s.l2Residue ? { ...s.l2Residue, p_gbdt: null } : null}
                    l2Total={s.l2State.data}
                    impacts={s.impactInfo?.impacts ?? []}
                  />
                </section>
              )}

              {show("export") && (
                <section id="panel-export" data-section="export" role="tabpanel" aria-labelledby="tab-export" className="vsection">
                  <SectionHead title={t("variant.exportTitle")} />
                  <div className="export-grid">
                    {[
                      { kind: "html" as const, label: t("variant.exportHtml"), ext: ".html", note: "self-contained" },
                      { kind: "json" as const, label: t("variant.exportJson"), ext: ".json", note: "landfall.session.v1" },
                      { kind: "csv" as const, label: t("variant.exportCsv"), ext: ".csv", note: "field, value, source" },
                      { kind: "sh" as const, label: t("variant.exportSh"), ext: ".sh", note: t("export.shNote") },
                    ].map((x) => (
                      <button type="button" className="export-card" key={x.kind} onClick={() => s.doExport(x.kind)}>
                        <span className="export-card__label">{x.label}</span>
                        <span className="mono export-card__ext">{x.ext}</span>
                        <span className="export-card__note">{x.note}</span>
                      </button>
                    ))}
                  </div>
                  <div className="compare-pick">
                    <span className="eyebrow">{t("variant.comparePrompt")}</span>
                    <a className="btn btn--solid btn--tiny" href={`#/compare?left=${q.gene}:${mutationOf(q)}&right=${s.partner.gene}:${s.partner.mut}`}>
                      {s.partner.gene} {s.partner.mut}
                    </a>
                    <select
                      value=""
                      onChange={(e) => {
                        if (e.target.value) navigate(`/compare?left=${q.gene}:${mutationOf(q)}&right=${e.target.value}`);
                      }}
                      aria-label={t("variant.comparePick")}
                    >
                      <option value="">{t("variant.comparePick")}…</option>
                      {s.otherQueries.map((o) => (
                        <option key={o.query} value={`${o.gene}:${mutationOf(o)}`}>
                          {o.gene} {mutationOf(o)}
                        </option>
                      ))}
                    </select>
                  </div>
                </section>
              )}
            </div>
          </div>
        </div>
      </div>
      {s.tourStep !== null && (
        <Tour steps={s.steps} step={s.tourStep} onStep={s.setTourStep} onClose={s.closeTour} />
      )}
    </div>
  );
}

/**
 * Nothing matched. Say which part of the input failed and offer the nearest
 * real thing, instead of a bare "not found".
 */
function VariantMiss({ s }: { s: ReturnType<typeof useVariantSession> }) {
  const { t, derived, symbol, mut, suggestions } = s;
  const reason = derived && !derived.ok ? derived.reason : "no-gene";
  const geneName = derived?.gene?.symbol ?? symbol;

  const headline =
    reason === "wrong-wt"
      ? t("miss.wrongWt", { gene: geneName, pos: String(derived && !derived.ok ? derived.pos ?? "" : ""), given: mut.slice(0, 1), expected: (derived && !derived.ok && derived.expectedWt) || "—" })
      : reason === "out-of-range"
        ? t("miss.outOfRange", { gene: geneName, length: String(derived?.gene?.length ?? "—") })
        : reason === "same-aa"
          ? t("miss.sameAa")
          : reason === "no-sequence"
            ? t("miss.noSequence", { gene: geneName })
          : reason === "no-gene"
            ? t("miss.noGene", { gene: symbol || "—" })
            : t("miss.badFormat");

  return (
    <div className="container page miss-page">
      <nav className="crumb" aria-label="Breadcrumb">
        <a href="#/">Landfall</a>
        {derived?.gene && (
          <>
            <span className="crumb__sep" aria-hidden="true">›</span>
            <a href={`#/gene/${derived.gene.symbol}`}>{derived.gene.symbol}</a>
          </>
        )}
      </nav>
      <h1 className="display miss-page__title">
        {symbol} {mut}
      </h1>
      <p className="lede">{headline}</p>

      {suggestions.length > 0 && (
        <>
          <p className="muted">{t("miss.tryThese")}</p>
          <div className="alt-grid">
            {suggestions.map((sg) => (
              <a key={sg.mutation} className={cx("alt-cell", sg.full && "is-full")} href={`#/v/${sg.symbol}/${sg.mutation}`}>
                <span className="alt-cell__mut mono">{sg.mutation}</span>
                {sg.full && <span className="alt-cell__flag">{t("derived.hasFull")}</span>}
              </a>
            ))}
          </div>
        </>
      )}

      <div className="miss-page__actions">
        {derived?.gene && (
          <a className="btn btn--solid" href={`#/gene/${derived.gene.symbol}`}>
            {t("search.openGene", { gene: derived.gene.symbol })}
          </a>
        )}
        <a className="btn btn--ghost" href="#/search">{t("nav.search")}</a>
      </div>

      {suggestions.length === 0 && s.alts.length > 0 && (
        <div className="chips">
          {s.alts.map((h) => (
            <a className="chip" key={h.query.query} href={queryHref(h.query)}>
              {h.query.query}
            </a>
          ))}
        </div>
      )}
    </div>
  );
}
