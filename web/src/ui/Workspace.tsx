import { useEffect, useState } from "react";
import { buildSession, downloadSession } from "../data/sessionExport";
import {
  chemblActivities,
  chemblImpacts,
  chemblPairs,
  formatChemblImpact,
  queryMutation,
  coordFromHit,
  experimentalPockets,
  pocketsForSource,
  findQuery,
  amAtSite,
  formatAf,
  formatAmScore,
  formatAuroc,
  formatL1Query,
  formatChemblActivity,
  queryBindingKind,
  formatGnomadFilter,
  gnomadChosen,
  gnomadStripSite,
  formatIsoformMetric,
  formatSiftsConcordance,
  formatVepCodingConcordance,
  formatVepConcordance,
  groupedIsoformTissues,
  groupedTissues,
  isoformRow,
  isoformUsage,
  primaryHit,
  structureLock,
  topTissues,
  transcriptOf,
} from "../data/select";
import { copy, LANDING_ENTRIES, MORE_ENTRIES } from "../i18n";
import type { Consequence, DemoBundle, GeneBundle } from "../data/types";
import {
  activeDemoQuery,
  activeGeneBundle,
  useWorkspace,
  type DrawerTab,
  type EvidenceTab,
  type Layout,
  type PendingVariant,
} from "../store/workspace";
import { readOnboarded, writeOnboarded } from "./Onboarding";
import { Tip } from "./Tip";
import { AncestryBars, CompoundTable, EvidenceMetrics, GtexHeatmap, ProteinStrip, SaturationHeatmap, StructureView, TranscriptTrack } from "./views";

const EVIDENCE: EvidenceTab[] = ["clinvar", "gnomad", "am", "chembl", "gtex", "eval"];
const DRAWERS: DrawerTab[] = ["compare", "timeline", "export", "log"];

export function Workspace() {
  const t = copy[useWorkspace((s) => s.lang)];
  const layout = useWorkspace((s) => s.layout);
  const pinned = useWorkspace((s) => s.pinned);
  const demo = useWorkspace((s) => s.demo);
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const selectedIsoform = useWorkspace((s) => s.selectedIsoform);
  const evidenceTab = useWorkspace((s) => s.evidenceTab);
  const drawerTab = useWorkspace((s) => s.drawerTab);
  const pinQuery = useWorkspace((s) => s.pinQuery);
  const addCandidate = useWorkspace((s) => s.addCandidate);
  const candidates = useWorkspace((s) => s.candidates);
  const setActiveQuery = useWorkspace((s) => s.setActiveQuery);
  const setSelectedIsoform = useWorkspace((s) => s.setSelectedIsoform);
  const setEvidenceTab = useWorkspace((s) => s.setEvidenceTab);
  const setDrawerTab = useWorkspace((s) => s.setDrawerTab);
  const demoStatus = useWorkspace((s) => s.demoStatus);
  const timeline = useWorkspace((s) => s.timeline);
  const focusPos = useWorkspace((s) => s.focusPos);
  const setFocusPos = useWorkspace((s) => s.setFocusPos);
  const poseNote = useWorkspace((s) => s.poseNote);
  const setPoseNote = useWorkspace((s) => s.setPoseNote);
  const query = useWorkspace((s) => s.query);
  const setQuery = useWorkspace((s) => s.setQuery);
  const exploreStep = useWorkspace((s) => s.exploreStep);
  const setExploreStep = useWorkspace((s) => s.setExploreStep);
  const sheetOpen = useWorkspace((s) => s.sheetOpen);
  const setSheetOpen = useWorkspace((s) => s.setSheetOpen);
  const setGuideOpen = useWorkspace((s) => s.setGuideOpen);

  const queryDoc = activeDemoQuery({ demo, activeQuery });
  const gene = activeGeneBundle({ demo, activeQuery });
  const tx = transcriptOf(gene, selectedIsoform ?? queryDoc?.active_transcript_id);
  const hit = primaryHit(queryDoc, tx?.transcript_id);
  const lock =
    coordFromHit(hit, gene?.uniprot.accession, structureLock(gene, hit?.protein_pos) ?? queryDoc?.coord_lock?.structure) ??
    (tx?.transcript_id === queryDoc?.active_transcript_id ? queryDoc?.coord_lock : null);
  const tissues = topTissues(gene);
  const pocketSource = useWorkspace((s) => s.pocketSource);
  const setPocketSource = useWorkspace((s) => s.setPocketSource);
  const pockets = pocketsForSource(gene, pocketSource);
  const expPockets = experimentalPockets(gene);
  const pocketResidues = (pockets[0]?.residues ?? [])
    .map((row) =>
      pocketSource === "experimental" ? (row.auth_seq_id ?? row.label_seq_id ?? row.uniprot_pos) : row.uniprot_pos,
    )
    .filter((pos): pos is number => pos != null);
  const l1Neighbors = gene?.models?.l1?.at_query?.neighbors_10A ?? [];
  const highlightL1 = evidenceTab === "eval" && l1Neighbors.length > 0;
  const molResidue = focusPos ?? hit?.protein_pos ?? undefined;
  const molResidues = highlightL1 ? l1Neighbors : pocketResidues.length ? pocketResidues : undefined;
  const mutation = queryMutation(activeQuery);
  const emptyStage = !activeQuery;
  const mutLabel =
    hit?.aa_ref && hit.protein_pos != null && hit.aa_alt
      ? `${hit.aa_ref}${hit.protein_pos}${hit.aa_alt}`
      : mutation
        ? mutation
        : molResidue != null
          ? `p.${molResidue}`
          : null;
  const pocketColor =
    pocketSource === "p2rank" ? "#b197fc" : pocketSource === "fpocket" ? "#3bc9db" : pocketSource === "landfall" ? "#ff8c69" : "#fab005";
  const molColor = highlightL1 ? "#fa5252" : pocketColor;
  const activities = chemblActivities(gene);
  const pairs = chemblPairs(gene);
  const impacts = chemblImpacts(gene, mutation);
  const [chemIndex, setChemIndex] = useState<number | null>(null);
  const [hint, setHint] = useState(() => !readOnboarded());
  const impactLabels = {
    experiment: t.l3Experiment,
    prediction: t.l3Prediction,
    drop: t.l3Drop,
    hold: t.l3Hold,
  };
  const chemRows = impacts.length
    ? impacts.slice(0, 12).map((row) => formatChemblImpact(row, impactLabels))
    : activities.slice(0, 12).map(formatChemblActivity);
  const chemKinds = impacts.length ? impacts.slice(0, 12).map((row) => row.source) : undefined;
  const chemCols = impacts.length
    ? [t.colCompound, t.colChembl, t.colType, t.colWtMut, t.colDelta, t.colImpact]
    : [t.colCompound, t.colChembl, t.colType, t.colActivity, t.colAssay, t.colEvidence];
  const site = queryDoc?.clinvar_at_site?.[0];
  const gnomad = gnomadChosen(queryDoc);
  const gnomadAf = formatAf(gnomad?.af);
  const amSite = amAtSite(queryDoc, gene);
  const amScore = formatAmScore(amSite?.am_pathogenicity);
  const gnomadSite = gnomadStripSite(gene, queryDoc?.gnomad_at_site?.variant_id);
  const gnomadFilter = formatGnomadFilter(gnomad, queryDoc?.gnomad_at_site?.found);
  const isoformId = selectedIsoform ?? tx?.transcript_id;
  const isoGtex = isoformRow(gene, isoformId);
  const isoformGroups = groupedIsoformTissues(gene, isoformId);
  const gtexGroups = isoformGroups.length ? isoformGroups : groupedTissues(gene);
  const gtexTopTissue = gtexGroups[0]?.tissues[0]?.tissue;
  const gtexUsage = isoformUsage(gene, gtexTopTissue);
  const isoforms = queryDoc?.consequences
    ? [...new Map((queryDoc.consequences ?? []).map((c) => [c.transcript_id, c])).values()]
    : [];
  const domain =
    gene?.uniprot.features.find(
      (f) =>
        (f.type === "Domain" || f.type === "Region") &&
        hit?.protein_pos != null &&
        f.begin <= hit.protein_pos &&
        f.end >= hit.protein_pos,
    )?.description ?? null;
  const ligandDist = expPockets[0]?.mutation?.min_dist_to_ligand;
  const hgvs = hit?.hgvs_p ?? queryDoc?.query ?? t.identityEmpty;
  const binding = queryBindingKind(gene);

  const evidenceLabel: Record<EvidenceTab, string> = {
    clinvar: t.tabClinvar,
    gnomad: t.tabGnomad,
    am: t.tabAm,
    chembl: t.tabChembl,
    gtex: t.tabGtex,
    eval: t.tabEval,
  };
  const drawerLabel: Record<DrawerTab, string> = {
    compare: t.compare,
    timeline: t.timeline,
    export: t.export,
    log: t.log,
  };
  const drawerEmpty: Record<DrawerTab, string> = {
    compare: t.emptyCompare,
    timeline: t.emptyTimeline,
    export: t.emptyExport,
    log: t.emptyLog,
  };

  const dismissHint = () => {
    writeOnboarded();
    setHint(false);
  };

  return (
    <div
      className="explore"
      data-testid="explore-page"
      data-empty={emptyStage || undefined}
      data-loading={demoStatus === "loading" || undefined}
      data-demo={demoStatus}
      data-step={exploreStep}
    >
      <section className="explore-summary" data-focus={exploreStep === 1 || undefined}>
        <p className="look-here">{t.lookHereSummary}</p>
        <div className="summary-line" data-testid="mutation-identity" title={activeQuery ?? t.identityEmpty}>
          <strong>{activeQuery ?? t.identityEmpty}</strong>
          {hgvs && hgvs !== activeQuery ? <span className="summary-hgvs">{hgvs}</span> : null}
          {domain ? <span>{domain}</span> : null}
          {ligandDist != null ? <span>{ligandDist} Å</span> : null}
          {binding !== "none" ? (
            <span data-testid="binding-badge">{binding === "experimental" ? t.pocketExperimentalSite : t.pocketPredicted}</span>
          ) : null}
        </div>
        <div className="hud-coords coord-lock" data-testid="coord-lock">
          <div className="coord" title={t.coordGenomeTip}>
            <dt>{t.genome}</dt>
            <dd data-testid="coord-genome">
              <span key={lock?.genome ?? "empty"} className="coord-value">
                {lock?.genome ?? t.lockEmpty}
              </span>
            </dd>
          </div>
          <div className="coord" title={t.coordCdnaTip}>
            <dt>{t.cdna}</dt>
            <dd data-testid="coord-cdna">
              <span key={lock?.cdna ?? "empty"} className="coord-value">
                {lock?.cdna ?? t.lockEmpty}
              </span>
            </dd>
          </div>
          <div className="coord" title={t.coordUniprotTip}>
            <dt>{t.uniprot}</dt>
            <dd data-testid="coord-uniprot">
              <span key={lock?.uniprot ?? "empty"} className="coord-value">
                {lock?.uniprot ?? t.lockEmpty}
              </span>
            </dd>
          </div>
          <div className="coord" title={t.coordStructureTip}>
            <dt>{t.structure}</dt>
            <dd data-testid="coord-structure">
              <span key={lock?.structure ?? "empty"} className="coord-value">
                {lock?.structure ?? t.lockEmpty}
              </span>
            </dd>
          </div>
        </div>
        <div className="pin-row">
          {pinned.map((v) => (
            <button key={v.query} className="chip" type="button" aria-pressed={activeQuery === v.query} onClick={() => setActiveQuery(v.query)}>
              {v.query}
              <small>
                {v.status === "resolved" ? t.resolvedParse : v.status === "unresolved" ? t.unresolvedParse : t.pendingParse}
              </small>
            </button>
          ))}
          <ul className="pending pin-candidates" data-testid="candidate-list">
            {candidates.map((item) => (
              <li key={item}>
                <button className="chip" type="button" onClick={() => pinQuery(item)}>
                  {item}
                </button>
              </li>
            ))}
          </ul>
        </div>
      </section>

      <div className="explore-steps">
        <ol className="step-bar" aria-label="explore steps">
          {(
            [
              [1, t.stepPick],
              [2, t.stepPlace],
              [3, t.stepPocket],
              [4, t.stepEvidence],
            ] as const
          ).map(([n, label]) => (
            <li key={n}>
              <button
                type="button"
                className="step-btn"
                aria-current={exploreStep === n ? "step" : undefined}
                onClick={() => {
                  setExploreStep(n);
                  if (n === 4) setEvidenceTab("eval");
                }}
              >
                <b>{["①", "②", "③", "④"][n - 1]}</b>
                {label}
              </button>
            </li>
          ))}
        </ol>
        {hint && emptyStage ? (
          <p className="step-hint" data-testid="first-visit-hint">
            {t.firstVisitHint}
            <button className="icon-btn" type="button" onClick={dismissHint}>
              {t.skip}
            </button>
          </p>
        ) : null}
        <div className="omnibox-wrap" title={t.omniboxTip}>
          <input
            className="omnibox"
            value={query}
            placeholder={t.omnibox}
            aria-label={t.omnibox}
            onChange={(e) => setQuery(e.target.value)}
            onKeyDown={(e) => {
              if (e.key === "Enter") pinQuery(query);
            }}
          />
        </div>
        <button className="icon-btn" type="button" data-testid="open-guide-explore" onClick={() => setGuideOpen(true)}>
          {t.howTo}
        </button>
        <button
          className="icon-btn"
          type="button"
          data-testid="open-compare"
          onClick={() => {
            setDrawerTab("compare");
            setSheetOpen(true);
          }}
        >
          {t.compare}
        </button>
        <button
          className="icon-btn"
          type="button"
          data-testid="open-export"
          onClick={() => {
            setDrawerTab("export");
            setSheetOpen(true);
          }}
        >
          {t.export}
        </button>
      </div>

      {emptyStage ? (
        <div className="example-strip" data-testid="landing-stage">
          {LANDING_ENTRIES.map((entry) => (
            <button key={entry} className="chip" type="button" aria-label={entry} onClick={() => pinQuery(entry)}>
              {entry}
            </button>
          ))}
          <span className="more-label">{t.moreSamples}</span>
          {MORE_ENTRIES.map((entry) => (
            <button key={entry} className="chip" type="button" onClick={() => pinQuery(entry)}>
              {entry}
            </button>
          ))}
        </div>
      ) : null}

      {isoforms.length > 0 ? (
        <div className="iso-strip" data-focus={exploreStep === 2 || undefined} title={t.isoformSectionTip}>
          <IsoformList isoforms={isoforms} activeId={tx?.transcript_id} gene={gene} t={t} onPick={setSelectedIsoform} />
        </div>
      ) : null}

      <div className="explore-grid">
        <main className="explore-mol" data-testid="view-mol" title={t.lookHereMol}>
          <p className="look-here">{t.lookHereMol}</p>
          <StructureView
            title={t.mol}
            caption={gene?.structure?.alphafold?.model_id ?? t.molCaption}
            body={lock?.structure && lock.structure !== "pending SIFTS" ? lock.structure : t.emptyMol}
            alphafold={{
              url: gene?.structure?.alphafold?.public_cif ?? gene?.structure?.alphafold?.cif_url,
              residue: molResidue,
              label: gene?.structure?.alphafold?.model_id,
            }}
            experimental={
              gene?.structure?.experimental?.public_cif
                ? {
                    url: gene.structure.experimental.public_cif,
                    residue: gene.structure.experimental.auth_seq_id ?? gene.structure.experimental.label_seq_id ?? undefined,
                    chain: gene.structure.experimental.chain_id,
                    label: gene.structure.experimental.pdb_id ?? undefined,
                  }
                : undefined
            }
            forceModel={pocketSource === "experimental" ? undefined : "af"}
            pocketResidues={molResidues}
            pocketColor={molColor}
            residueLabel={mutLabel}
            onResidueClick={(pos) => {
              setFocusPos(pos);
              setEvidenceTab("clinvar");
            }}
            onMakeCandidate={activeQuery ? () => addCandidate(activeQuery) : undefined}
          />
          {demoStatus === "error" && !gene && (
            <p className="stage-error" data-testid="demo-error">
              {t.loadError}
            </p>
          )}
          {demoStatus === "loading" && !gene && (
            <div className="stage-skel" data-testid="skeleton-stage" aria-hidden="true">
              <svg className="skel-geo skel-track" viewBox="0 0 1000 36" preserveAspectRatio="none">
                <line x1="40" y1="18" x2="960" y2="18" stroke="currentColor" strokeWidth="3" />
                <rect x="140" y="10" width="70" height="16" rx="2" />
                <rect x="230" y="10" width="120" height="16" rx="2" />
              </svg>
              <svg className="skel-geo skel-protein" viewBox="0 0 1000 28" preserveAspectRatio="none">
                <line x1="48" y1="14" x2="952" y2="14" stroke="currentColor" strokeWidth="6" strokeLinecap="round" />
              </svg>
            </div>
          )}
        </main>

        <aside className="explore-side">
          <div className="side-track" data-testid="view-track" data-focus={exploreStep === 2 || undefined} title={t.lookHereTrack}>
            <p className="look-here">{t.lookHereTrack}</p>
            <TranscriptTrack
              title={t.track}
              caption={tx ? `${tx.transcript_id} · ${tx.exons.length} exons` : t.trackCaption}
              chrom={gene?.gene.chrom}
              geneStart={gene?.gene.start}
              geneEnd={gene?.gene.end}
              exons={tx?.exons}
              variantPos={hit?.pos}
            />
          </div>
          <div className="side-protein" data-testid="view-protein" data-focus={exploreStep === 2 || undefined} title={t.lookHereProtein}>
            <p className="look-here">{t.lookHereProtein}</p>
            <ProteinStrip
              title={t.protein}
              caption={
                gene
                  ? `${gene.uniprot.accession} · ${gene.uniprot.features.length} features${
                      gene.gnomad?.strip?.n_on_strip ? ` · ${gene.gnomad.strip.n_on_strip} gnomAD` : ""
                    }${gene.alphamissense?.n_positions ? ` · ${gene.alphamissense.n_positions} AM` : ""}`
                  : t.proteinCaption
              }
              length={gene?.uniprot.length ?? tx?.protein_length}
              features={gene?.uniprot.features}
              lollipops={gene?.clinvar.lollipops}
              gnomadDots={gene?.gnomad?.strip?.sites}
              amStrip={gene?.alphamissense?.strip}
              activePos={molResidue}
              onPickPos={(pos) => {
                setFocusPos(pos);
                setEvidenceTab("clinvar");
              }}
            />
          </div>
          <aside className="side-evidence" data-testid="right-evidence" data-focus={exploreStep === 4 || undefined} title={t.lookHereEvidence}>
            <p className="look-here">{t.lookHereEvidence}</p>
            <div className="tabs" role="tablist" aria-label={t.evidence}>
              {EVIDENCE.map((tab) => (
                <button key={tab} type="button" role="tab" aria-selected={evidenceTab === tab} onClick={() => setEvidenceTab(tab)}>
                  {evidenceLabel[tab]}
                </button>
              ))}
            </div>
            <EvidenceMetrics
              tab={evidenceTab}
              note={t.emptyEvidence}
              labels={{
                clinvar: [
                  { k: t.metricClinvar, v: site?.clnsig ?? t.none },
                  { k: t.metricStars, v: site?.stars == null ? t.none : String(site.stars) },
                ],
                gnomad: [
                  {
                    k: t.metricAf,
                    v: gnomadAf
                      ? `${gnomadAf} (${queryDoc?.gnomad_at_site?.chosen ?? ""})`
                      : queryDoc?.gnomad_at_site?.found === false
                        ? t.gnomadMissing
                        : t.none,
                  },
                  { k: t.gnomadFilters, v: gnomadFilter ?? t.none },
                  { k: t.gnomadHom, v: gnomadSite?.nhomalt == null ? t.none : String(gnomadSite.nhomalt) },
                  {
                    k: t.gnomadLoeuf,
                    v: gene?.gnomad?.constraint?.oe_lof_upper == null ? t.none : String(gene.gnomad.constraint.oe_lof_upper),
                  },
                  { k: t.gnomadPli, v: gene?.gnomad?.constraint?.pLI == null ? t.none : String(gene.gnomad.constraint.pLI) },
                ],
                am: [
                  { k: t.metricAm, v: amScore ?? (amSite?.found === false ? t.amMissing : t.none) },
                  { k: t.metricClass, v: amSite?.am_class ?? (amSite?.found === false ? t.amMissing : t.none) },
                ],
                chembl: [
                  { k: t.metricPic50, v: activities.find((row) => row.pchembl != null)?.pchembl?.toString() ?? t.none },
                  { k: t.metricPairs, v: pairs.length ? String(pairs.length) : t.none },
                  {
                    k: t.metricLandfallL3,
                    v:
                      gene?.models?.l3?.status === "ok"
                        ? `${gene.models.l3.n_experiment ?? 0} · ${gene.models.l3.predictor ?? ""} · ${gene.models.l3.model_version ?? ""}`.trim()
                        : t.none,
                  },
                  { k: t.l3NotClinical, v: gene?.models?.l3?.split === "test" ? t.l3RuleAuroc : (gene?.models?.l3?.predictor ?? t.none) },
                ],
                gtex: [
                  { k: t.metricTpm, v: tissues[0] ? `${tissues[0].tissue}: ${tissues[0].median_tpm}` : t.none },
                  {
                    k: t.metricIsoform,
                    v: gene?.gtex?.isoforms ? formatIsoformMetric(isoGtex, t.none, t.gtexIsoformAbsent) : t.gtexIsoformPending,
                  },
                ],
                eval: [
                  { k: t.metricVep, v: formatVepConcordance(demo?.index.vep_compare, t.vepPending) },
                  {
                    k: t.vepRule,
                    v: demo?.index.vep_compare?.pass == null ? t.none : demo.index.vep_compare.pass ? t.vepPass : t.vepFail,
                  },
                  { k: t.metricVepCoding, v: formatVepCodingConcordance(demo?.index.vep_compare, t.vepPending) },
                  {
                    k: t.vepCodingRule,
                    v:
                      demo?.index.vep_compare?.vep_coding?.pass == null
                        ? t.none
                        : demo.index.vep_compare.vep_coding.pass
                          ? t.vepPass
                          : t.vepFail,
                  },
                  { k: t.metricSifts, v: formatSiftsConcordance(demo?.index.sifts_check, t.siftsPending) },
                  {
                    k: t.siftsRule,
                    v: demo?.index.sifts_check?.pass == null ? t.none : demo.index.sifts_check.pass ? t.vepPass : t.vepFail,
                  },
                  { k: t.metricLandfallL1, v: formatL1Query(gene, t.l1Pending) },
                  { k: t.l1Interval, v: gene?.models?.l1?.at_query?.interval_note ?? t.none },
                  { k: t.l1Domain, v: gene?.models?.l1?.at_query?.uniprot_domain?.description ?? t.none },
                  {
                    k: t.metricLandfallL2,
                    v: (() => {
                      const kind = queryBindingKind(gene);
                      if (kind === "experimental") return t.pocketExperimentalSite;
                      if (kind === "predicted") return t.pocketPredicted;
                      return gene?.structure?.predicted?.landfall?.status === "ok" ? t.pocketNeither : t.l2Pending;
                    })(),
                  },
                  { k: t.metricAuroc, v: formatAuroc(demo?.index.l1?.gbdt_auroc, t.l1Pending) },
                  { k: t.metricP2rank, v: formatAuroc(demo?.index.l2?.p2rank_auroc, t.l2Pending) },
                  { k: t.metricFpocket, v: formatAuroc(demo?.index.l2?.fpocket_auroc, t.l2Pending) },
                ],
              }}
            />
            {evidenceTab === "eval" ? (
              <TableScore symbol={gene?.symbol} pos={hit?.protein_pos} alt={hit?.aa_alt} label={t.l1TableScore} />
            ) : null}
            {evidenceTab === "gnomad" && queryDoc?.gnomad_at_site?.found !== false && (
              <AncestryBars populations={gnomad?.populations ?? []} empty={t.none} />
            )}
            {evidenceTab === "gtex" && (
              <GtexHeatmap
                groups={gtexGroups}
                empty={t.none}
                caption={isoformGroups.length ? `${t.gtexIsoformCaption} · ${isoformId}` : t.gtexGeneCaption}
                usage={gtexUsage}
                usageLabel={gtexTopTissue ? `${t.gtexUsage} · ${gtexTopTissue}` : t.gtexUsage}
                selectedId={isoformId}
                onPickIsoform={setSelectedIsoform}
              />
            )}
            {evidenceTab === "am" && (
              <SaturationHeatmap
                symbol={gene?.symbol}
                aminoAcids={gene?.alphamissense?.saturation?.amino_acids}
                wt={gene?.alphamissense?.saturation?.wt}
                scores={gene?.alphamissense?.saturation?.scores}
                classes={gene?.alphamissense?.saturation?.classes}
                activePos={hit?.protein_pos ?? undefined}
                onPick={addCandidate}
                empty={t.emptySaturation}
              />
            )}
          </aside>
          <div className="side-chem" data-testid="view-chem" data-focus={exploreStep === 3 || undefined} title={t.lookHereChem}>
            <p className="look-here">{t.lookHereChem}</p>
            <div className="chip-row" data-testid="pocket-source" title={t.pocketTip}>
              {(["experimental", "fpocket", "p2rank", "landfall"] as const).map((src) => (
                <Tip
                  key={src}
                  text={src === "experimental" ? t.pocketSolid : src === "landfall" ? t.pocketDot : t.pocketDash}
                >
                  <button className="chip" type="button" aria-pressed={pocketSource === src} onClick={() => setPocketSource(src)}>
                    {src === "experimental" ? t.pocketExperimental : src === "fpocket" ? "fpocket" : src === "p2rank" ? "P2Rank" : t.pocketLandfall}
                  </button>
                </Tip>
              ))}
            </div>
            <div className="pocket-panel" data-testid="pocket-panel">
              {pockets.length === 0 ? (
                <p className="empty">
                  {pocketSource === "landfall"
                    ? t.pocketLandfallPending
                    : pocketSource === "experimental"
                      ? t.emptyPocketsPage
                      : t.pocketPredictedPending}
                </p>
              ) : (
                <ul className="pocket-list">
                  {pockets.map((pocket, i) => (
                    <li key={`${pocket.source ?? pocketSource}-${pocket.id ?? pocket.comp_id}-${i}`}>
                      {pocketSource === "experimental"
                        ? `${pocket.comp_id}${pocket.name ? ` · ${pocket.name}` : ""}`
                        : (pocket.id ?? pocket.comp_id)}
                    </li>
                  ))}
                </ul>
              )}
            </div>
            <CompoundTable
              title={t.chem}
              caption={gene?.chembl?.release ? `${t.chemCaption} · ${gene.chembl.release}` : t.chemCaption}
              columns={chemCols}
              rows={chemRows}
              rowKinds={chemKinds}
              selectedIndex={chemIndex}
              testIdRows
              onRowClick={
                chemRows.length
                  ? (i) => {
                      setChemIndex(i);
                      const impact = impacts[i];
                      const activity = activities[i];
                      const name = String(impact?.pref_name || impact?.chembl_id || activity?.pref_name || activity?.chembl_id || "");
                      const hitPocket = expPockets.find((p) => {
                        const hay = `${p.name ?? ""} ${p.comp_id ?? ""}`.toUpperCase();
                        return Boolean(name) && hay.includes(name.toUpperCase());
                      });
                      if (hitPocket) {
                        setPocketSource("experimental");
                        setPoseNote(t.hasPose);
                      } else {
                        setPoseNote(t.noPose);
                      }
                    }
                  : undefined
              }
              detail={
                impacts.length && chemIndex != null && impacts[chemIndex]
                  ? `${
                      impacts[chemIndex].source === "experiment"
                        ? `${t.l3RowExperiment} ${impacts[chemIndex].pref_name || impacts[chemIndex].chembl_id} WT ${impacts[chemIndex].wt_pchembl ?? "—"} / mut ${impacts[chemIndex].mut_pchembl ?? "—"} · Δ ${impacts[chemIndex].delta_pchembl ?? "—"}`
                        : t.l3RowPrediction
                    }${poseNote ? ` · ${poseNote}` : ""}`
                  : poseNote
              }
            />
          </div>
        </aside>
      </div>

      {sheetOpen ? (
        <div className="sheet-scrim" onClick={() => setSheetOpen(false)} role="presentation">
          <section className="sheet" data-testid="bottom-drawer" onClick={(e) => e.stopPropagation()}>
            <div className="drawer-bar">
              {DRAWERS.map((tab) => (
                <button
                  key={tab}
                  className="icon-btn"
                  type="button"
                  aria-selected={drawerTab === tab}
                  onClick={() => setDrawerTab(tab)}
                >
                  {drawerLabel[tab]}
                </button>
              ))}
              <button className="icon-btn" type="button" onClick={() => setSheetOpen(false)}>
                {t.close}
              </button>
            </div>
            <DrawerBody
              tab={drawerTab}
              empty={drawerEmpty[drawerTab]}
              t={t}
              pinned={pinned}
              demo={demo}
              activeQuery={activeQuery}
              layout={layout}
              timeline={timeline}
            />
          </section>
        </div>
      ) : (
        <div hidden data-testid="bottom-drawer" />
      )}
    </div>
  );
}

function DrawerBody({
  tab,
  empty,
  t,
  pinned,
  demo,
  activeQuery,
  layout,
  timeline,
}: {
  tab: DrawerTab;
  empty: string;
  t: (typeof copy)["zh"];
  pinned: PendingVariant[];
  demo: DemoBundle | null;
  activeQuery: string | null;
  layout: Layout;
  timeline: Array<{ at: number; kind: string; detail: string }>;
}) {
  if (tab === "compare") {
    const pair = pinned.slice(0, 2);
    if (pair.length < 2) return <p className="note">{empty}</p>;
    const left = demo ? findQuery(demo.queries, pair[0].query) : undefined;
    const right = demo ? findQuery(demo.queries, pair[1].query) : undefined;
    const leftTpm = topTissues(left?.gene ? demo?.genes[left.gene] : undefined)[0];
    const rightTpm = topTissues(right?.gene ? demo?.genes[right.gene] : undefined)[0];
    const rows: Array<[string, string, string]> = [
      [t.genome, left?.coord_lock?.genome ?? t.lockEmpty, right?.coord_lock?.genome ?? t.lockEmpty],
      [t.cdna, left?.coord_lock?.cdna ?? t.lockEmpty, right?.coord_lock?.cdna ?? t.lockEmpty],
      [t.uniprot, left?.coord_lock?.uniprot ?? t.lockEmpty, right?.coord_lock?.uniprot ?? t.lockEmpty],
      [t.structure, left?.coord_lock?.structure ?? t.lockEmpty, right?.coord_lock?.structure ?? t.lockEmpty],
      [t.tabClinvar, left?.clinvar_at_site?.[0]?.clnsig ?? t.none, right?.clinvar_at_site?.[0]?.clnsig ?? t.none],
      [
        t.metricAf,
        formatAf(gnomadChosen(left)?.af) ?? (left?.gnomad_at_site?.found === false ? t.gnomadMissing : t.none),
        formatAf(gnomadChosen(right)?.af) ?? (right?.gnomad_at_site?.found === false ? t.gnomadMissing : t.none),
      ],
      [
        t.metricTpm,
        leftTpm ? `${leftTpm.tissue}: ${leftTpm.median_tpm}` : t.none,
        rightTpm ? `${rightTpm.tissue}: ${rightTpm.median_tpm}` : t.none,
      ],
      [
        t.metricAm,
        formatAmScore(amAtSite(left)?.am_pathogenicity) ?? (left?.alphamissense_at_site?.found === false ? t.amMissing : t.none),
        formatAmScore(amAtSite(right)?.am_pathogenicity) ?? (right?.alphamissense_at_site?.found === false ? t.amMissing : t.none),
      ],
    ];
    return (
      <div className="table-wrap" data-testid="compare-table">
        <table className="data-table">
          <thead>
            <tr>
              <th />
              <th>{pair[0].query}</th>
              <th>{pair[1].query}</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((row) => (
              <tr key={row[0]}>
                <td>{row[0]}</td>
                <td>{row[1]}</td>
                <td>
                  {row[2]}
                  {row[1] === row[2] ? ` · ${t.compareSame}` : ` · ${t.compareDiff}`}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    );
  }
  if (tab === "export") {
    return (
      <div className="note">
        <p>{empty}</p>
        <button
          className="primary-btn"
          type="button"
          data-testid="export-json"
          onClick={() => {
            downloadSession(
              buildSession({
                demo,
                pinned,
                activeQuery,
                layout,
                lang: useWorkspace.getState().lang,
              }),
              "json",
            );
          }}
        >
          {t.exportJson}
        </button>
        <button
          className="primary-btn"
          type="button"
          data-testid="export-html"
          onClick={() =>
            downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "html")
          }
        >
          HTML
        </button>
        <button
          className="primary-btn"
          type="button"
          data-testid="export-csv"
          onClick={() =>
            downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "csv")
          }
        >
          CSV
        </button>
        <button
          className="primary-btn"
          type="button"
          data-testid="export-sh"
          onClick={() =>
            downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "sh")
          }
        >
          reproduce.sh
        </button>
        <p className="empty">{t.exportSnapshot}</p>
      </div>
    );
  }
  if (tab === "timeline") {
    if (!timeline.length) return <p className="note">{empty}</p>;
    return (
      <ul className="pending" data-testid="session-timeline">
        {timeline.slice(-20).map((row) => (
          <li key={`${row.at}-${row.kind}-${row.detail}`}>
            <span>{row.kind}</span>
            <small>{row.detail}</small>
          </li>
        ))}
      </ul>
    );
  }
  if (tab === "log") {
    const q = demo && activeQuery ? findQuery(demo.queries, activeQuery) : undefined;
    if (!q) return <p className="note">{empty}</p>;
    return (
      <p className="note" data-testid="session-log">
        {q.query} · {q.mapping_note ?? q.status}
        {q.gnomad_at_site?.variant_id ? ` · ${q.gnomad_at_site.variant_id}` : ""}
      </p>
    );
  }
  return <p className="note">{empty}</p>;
}

function IsoformList({
  isoforms,
  activeId,
  gene,
  t,
  onPick,
}: {
  isoforms: Consequence[];
  activeId?: string;
  gene: GeneBundle | undefined;
  t: (typeof copy)["zh"];
  onPick: (id: string) => void;
}) {
  return (
    <ul className="iso-list iso-chips">
      {isoforms.map((iso) => {
        const row = isoformRow(gene, iso.transcript_id);
        const gtex = gene?.gtex?.isoforms
          ? !row?.found
            ? t.gtexIsoformAbsent
            : row.tissues?.[0]
              ? `${row.tissues[0].median_tpm.toPrecision(3)} TPM`
              : ""
          : "";
        const line = iso.hgvs_p || iso.so_term.replace(/_variant$/g, "").replace(/_/g, " ") || iso.note || "";
        const detail = [iso.transcript_id, iso.is_mane ? "MANE Select" : iso.so_term, iso.hgvs_c, iso.hgvs_p, iso.note, gtex]
          .filter(Boolean)
          .join(" · ");
        const status = iso.is_mane
          ? "mane"
          : iso.so_term === "out_of_range" || iso.so_term.includes("out_of_range")
            ? "out"
            : iso.so_term === "reference_mismatch" || Boolean(iso.note)
              ? "miss"
              : "ok";
        return (
          <li key={iso.transcript_id}>
            <button
              className="iso-row"
              type="button"
              aria-pressed={activeId === iso.transcript_id}
              aria-label={iso.transcript_id}
              title={detail}
              onClick={() => onPick(iso.transcript_id)}
            >
              <span className={`iso-dot iso-dot--${status}`} aria-hidden="true" />
              <span className="iso-id">{iso.transcript_id.replace(/\.\d+$/, "")}</span>
              {iso.is_mane ? (
                <span className="iso-mane" title={t.isoManeTip}>
                  MANE
                </span>
              ) : null}
              <span className="iso-cons">{line}</span>
            </button>
          </li>
        );
      })}
    </ul>
  );
}

function TableScore({
  symbol,
  pos,
  alt,
  label,
}: {
  symbol?: string;
  pos?: number | null;
  alt?: string | null;
  label: string;
}) {
  const [value, setValue] = useState("");
  useEffect(() => {
    if (!symbol || pos == null || !alt) {
      setValue("");
      return;
    }
    let stop = false;
    fetch(`/demo-data/scores/l1_${symbol}.json`)
      .then((res) => (res.ok ? res.json() : null))
      .then((doc: { cells?: Array<{ pos: number; alt: string; p_gbdt: number }> } | null) => {
        if (stop || !doc?.cells) return;
        const cell = doc.cells.find((row) => row.pos === pos && row.alt === alt);
        setValue(cell ? String(cell.p_gbdt) : "");
      })
      .catch(() => {
        if (!stop) setValue("");
      });
    return () => {
      stop = true;
    };
  }, [symbol, pos, alt]);
  if (!value) return null;
  return (
    <p className="empty" data-testid="l1-table-score">
      {label} {value}
    </p>
  );
}
