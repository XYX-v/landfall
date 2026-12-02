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
import { copy, MORE_ENTRIES } from "../i18n";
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
import { LandingStage } from "./LandingStage";
import { SplitHandle } from "./SplitHandle";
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
  const patchLayout = useWorkspace((s) => s.patchLayout);
  const setEvidenceTab = useWorkspace((s) => s.setEvidenceTab);
  const setDrawerTab = useWorkspace((s) => s.setDrawerTab);
  const page = useWorkspace((s) => s.page);
  const demoStatus = useWorkspace((s) => s.demoStatus);
  const notes = useWorkspace((s) => s.notes);
  const setNotes = useWorkspace((s) => s.setNotes);
  const timeline = useWorkspace((s) => s.timeline);
  const focusPos = useWorkspace((s) => s.focusPos);
  const setFocusPos = useWorkspace((s) => s.setFocusPos);
  const poseNote = useWorkspace((s) => s.poseNote);
  const setPoseNote = useWorkspace((s) => s.setPoseNote);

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

  const chemTable = (
    <div
      className={layout.chemDock === "right" ? "chem-dock-right" : "hud-chem"}
      style={
        layout.chemDock === "right"
          ? { width: Math.max(220, layout.rightWidth - 40) }
          : { height: emptyStage ? 84 : layout.chemHeight }
      }
      data-testid="view-chem"
      title={t.chemTip}
    >
      <CompoundTable
        title={t.chem}
        caption={gene?.chembl?.release ? `${t.chemCaption} · ${gene.chembl.release}` : t.chemCaption}
        columns={chemCols}
        rows={chemRows}
        rowKinds={chemKinds}
        selectedIndex={chemIndex}
        testIdRows={page === "investigate"}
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
          poseNote
            ? poseNote
            : impacts.length && chemIndex != null && impacts[chemIndex]
              ? impacts[chemIndex].source === "experiment"
                ? `${t.l3RowExperiment} ${impacts[chemIndex].pref_name || impacts[chemIndex].chembl_id} WT ${impacts[chemIndex].wt_pchembl ?? "—"} / mut ${impacts[chemIndex].mut_pchembl ?? "—"} · Δ ${impacts[chemIndex].delta_pchembl ?? "—"}`
                : t.l3RowPrediction
              : null
        }
      />
      <button
        className="chip chem-dock-btn"
        type="button"
        onClick={() => patchLayout({ chemDock: layout.chemDock === "right" ? "tray" : "right" })}
      >
        {layout.chemDock === "right" ? t.dockChemTray : t.dockChemRight}
      </button>
    </div>
  );

  return (
    <div className="workspace" data-empty={emptyStage || undefined} data-loading={demoStatus === "loading" || undefined} data-demo={demoStatus}>
      <div className="body">
        {layout.leftCollapsed ? (
          <button
            className="rail-btn collapsed-left"
            type="button"
            onClick={() => patchLayout({ leftCollapsed: false })}
          >
            {t.outline}
          </button>
        ) : (
          <>
            <aside className="sidebar" style={{ width: layout.leftWidth }} data-testid="left-sidebar">
              <div className="section">
                <h2>{t.outline}</h2>
                <div className="empty">{t.demoLead}</div>
                <div className="chip-row" data-testid="more-samples">
                  {MORE_ENTRIES.map((entry) => (
                    <button key={entry} className="chip" type="button" onClick={() => pinQuery(entry)}>
                      {entry}
                    </button>
                  ))}
                </div>
              </div>
              <div className="section">
                <h2>
                  {t.pinned}
                  <span className="count">{pinned.length}</span>
                </h2>
                {pinned.length === 0 ? (
                  <p className="empty">{t.emptyPinned}</p>
                ) : (
                  <ul className="pending">
                    {pinned.map((v) => (
                      <li key={v.query}>
                        <button className="chip" type="button" onClick={() => setActiveQuery(v.query)}>
                          {v.query}
                        </button>
                        <small>
                          {v.status === "resolved"
                            ? t.resolvedParse
                            : v.status === "unresolved"
                              ? t.unresolvedParse
                              : t.pendingParse}
                        </small>
                      </li>
                    ))}
                  </ul>
                )}
              </div>
              <div className="section">
                <h2>
                  {t.candidates}
                  <span className="count">{candidates.length}</span>
                </h2>
                {candidates.length === 0 ? (
                  <p className="empty">{t.emptyCandidates}</p>
                ) : (
                  <ul className="pending" data-testid="candidate-list">
                    {candidates.map((item) => (
                      <li key={item}>
                        <button className="chip" type="button" onClick={() => pinQuery(item)}>
                          {item}
                        </button>
                      </li>
                    ))}
                  </ul>
                )}
              </div>
              <div className="section">
                <h2 title={t.isoformSectionTip}>
                  {t.isoforms}
                  <span className="count">{isoforms.length}</span>
                </h2>
                {isoforms.length === 0 ? (
                  <p className="empty">{t.emptyIsoforms}</p>
                ) : (
                  <IsoformList
                    isoforms={isoforms}
                    activeId={tx?.transcript_id}
                    gene={gene}
                    t={t}
                    onPick={setSelectedIsoform}
                  />
                )}
              </div>
              <div className="section">
                <h2>{t.layers}</h2>
                <div className="layers">
                  <label>
                    <input type="checkbox" disabled /> {t.layerClinvar}
                  </label>
                  <label>
                    <input type="checkbox" disabled /> {t.layerGnomad}
                  </label>
                  <label>
                    <input type="checkbox" disabled /> {t.layerAm}
                  </label>
                  <label>
                    <input type="checkbox" disabled checked={pockets.length > 0 || expPockets.length > 0} /> {t.layerPockets}
                  </label>
                  <label>
                    <input type="checkbox" disabled checked={expPockets.length > 0} /> {t.layerLigands}
                  </label>
                </div>
                <div className="chip-row" data-testid="pocket-source" title={t.pocketTip}>
                  {(["experimental", "fpocket", "p2rank", "landfall"] as const).map((src) => (
                    <Tip
                      key={src}
                      text={
                        src === "experimental" ? t.pocketSolid : src === "landfall" ? t.pocketDot : t.pocketDash
                      }
                    >
                      <button
                        className="chip"
                        type="button"
                        aria-pressed={pocketSource === src}
                        onClick={() => setPocketSource(src)}
                      >
                        {src === "experimental" ? t.pocketExperimental : src === "fpocket" ? "fpocket" : src === "p2rank" ? "P2Rank" : t.pocketLandfall}
                      </button>
                    </Tip>
                  ))}
                </div>
              </div>
              <div className="section">
                <h2>{t.notes}</h2>
                <textarea
                  className="notes-input"
                  value={notes}
                  placeholder={t.emptyNotes}
                  onChange={(e) => setNotes(e.target.value)}
                />
              </div>
            </aside>
            <SplitHandle
              axis="x"
              label="resize left"
              onDelta={(d) => patchLayout({ leftWidth: layout.leftWidth + d })}
            />
          </>
        )}

        <main className="stage" data-isoform={tx?.transcript_id ?? ""}>
          <div className="stage-mol" data-testid="view-mol">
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
                      residue:
                        gene.structure.experimental.auth_seq_id ??
                        gene.structure.experimental.label_seq_id ??
                        undefined,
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
              onMakeCandidate={
                activeQuery
                  ? () => addCandidate(activeQuery)
                  : undefined
              }
            />
            {!activeQuery && <LandingStage />}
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
                  <rect x="470" y="10" width="160" height="16" rx="2" />
                  <rect x="780" y="10" width="50" height="16" rx="2" />
                </svg>
                <svg className="skel-geo skel-protein" viewBox="0 0 1000 28" preserveAspectRatio="none">
                  <line x1="48" y1="14" x2="952" y2="14" stroke="currentColor" strokeWidth="6" strokeLinecap="round" />
                  <rect x="80" y="4" width="140" height="20" rx="4" />
                  <rect x="430" y="4" width="210" height="20" rx="4" />
                </svg>
              </div>
            )}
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
          <div
            className="hud-track"
            style={{ height: emptyStage ? 48 : layout.trackHeight }}
            data-testid="view-track"
            title={t.trackTip}
          >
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
          <div
            className="hud-protein"
            style={{
              height: emptyStage ? 52 : layout.proteinHeight,
              bottom: layout.chemDock === "tray" ? (emptyStage ? 84 : layout.chemHeight) : 8,
            }}
            data-testid="view-protein"
            title={t.proteinTip}
          >
            <ProteinStrip
              title={t.protein}
              caption={
                gene
                  ? `${gene.uniprot.accession} · ${gene.uniprot.features.length} features${
                      gene.gnomad?.strip?.n_on_strip
                        ? ` · ${gene.gnomad.strip.n_on_strip} gnomAD`
                        : ""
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
          {layout.chemDock === "tray" ? chemTable : null}
        </main>
        {layout.chemDock === "right" ? chemTable : null}

        {layout.rightCollapsed ? (
          <button
            className="rail-btn collapsed-right"
            type="button"
            onClick={() => patchLayout({ rightCollapsed: false })}
          >
            {t.evidence}
          </button>
        ) : (
          <>
            <SplitHandle
              axis="x"
              label="resize evidence"
              onDelta={(d) => patchLayout({ rightWidth: layout.rightWidth - d })}
            />
            <aside className="evidence" style={{ width: layout.rightWidth }} data-testid="right-evidence" title={t.evidenceTip}>
              <div className="tabs" role="tablist" aria-label={t.evidence}>
                {EVIDENCE.map((tab) => (
                  <button
                    key={tab}
                    type="button"
                    role="tab"
                    aria-selected={evidenceTab === tab}
                    onClick={() => setEvidenceTab(tab)}
                  >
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
                    {
                      k: t.gnomadFilters,
                      v: gnomadFilter ?? t.none,
                    },
                    {
                      k: t.gnomadHom,
                      v: gnomadSite?.nhomalt == null ? t.none : String(gnomadSite.nhomalt),
                    },
                    {
                      k: t.gnomadLoeuf,
                      v:
                        gene?.gnomad?.constraint?.oe_lof_upper == null
                          ? t.none
                          : String(gene.gnomad.constraint.oe_lof_upper),
                    },
                    {
                      k: t.gnomadPli,
                      v: gene?.gnomad?.constraint?.pLI == null ? t.none : String(gene.gnomad.constraint.pLI),
                    },
                  ],
                  am: [
                    {
                      k: t.metricAm,
                      v: amScore ?? (amSite?.found === false ? t.amMissing : t.none),
                    },
                    { k: t.metricClass, v: amSite?.am_class ?? (amSite?.found === false ? t.amMissing : t.none) },
                  ],
                  chembl: [
                    {
                      k: t.metricPic50,
                      v: activities.find((row) => row.pchembl != null)?.pchembl?.toString() ?? t.none,
                    },
                    { k: t.metricPairs, v: pairs.length ? String(pairs.length) : t.none },
                    {
                      k: t.metricLandfallL3,
                      v: gene?.models?.l3?.status === "ok"
                        ? `${gene.models.l3.n_experiment ?? 0} · ${gene.models.l3.predictor ?? ""} · ${gene.models.l3.model_version ?? ""}`.trim()
                        : t.none,
                    },
                    { k: t.l3NotClinical, v: gene?.models?.l3?.split === "test" ? t.l3RuleAuroc : (gene?.models?.l3?.predictor ?? t.none) },
                  ],
                  gtex: [
                    {
                      k: t.metricTpm,
                      v: tissues[0] ? `${tissues[0].tissue}: ${tissues[0].median_tpm}` : t.none,
                    },
                    {
                      k: t.metricIsoform,
                      v: gene?.gtex?.isoforms
                        ? formatIsoformMetric(isoGtex, t.none, t.gtexIsoformAbsent)
                        : t.gtexIsoformPending,
                    },
                  ],
                  eval: [
                    {
                      k: t.metricVep,
                      v: formatVepConcordance(demo?.index.vep_compare, t.vepPending),
                    },
                    {
                      k: t.vepRule,
                      v:
                        demo?.index.vep_compare?.pass == null
                          ? t.none
                          : demo.index.vep_compare.pass
                            ? t.vepPass
                            : t.vepFail,
                    },
                    {
                      k: t.metricVepCoding,
                      v: formatVepCodingConcordance(demo?.index.vep_compare, t.vepPending),
                    },
                    {
                      k: t.vepCodingRule,
                      v:
                        demo?.index.vep_compare?.vep_coding?.pass == null
                          ? t.none
                          : demo.index.vep_compare.vep_coding.pass
                            ? t.vepPass
                            : t.vepFail,
                    },
                    {
                      k: t.metricSifts,
                      v: formatSiftsConcordance(demo?.index.sifts_check, t.siftsPending),
                    },
                    {
                      k: t.siftsRule,
                      v:
                        demo?.index.sifts_check?.pass == null
                          ? t.none
                          : demo.index.sifts_check.pass
                            ? t.vepPass
                            : t.vepFail,
                    },
                    {
                      k: t.metricLandfallL1,
                      v: formatL1Query(gene, t.l1Pending),
                    },
                    {
                      k: t.l1Interval,
                      v: gene?.models?.l1?.at_query?.interval_note ?? t.none,
                    },
                    {
                      k: t.l1Domain,
                      v: gene?.models?.l1?.at_query?.uniprot_domain?.description ?? t.none,
                    },
                    {
                      k: t.metricLandfallL2,
                      v: (() => {
                        const kind = queryBindingKind(gene);
                        if (kind === "experimental") return t.pocketExperimentalSite;
                        if (kind === "predicted") return t.pocketPredicted;
                        return gene?.structure?.predicted?.landfall?.status === "ok"
                          ? t.pocketNeither
                          : t.l2Pending;
                      })(),
                    },
                    {
                      k: t.metricAuroc,
                      v: formatAuroc(demo?.index.l1?.gbdt_auroc, t.l1Pending),
                    },
                  ],
                }}
              />
              {evidenceTab === "eval" ? (
                <TableScore
                  symbol={gene?.symbol}
                  pos={hit?.protein_pos}
                  alt={hit?.aa_alt}
                  label={t.l1TableScore}
                />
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
          </>
        )}
      </div>

      <section
        className="drawer"
        style={{ height: layout.bottomCollapsed ? 32 : layout.bottomHeight }}
        data-testid="bottom-drawer"
      >
        <div className="drawer-bar">
          {DRAWERS.map((tab) => (
            <button
              key={tab}
              className="icon-btn"
              type="button"
              aria-selected={drawerTab === tab}
              onClick={() => {
                setDrawerTab(tab);
                patchLayout({ bottomCollapsed: false });
              }}
            >
              {drawerLabel[tab]}
            </button>
          ))}
          <button
            className="icon-btn"
            type="button"
            onClick={() => patchLayout({ bottomCollapsed: !layout.bottomCollapsed })}
          >
            {layout.bottomCollapsed ? "▴" : "▾"}
          </button>
        </div>
        {!layout.bottomCollapsed && (
          <>
            <SplitHandle
              axis="y"
              label="resize drawer"
              onDelta={(d) => patchLayout({ bottomHeight: layout.bottomHeight - d })}
            />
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
          </>
        )}
      </section>

      <footer className="status">
        <span>{t.statusDisclaimer}</span>
        <span>
          {demo ? t.dataReady : t.dataBadge} · {demo?.index.built_at ?? t.pendingData}
        </span>
      </footer>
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
      [
        t.tabClinvar,
        left?.clinvar_at_site?.[0]?.clnsig ?? t.none,
        right?.clinvar_at_site?.[0]?.clnsig ?? t.none,
      ],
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
        <button className="primary-btn" type="button" data-testid="export-html" onClick={() => downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "html")}>
          HTML
        </button>
        <button className="primary-btn" type="button" data-testid="export-csv" onClick={() => downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "csv")}>
          CSV
        </button>
        <button className="primary-btn" type="button" data-testid="export-sh" onClick={() => downloadSession(buildSession({ demo, pinned, activeQuery, layout, lang: useWorkspace.getState().lang }), "sh")}>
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
    <ul className="iso-list">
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
