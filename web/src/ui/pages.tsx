import { useEffect, useRef, useState } from "react";
import {
  chemblActivities,
  chemblImpacts,
  chemblPairs,
  formatChemblImpact,
  queryMutation,
  coordFromHit,
  experimentalPockets,
  pocketsForSource,
  formatAuroc,
  formatCi,
  formatChemblActivity,
  formatChemblPair,
  formatSiftsConcordance,
  formatVepCodingConcordance,
  formatVepConcordance,
  primaryHit,
  queryBindingKind,
  structureLock,
  transcriptOf,
} from "../data/select";
import { copy } from "../i18n";
import { activeDemoQuery, activeGeneBundle, useWorkspace } from "../store/workspace";
import { CompoundTable, ProteinStrip, SaturationHeatmap, StructureView } from "./views";

const STRUCTURE_SECTIONS = [
  { id: "viewer", label: (t: (typeof copy)["zh"]) => t.secViewer },
  { id: "sequence", label: (t: (typeof copy)["zh"]) => t.secSequence },
  { id: "domains", label: (t: (typeof copy)["zh"]) => t.secDomains },
  { id: "saturation", label: (t: (typeof copy)["zh"]) => t.secSaturation },
  { id: "pockets", label: (t: (typeof copy)["zh"]) => t.secPockets },
  { id: "ligands", label: (t: (typeof copy)["zh"]) => t.secLigands },
  { id: "mapping", label: (t: (typeof copy)["zh"]) => t.secMapping },
] as const;

export function StructurePage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const setPage = useWorkspace((s) => s.setPage);
  const pinned = useWorkspace((s) => s.pinned);
  const demo = useWorkspace((s) => s.demo);
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const selectedIsoform = useWorkspace((s) => s.selectedIsoform);
  const queryDoc = activeDemoQuery({ demo, activeQuery });
  const gene = activeGeneBundle({ demo, activeQuery });
  const tx = transcriptOf(gene, selectedIsoform ?? queryDoc?.active_transcript_id);
  const hit = primaryHit(queryDoc, tx?.transcript_id);
  const lock =
    coordFromHit(hit, gene?.uniprot.accession, structureLock(gene, hit?.protein_pos) ?? queryDoc?.coord_lock?.structure) ??
    (tx?.transcript_id === queryDoc?.active_transcript_id ? queryDoc?.coord_lock : null);
  const pocketSource = useWorkspace((s) => s.pocketSource);
  const setPocketSource = useWorkspace((s) => s.setPocketSource);
  const pockets = pocketsForSource(gene, pocketSource);
  const pocketResidues = (pockets[0]?.residues ?? [])
    .map((row) => row.uniprot_pos)
    .filter((pos): pos is number => pos != null);
  const pocketColor =
    pocketSource === "p2rank" ? "#b197fc" : pocketSource === "fpocket" ? "#3bc9db" : pocketSource === "landfall" ? "#ff8c69" : "#fab005";
  const expPockets = experimentalPockets(gene);
  const protein = (tx?.protein ?? "").replace(/\*/g, "");
  const [active, setActive] = useState("viewer");
  const root = useRef<HTMLDivElement>(null);

  useEffect(() => {
    const rootEl = root.current;
    if (!rootEl) return;
    const nodes = [...rootEl.querySelectorAll<HTMLElement>("[data-section]")];
    const io = new IntersectionObserver(
      (entries) => {
        const hit = entries
          .filter((e) => e.isIntersecting)
          .sort((a, b) => b.intersectionRatio - a.intersectionRatio)[0];
        if (hit?.target instanceof HTMLElement) {
          const id = hit.target.dataset.section;
          if (id) setActive(id);
        }
      },
      { root: rootEl, rootMargin: "0px 0px -55% 0px", threshold: [0.2, 0.5] },
    );
    nodes.forEach((n) => io.observe(n));
    return () => io.disconnect();
  }, []);

  const scrollTo = (id: string) => {
    root.current?.querySelector(`[data-section="${id}"]`)?.scrollIntoView({ behavior: "smooth", block: "start" });
  };

  return (
    <div className="entry" ref={root} data-testid="structure-page">
      <section className="entry-hero" data-section="viewer">
        <div className="identity rise">
          <p className="kicker">{t.entryKicker}</p>
          <h1>{pinned[0]?.query ?? t.entryTitle}</h1>
          <p>{t.entryLead}</p>
          <button className="primary-btn" type="button" onClick={() => setPage("investigate")}>
            {t.openWorkbench}
          </button>
        </div>
        <div className="hero-mol rise">
          <StructureView
            title={t.mol}
            caption={gene?.structure?.alphafold?.model_id ?? t.molCaption}
            body={lock?.structure && lock.structure !== "pending SIFTS" ? lock.structure : t.emptyMol}
            alphafold={{
              url: gene?.structure?.alphafold?.public_cif ?? gene?.structure?.alphafold?.cif_url,
              residue: hit?.protein_pos ?? undefined,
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
            pocketResidues={pocketSource === "experimental" ? undefined : pocketResidues}
            pocketColor={pocketColor}
          />
        </div>
      </section>

      <nav className="section-nav" aria-label={t.navStructure}>
        {STRUCTURE_SECTIONS.map((sec) => (
          <button
            key={sec.id}
            type="button"
            className="section-link"
            aria-current={active === sec.id ? "location" : undefined}
            onClick={() => scrollTo(sec.id)}
          >
            {sec.label(t)}
          </button>
        ))}
      </nav>

      <section className="scroll-block" data-section="sequence">
        <h2>{t.secSequence}</h2>
        <p className="empty">
          {gene
            ? `${gene.uniprot.accession} · ${gene.uniprot.length ?? protein.length}`
            : t.emptySeq}
        </p>
        <div className="seq-lane" aria-hidden="true">
          {Array.from({ length: 48 }, (_, i) => (
            <span
              key={i}
              className={hit?.protein_pos === i + 1 ? "res-slot active" : "res-slot"}
            >
              {protein[i] ?? ""}
            </span>
          ))}
        </div>
      </section>
      <section className="scroll-block" data-section="domains">
        <h2>{t.secDomains}</h2>
        <p className="empty">{gene ? `${gene.uniprot.accession} · ${gene.uniprot.features.length}` : t.emptyDomains}</p>
        <div style={{ height: 120 }}>
          <ProteinStrip
            title={t.protein}
            caption={t.proteinCaption}
            length={gene?.uniprot.length}
            features={gene?.uniprot.features}
            lollipops={gene?.clinvar.lollipops}
            gnomadDots={gene?.gnomad?.strip?.sites}
            amStrip={gene?.alphamissense?.strip}
            activePos={hit?.protein_pos ?? undefined}
          />
        </div>
      </section>
      <section className="scroll-block" data-section="saturation">
        <h2>{t.secSaturation}</h2>
        <p className="empty">{t.satCaption}</p>
        <SaturationHeatmap
          symbol={gene?.symbol}
          aminoAcids={gene?.alphamissense?.saturation?.amino_acids}
          wt={gene?.alphamissense?.saturation?.wt}
          scores={gene?.alphamissense?.saturation?.scores}
          classes={gene?.alphamissense?.saturation?.classes}
          activePos={hit?.protein_pos ?? undefined}
          onPick={(query) => useWorkspace.getState().addCandidate(query)}
          empty={t.emptySaturation}
        />
      </section>
      <section className="scroll-block" data-section="pockets">
        <h2>{t.secPockets}</h2>
        <div className="chip-row" data-testid="pocket-source-structure">
          {(["experimental", "fpocket", "p2rank", "landfall"] as const).map((src) => (
            <button
              key={src}
              className="chip"
              type="button"
              aria-pressed={pocketSource === src}
              onClick={() => setPocketSource(src)}
            >
              {src === "experimental" ? t.pocketExperimental : src === "fpocket" ? "fpocket" : src === "p2rank" ? "P2Rank" : t.pocketLandfall}
            </button>
          ))}
        </div>
        {(() => {
          const kind = queryBindingKind(gene);
          if (kind === "none") return null;
          return (
            <p className="empty" data-testid="binding-badge">
              {kind === "experimental" ? t.pocketExperimentalSite : t.pocketPredicted}
            </p>
          );
        })()}
        {(() => {
          const row = demo?.index.superposition?.alphafold?.find((item) => item.accession === gene?.uniprot.accession);
          if (!row) return null;
          return (
            <p className="empty" data-testid="superposition-site">
              {`RMSD ${formatAuroc(row.rmsd_ca, t.none)} · n=${row.n_pairs ?? t.none} · ${row.confidence ?? row.status ?? t.none} · clash ${row.n_centers_within_2A_of_af_ca ?? t.none}`}
            </p>
          );
        })()}
        {pockets.length === 0 ? (
          <p className="empty">
            {pocketSource === "landfall"
              ? t.pocketLandfallPending
              : pocketSource === "experimental"
                ? t.emptyPocketsPage
                : t.pocketPredictedPending}
          </p>
        ) : (
          <div className={`table-wrap pocket-${pocketSource}`}>
            <table className="data-table">
              <thead>
                <tr>
                  <th>{pocketSource === "experimental" ? t.secLigands : t.pocketId}</th>
                  <th>{t.pocketResidues}</th>
                  <th>{pocketSource === "experimental" ? t.pocketAtoms : t.pocketScore}</th>
                  <th>{t.structure}</th>
                </tr>
              </thead>
              <tbody>
                {pockets.map((pocket, i) => (
                  <tr key={`${pocket.source ?? pocketSource}-${pocket.id ?? pocket.comp_id}-${pocket.asym_id ?? i}`}>
                    <td>
                      {pocketSource === "experimental"
                        ? `${pocket.comp_id}${pocket.name ? ` · ${pocket.name}` : ""}`
                        : pocket.id ?? pocket.comp_id}
                    </td>
                    <td>{pocket.n_residues ?? "—"}</td>
                    <td>
                      {pocketSource === "experimental"
                        ? (pocket.n_ligand_atoms ?? "—")
                        : pocket.score != null
                          ? String(pocket.score)
                          : "—"}
                    </td>
                    <td>
                      {pocket.mutation?.in_pocket ? t.pocketIn : t.pocketOut}
                      {pocket.mutation?.min_dist_to_ligand != null
                        ? ` · ${pocket.mutation.min_dist_to_ligand} Å`
                        : pocket.mutation?.min_dist_to_center != null
                          ? ` · ${pocket.mutation.min_dist_to_center} Å`
                          : ""}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
      </section>
      <section className="scroll-block" data-section="ligands">
        <h2>{t.secLigands}</h2>
        {expPockets.length === 0 ? (
          <p className="empty">{t.emptyLigandsPage}</p>
        ) : (
          <div className="table-wrap">
            <table className="data-table">
              <thead>
                <tr>
                  <th>{t.colCompound}</th>
                  <th>{t.colType}</th>
                  <th>{t.colEvidence}</th>
                </tr>
              </thead>
              <tbody>
                {expPockets.map((pocket) => (
                  <tr key={`lig-${pocket.comp_id}-${pocket.asym_id ?? ""}`}>
                    <td>
                      {pocket.name ?? pocket.comp_id}
                      {pocket.name ? ` (${pocket.comp_id})` : ""}
                    </td>
                    <td>{pocket.kind ?? "ligand"}</td>
                    <td>{gene?.structure?.experimental?.pdb_id ?? "PDB"}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        )}
      </section>
      <section className="scroll-block" data-section="mapping">
        <h2>{t.secMapping}</h2>
        <p className="empty">{t.emptyMappingPage}</p>
        <dl className="metrics">
          <div>
            <dt>{t.genome}</dt>
            <dd>{lock?.genome ?? t.lockEmpty}</dd>
          </div>
          <div>
            <dt>{t.cdna}</dt>
            <dd>{lock?.cdna ?? t.lockEmpty}</dd>
          </div>
          <div>
            <dt>{t.uniprot}</dt>
            <dd>{lock?.uniprot ?? t.lockEmpty}</dd>
          </div>
          <div>
            <dt>{t.structure}</dt>
            <dd>{lock?.structure ?? t.lockEmpty}</dd>
          </div>
        </dl>
      </section>
    </div>
  );
}

export function ChemistryPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const demo = useWorkspace((s) => s.demo);
  const activeQuery = useWorkspace((s) => s.activeQuery);
  const gene = activeGeneBundle({ demo, activeQuery });
  const [typeFilter, setTypeFilter] = useState("all");
  const [chemIndex, setChemIndex] = useState<number | null>(null);
  const queryMut = queryMutation(activeQuery);
  const muts = gene?.models?.l3?.mutations ?? [];
  const [mutFilter, setMutFilter] = useState<string>("query");
  const chosenMut = mutFilter === "query" ? queryMut : mutFilter;
  const activities = chemblActivities(gene).filter(
    (row) => typeFilter === "all" || row.standard_type === typeFilter,
  );
  const pairs = chemblPairs(gene);
  const impacts = chemblImpacts(gene, chosenMut).filter(
    (row) => typeFilter === "all" || row.standard_type === typeFilter,
  );
  const types = [
    ...new Set(
      [...chemblActivities(gene), ...chemblImpacts(gene)].map((row) => row.standard_type).filter(Boolean),
    ),
  ] as string[];
  const primary = gene?.chembl?.primary;
  const impactLabels = {
    experiment: t.l3Experiment,
    prediction: t.l3Prediction,
    drop: t.l3Drop,
    hold: t.l3Hold,
  };
  return (
    <div className="entry page-frame" data-testid="chemistry-page">
      <section className="scroll-block">
        <p className="kicker">{t.navChemistry}</p>
        <h1>{t.chem}</h1>
        <p>{t.chemPageLead}</p>
        <p className="empty">
          {primary
            ? `${primary.chembl_id} · ${primary.pref_name ?? ""} · ${primary.target_type ?? ""}`
            : t.emptyChem}
        </p>
        {gene?.chembl?.n_other_targets ? <p className="empty">{t.chemFamilyNote}</p> : null}
        {muts.length > 1 ? (
          <div className="chip-row">
            {muts.map((mut) => (
              <button
                key={mut}
                className="chip"
                type="button"
                aria-pressed={(mutFilter === "query" ? queryMut : mutFilter) === mut}
                onClick={() => setMutFilter(mut)}
              >
                {mut}
              </button>
            ))}
          </div>
        ) : null}
        {types.length > 0 ? (
          <div className="chip-row">
            <button className="chip" type="button" aria-pressed={typeFilter === "all"} onClick={() => setTypeFilter("all")}>
              all
            </button>
            {types.map((type) => (
              <button
                key={type}
                className="chip"
                type="button"
                aria-pressed={typeFilter === type}
                onClick={() => setTypeFilter(type)}
              >
                {type}
              </button>
            ))}
          </div>
        ) : null}
      </section>
      <div className="sheet rise">
        <CompoundTable
          title={t.chem}
          caption={gene?.chembl?.release ? `${t.chemCaption} · ${gene.chembl.release}` : t.chemCaption}
          columns={
            impacts.length
              ? [t.colCompound, t.colChembl, t.colType, t.colWtMut, t.colDelta, t.colImpact]
              : [t.colCompound, t.colChembl, t.colType, t.colActivity, t.colAssay, t.colEvidence]
          }
          rows={impacts.length ? impacts.map((row) => formatChemblImpact(row, impactLabels)) : activities.map(formatChemblActivity)}
          rowKinds={impacts.length ? impacts.map((row) => row.source) : undefined}
          selectedIndex={chemIndex}
          onRowClick={impacts.length ? setChemIndex : undefined}
          detail={
            impacts.length && chemIndex != null && impacts[chemIndex]
              ? impacts[chemIndex].source === "experiment"
                ? `${t.l3RowExperiment} ${impacts[chemIndex].pref_name || impacts[chemIndex].chembl_id} WT ${impacts[chemIndex].wt_pchembl ?? "—"} / mut ${impacts[chemIndex].mut_pchembl ?? "—"} · Δ ${impacts[chemIndex].delta_pchembl ?? "—"}`
                : t.l3RowPrediction
              : null
          }
        />
      </div>
      <section className="scroll-block">
        <h2>{t.chemPairs}</h2>
        <p className="empty">{impacts.length || pairs.length ? t.chemPairsCaption : t.chemNoPairs}</p>
        <p className="empty">{t.l3NotClinical}</p>
      </section>
      {pairs.length > 0 && !impacts.length ? (
        <div className="sheet rise">
          <CompoundTable
            title={t.chemPairs}
            caption={gene?.chembl?.mutation ?? ""}
            columns={[t.colCompound, t.colChembl, t.colType, t.colWtMut, t.colAssay, t.colEvidence]}
            rows={pairs.map(formatChemblPair)}
          />
        </div>
      ) : null}
    </div>
  );
}

export function ModelsPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  const demo = useWorkspace((s) => s.demo);
  const index = demo?.index;
  const setPage = useWorkspace((s) => s.setPage);
  const setActiveQuery = useWorkspace((s) => s.setActiveQuery);
  const gate = index?.l3_gate;
  const l3Value =
    gate?.n_triplets != null ? `${gate.n_triplets} · ${gate.result ?? ""}`.trim() : t.none;
  const l3 = index?.l3;
  const examples = index?.l3_examples ?? [];
  const impactLabels = {
    experiment: t.l3Experiment,
    prediction: t.l3Prediction,
    drop: t.l3Drop,
    hold: t.l3Hold,
  };
  const cards = [
    {
      title: t.modelMap,
      rows: [
        { body: t.metricVep, value: formatVepConcordance(index?.vep_compare, t.vepPending) },
        { body: t.metricVepCoding, value: formatVepCodingConcordance(index?.vep_compare, t.vepPending) },
        { body: t.metricSifts, value: formatSiftsConcordance(index?.sifts_check, t.siftsPending) },
      ],
    },
    {
      title: t.modelL1,
      rows: [
        { body: t.metricAuroc, value: formatAuroc(index?.l1?.gbdt_auroc, t.l1Pending) },
        { body: t.l1Ci, value: formatCi(index?.l1?.gbdt_auroc_ci, t.none) },
        { body: t.metricAuprc, value: formatAuroc(index?.l1?.gbdt_auprc, t.none) },
        { body: t.metricGnnAuroc, value: formatAuroc(index?.l1?.gnn_auroc, t.none) },
        { body: t.modelVersion, value: index?.l1?.model_version ?? t.none },
      ],
    },
    {
      title: t.modelL2,
      rows: [
        { body: t.metricAuroc, value: formatAuroc(index?.l2?.gbdt_auroc, t.l2Pending) },
        { body: t.metricAuprc, value: formatAuroc(index?.l2?.gbdt_auprc, t.none) },
        { body: t.metricGnnAuroc, value: formatAuroc(index?.l2?.gnn_auroc, t.none) },
        { body: t.metricFpocket, value: formatAuroc(index?.l2?.fpocket_auroc, t.none) },
        { body: t.metricP2rank, value: formatAuroc(index?.l2?.p2rank_auroc, t.none) },
        { body: t.metricPocketRecall, value: formatAuroc(index?.l2?.mean_pocket_recall, t.none) },
        { body: t.metricB0Cons, value: formatAuroc(index?.l2?.b0_conservation_auroc, t.none) },
        { body: t.metricHoldout, value: index?.l2?.n_test == null ? t.none : String(index.l2.n_test) },
      ],
    },
    {
      title: t.modelL3,
      rows: [
        { body: t.metricPairs, value: l3Value },
        { body: t.modelVersion, value: l3?.model_version ?? t.none },
        { body: t.l3RuleAuroc, value: formatAuroc(l3?.target_rule_auroc, t.none) },
        { body: t.l3GbdtAuroc, value: formatAuroc(l3?.target_gbdt_auroc, t.none) },
        { body: t.l3ScaffoldAuroc, value: formatAuroc(l3?.scaffold_gbdt_auroc, t.none) },
      ],
    },
  ];
  return (
    <div className="entry page-frame" data-testid="models-page">
      <section className="scroll-block">
        <p className="kicker">{t.navModels}</p>
        <h1>{t.navModels}</h1>
        <p>{t.modelsPageLead}</p>
      </section>
      <div className="model-grid">
        {cards.map((card) => (
          <article key={card.title} className="model-card rise">
            <h2>{card.title}</h2>
            <dl className="metrics">
              {card.rows.map((row) => (
                <div key={row.body}>
                  <dt>{row.body}</dt>
                  <dd>{row.value}</dd>
                </div>
              ))}
            </dl>
          </article>
        ))}
      </div>
      {index?.l1?.calibration_gbdt?.length ? (
        <section className="scroll-block" data-testid="l1-calibration">
          <h2>{t.l1Calibration}</h2>
          {(index.l1.calibration_gbdt ?? []).map((bin) => (
            <p key={`${bin.bin_left}-${bin.bin_right}`} className="empty">
              {`${bin.bin_left}–${bin.bin_right} · pred ${formatAuroc(bin.mean_pred, t.none)} · pos ${formatAuroc(bin.frac_pos, t.none)} · n=${bin.n ?? t.none}`}
            </p>
          ))}
        </section>
      ) : null}
      {index?.l1?.ablation ? (
        <section className="scroll-block" data-testid="l1-ablation">
          <h2>{t.l1Ablation}</h2>
          <p className="empty">
            {Object.entries(index.l1.ablation)
              .map(([name, row]) => `${name} ${formatAuroc(row.auroc, t.none)}`)
              .join(" · ")}
          </p>
        </section>
      ) : null}
      {index?.l1?.roc?.length ? (
        <section className="scroll-block" data-testid="l1-curves">
          <h2>{t.l1Curves}</h2>
          <svg viewBox="0 0 100 100" width="180" height="180" role="img" aria-label="ROC">
            <path
              d={(index.l1.roc ?? []).map((p, i) => `${i ? "L" : "M"} ${p.x * 100} ${(1 - p.y) * 100}`).join(" ")}
              fill="none"
              stroke="currentColor"
            />
          </svg>
          <svg viewBox="0 0 100 100" width="180" height="180" role="img" aria-label="PR">
            <path
              d={(index.l1.pr ?? []).map((p, i) => `${i ? "L" : "M"} ${p.x * 100} ${(1 - p.y) * 100}`).join(" ")}
              fill="none"
              stroke="currentColor"
            />
          </svg>
        </section>
      ) : null}
      {index?.l1?.set_sizes?.length ? (
        <section className="scroll-block" data-testid="l1-set-sizes">
          <h2>{t.l1SetSizes}</h2>
          <p className="empty">
            {index.l1.set_sizes.map((row) => `${row.size}: ${row.n}`).join(" · ")}
          </p>
        </section>
      ) : null}
      {index?.l1_evo?.calibration_gbdt?.length ? (
        <section className="scroll-block" data-testid="l1-evo-calibration">
          <h2>{t.l1EvoCalibration}</h2>
          {(index.l1_evo.calibration_gbdt ?? []).map((bin) => (
            <p key={`evo-${bin.bin_left}-${bin.bin_right}`} className="empty">
              {`${bin.bin_left}–${bin.bin_right} · pred ${formatAuroc(bin.mean_pred, t.none)} · pos ${formatAuroc(bin.frac_pos, t.none)} · n=${bin.n ?? t.none}`}
            </p>
          ))}
        </section>
      ) : null}
      {index?.l1_evo?.roc?.length ? (
        <section className="scroll-block" data-testid="l1-evo-curves">
          <h2>{t.l1EvoCurves}</h2>
          <svg viewBox="0 0 100 100" width="180" height="180" role="img" aria-label="l1-evo ROC">
            <path
              d={(index.l1_evo.roc ?? []).map((p, i) => `${i ? "L" : "M"} ${p.x * 100} ${(1 - p.y) * 100}`).join(" ")}
              fill="none"
              stroke="currentColor"
            />
          </svg>
          <svg viewBox="0 0 100 100" width="180" height="180" role="img" aria-label="l1-evo PR">
            <path
              d={(index.l1_evo.pr ?? []).map((p, i) => `${i ? "L" : "M"} ${p.x * 100} ${(1 - p.y) * 100}`).join(" ")}
              fill="none"
              stroke="currentColor"
            />
          </svg>
        </section>
      ) : null}
      {index?.l1_evo?.set_sizes?.length ? (
        <section className="scroll-block" data-testid="l1-evo-set-sizes">
          <h2>{t.l1EvoSetSizes}</h2>
          <p className="empty">
            {index.l1_evo.set_sizes.map((row) => `${row.size}: ${row.n}`).join(" · ")}
            {index.l1_evo.mean_set_size != null ? ` · mean ${formatAuroc(index.l1_evo.mean_set_size, t.none)}` : ""}
            {index.l1_evo.eval_coverage != null ? ` · cov ${formatAuroc(index.l1_evo.eval_coverage, t.none)}` : ""}
          </p>
        </section>
      ) : null}
      {index?.public_reproductions?.length ? (
        <section className="scroll-block" data-testid="public-reproductions">
          <h2>{t.publicReproductions}</h2>
          {index.public_reproductions.map((row) => (
            <p key={row.id} className="empty">{`${row.id ?? ""} ${row.summary ?? ""}`}</p>
          ))}
        </section>
      ) : null}
      {index?.failed_gates?.length ? (
        <section className="scroll-block" data-testid="failed-gates">
          <h2>{t.failedGates}</h2>
          {index.failed_gates.map((row) => (
            <p key={`${row.task}-${row.summary}`} className="empty">{`${row.task ?? ""} ${row.status ?? ""} ${row.summary ?? ""}`}</p>
          ))}
        </section>
      ) : null}
      {index?.adopted_variants?.length ? (
        <section className="scroll-block" data-testid="adopted-variants">
          <h2>{t.adoptedVariants}</h2>
          {index.adopted_variants.map((row) => (
            <p key={`${row.task}-${row.summary}`} className="empty">{`${row.task ?? ""} ${row.status ?? ""} ${row.model_version ?? ""} ${row.summary ?? ""}`}</p>
          ))}
        </section>
      ) : null}
      {index?.external_checks?.length ? (
        <section className="scroll-block" data-testid="external-checks">
          <h2>{t.externalChecks}</h2>
          {index.external_checks.map((row) => (
            <p key={row.id} className="empty">{`${row.id ?? ""} ${row.summary ?? ""}`}</p>
          ))}
        </section>
      ) : null}
      {index?.pocket_recall_drugs?.length ? (
        <section className="scroll-block" data-testid="pocket-recall">
          <h2>{t.pocketRecallTable}</h2>
          <p className="empty">
            {index.pocket_recall_drugs
              .map(
                (row) =>
                  `${row.label ?? row.symbol ?? row.uniprot} n=${row.n_experimental ?? row.n_experimental_residues ?? t.none} Landfall ${formatAuroc(row.landfall_recall, t.none)} fpocket ${formatAuroc(row.fpocket_recall ?? row.fpocket_recall_top3, t.none)} P2Rank ${formatAuroc(row.p2rank_recall ?? row.p2rank_recall_top3, t.none)}`,
              )
              .join(" · ")}
          </p>
        </section>
      ) : null}
      {index?.superposition ? (
        <section className="scroll-block" data-testid="superposition">
          <h2>{t.superpositionMean}</h2>
          <p className="empty">
            {`${formatAuroc(index.superposition.experimental_rmsd_mean, t.none)} · AF ${index.superposition.n_af ?? 0}`}
          </p>
          {index.superposition.abl1_kinase_domain ? (
            <p className="empty">
              {`ABL1 ${index.superposition.abl1_kinase_domain.domain_range?.join("–") ?? ""} RMSD ${formatAuroc(index.superposition.abl1_kinase_domain.domain_rmsd_ca, t.none)} · ${index.superposition.abl1_kinase_domain.core_reading ?? index.superposition.abl1_kinase_domain.reading ?? t.none}`}
            </p>
          ) : null}
          <p className="empty">
            {(index.superposition.experimental ?? [])
              .map((row) => `${row.accession} ${formatAuroc(row.rmsd_ca, row.status ?? t.none)} n=${row.n_pairs ?? t.none}`)
              .join(" · ")}
          </p>
        </section>
      ) : null}
      {index?.gold_standard ? (
        <section className="scroll-block" data-testid="gold-standard">
          <h2>gold</h2>
          <p className="empty">{`${index.gold_standard.n_mapped ?? 0} / ${index.gold_standard.n_queries ?? 0}`}</p>
        </section>
      ) : null}
      {(index?.l1?.fail_cases?.length || index?.l3?.per_target_test?.length) ? (
        <section className="scroll-block">
          {index?.l1?.fail_cases?.length ? (
            <>
              <h2>{t.l1FailCases}</h2>
              <p className="empty">
                {(index.l1.fail_cases ?? []).slice(0, 20).map((row) => {
                  const label = `${row.symbol ?? "?"} ${row.aa_ref ?? ""}${row.protein_pos ?? ""}${row.aa_alt ?? ""}`;
                  const query = `${row.symbol ?? ""} ${row.aa_ref ?? ""}${row.protein_pos ?? ""}${row.aa_alt ?? ""}`.trim();
                  const known = Boolean(row.symbol && index.genes?.includes(row.symbol) && demo?.queries.some((item) => item.query === query));
                  if (!known) return <span key={label}>{`${label} ${row.kind ?? ""} · `}</span>;
                  return (
                    <button
                      key={label}
                      type="button"
                      className="primary-btn"
                      onClick={() => {
                        setActiveQuery(query);
                        setPage("investigate");
                      }}
                    >
                      {label}
                    </button>
                  );
                })}
              </p>
            </>
          ) : null}
          {index?.l3?.per_target_test?.length ? (
            <>
              <h2>{t.l3PerTarget}</h2>
              <p className="empty">
                {(index.l3.per_target_test ?? [])
                  .slice(0, 20)
                  .map((row) => `${row.accession} n=${row.n} pos=${row.n_pos}`)
                  .join(" · ")}
              </p>
            </>
          ) : null}
        </section>
      ) : null}
      {examples.length ? (
        <section className="scroll-block">
          <h2>{t.l3Examples}</h2>
          <p className="empty">{t.l3NotClinical}</p>
          {examples.map((ex) => (
            <div key={`${ex.symbol}-${ex.mutation}`} className="sheet rise" style={{ marginTop: 12 }}>
              <CompoundTable
                title={`${ex.symbol ?? ""} ${ex.mutation ?? ""}`}
                caption={`${ex.n_pos_all ?? 0}/${ex.n_pairs_all ?? 0} · ${ex.split ?? ""}`}
                columns={[t.colCompound, t.colChembl, t.colType, t.colWtMut, t.colDelta, t.colImpact]}
                rows={(ex.impacts ?? []).map((row) => formatChemblImpact(row, impactLabels))}
                rowKinds={(ex.impacts ?? []).map((row) => row.source)}
              />
            </div>
          ))}
        </section>
      ) : null}
    </div>
  );
}

export function AboutPage() {
  const t = copy[useWorkspace((s) => s.lang)];
  return (
    <div className="entry page-frame" data-testid="about-page">
      <section className="scroll-block">
        <p className="kicker">{t.about}</p>
        <h1>{t.aboutTitle}</h1>
        <p>{t.aboutBody}</p>
        <p>{t.aboutLicense}</p>
        <p>{t.statusDisclaimer}</p>
      </section>
    </div>
  );
}
