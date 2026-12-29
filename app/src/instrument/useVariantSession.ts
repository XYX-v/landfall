import { useEffect, useMemo, useState } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { patchParams } from "../lib/url";
import { findQuery, mutationOf, activeConsequence, searchQueries, comparePartner } from "../lib/query";
import { useGene, useL1, useL2, useStructure } from "../lib/data";
import { fmt } from "../lib/format";
import { download, safeName, sessionCsv, sessionHtml, sessionJson, sessionScript, type Session } from "../lib/export";
import { markTourSeen, tourSteps } from "../lib/tour";
import { parseVariantSection, type VariantSection } from "../lib/section";
import { atQueryMatches, fiveWay } from "../lib/landing";
import { impactsForMutation } from "../lib/pair";
import { resolveMutation, suggestAlts } from "../lib/lookup";

export function useVariantSession() {
  const route = useRoute();
  const { t, lang, queries, index, meta, showToast, lookup, fullSet, dataError } = useApp();
  const symbol = (route.segments[1] ?? "").toUpperCase();
  const mut = (route.segments[2] ?? "").toUpperCase();
  const q = findQuery(queries, symbol, mut);

  /** No full record: can the bundled sequence still place this substitution? */
  const derived = useMemo(
    () => (q || !lookup ? null : resolveMutation(lookup, symbol, mut)),
    [q, lookup, symbol, mut],
  );
  const suggestions = useMemo(() => {
    if (q || !derived || derived.ok) return [];
    const pos = "pos" in derived ? derived.pos : null;
    if (!derived.gene || pos == null) return [];
    return suggestAlts(lookup, derived.gene.symbol, pos, null, fullSet, 6);
  }, [q, derived, lookup, fullSet]);
  const geneState = useGene(q?.gene ?? null);
  const gene = geneState.data;
  const l1State = useL1(q?.gene ?? null);
  const l2State = useL2(q?.gene ?? null);
  const structureState = useStructure(q?.gene ?? null);
  const [tid, setTid] = useState<string | null>(null);
  const [active, setActive] = useState<VariantSection>(() => parseVariantSection(route.params.get("sec")));
  const [expandAll, setExpandAll] = useState(() => route.params.get("view") === "all");
  const [tourStep, setTourStep] = useState<number | null>(null);
  const steps = useMemo(() => tourSteps(t), [t]);

  useEffect(() => {
    const urlT = route.params.get("t");
    if (urlT) setTid(urlT);
    else if (q) setTid(q.active_transcript_id ?? q.consequences.find((c) => c.is_mane)?.transcript_id ?? null);
  }, [q?.query, route.params.get("t")]);

  useEffect(() => {
    if (!q) return;
    if (route.params.get("tour") === "1") setTourStep(0);
  }, [q?.query, route.params.get("tour")]);

  useEffect(() => {
    setActive(parseVariantSection(route.params.get("sec")));
    setExpandAll(route.params.get("view") === "all");
  }, [route.params.get("sec"), route.params.get("view")]);

  const tourSection = tourStep !== null ? steps[tourStep]?.id ?? null : null;
  const viewActive = tourSection ?? active;

  useEffect(() => {
    if (tourStep === null) return;
    const id = steps[tourStep]?.id;
    if (!id) return;
    const sec = parseVariantSection(id);
    if (expandAll) setExpandAll(false);
    if (active !== sec) setActive(sec);
    patchParams({ sec: sec === "overview" ? null : sec, view: null });
  }, [tourStep, steps]);

  const startTour = () => {
    setExpandAll(false);
    setTourStep(0);
    patchParams({ tour: "1", view: null, sec: null });
  };
  const closeTour = () => {
    markTourSeen();
    if (tourStep !== null) {
      const id = steps[tourStep]?.id;
      if (id) setActive(parseVariantSection(id));
    }
    setTourStep(null);
    patchParams({ tour: null });
  };

  const selectSection = (id: VariantSection) => {
    setActive(id);
    patchParams({ sec: id === "overview" ? null : id, view: expandAll ? "all" : null });
  };

  const toggleExpandAll = () => {
    const next = !expandAll;
    setExpandAll(next);
    patchParams({ view: next ? "all" : null });
  };

  const transcriptId = tid ?? q?.active_transcript_id ?? gene?.active_transcript_id ?? "";
  const transcript = useMemo(
    () => gene?.transcripts.find((x) => x.transcript_id === transcriptId) ?? null,
    [gene, transcriptId],
  );
  const consequence = useMemo(() => {
    if (!q) return null;
    return q.consequences.find((c) => c.transcript_id === transcriptId) ?? activeConsequence(q);
  }, [q, transcriptId]);
  const pos = consequence?.protein_pos ?? q?.parsed.aa_pos ?? null;
  const aaAlt = consequence?.aa_alt ?? q?.parsed.aa_alt ?? null;
  const aaRef = consequence?.aa_ref ?? q?.parsed.aa_ref ?? null;
  const uniprotConsistent = transcript?.matches_uniprot_sequence !== false;

  const l1Cell = useMemo(() => {
    if (!l1State.data || pos === null) return null;
    return l1State.data.cells.find((c) => c.pos === pos && (!aaAlt || c.alt === aaAlt)) ?? null;
  }, [l1State.data, pos, aaAlt]);
  const l1Value = l1Cell?.p_gbdt !== null && l1Cell?.p_gbdt !== undefined ? l1Cell.p_gbdt : null;
  const transcriptScoresApply = !!consequence?.in_cds && consequence?.so_term !== "reference_mismatch";
  const l1ForTranscript = transcriptScoresApply ? l1Value : null;
  const atQuery = gene?.models?.l1?.at_query ?? null;
  const atHit = atQueryMatches(atQuery, pos, aaAlt);
  const l1Origin = atHit ? atQuery?.origin ?? null : null;
  const pGnn = transcriptScoresApply && atHit ? atQuery?.p_gnn ?? null : null;
  const neighbors10A = atHit ? atQuery?.neighbors_10A ?? [] : [];

  const l2Residue = useMemo(() => {
    if (!l2State.data || pos === null) return null;
    return l2State.data.residues.find((r) => r.pos === pos) ?? null;
  }, [l2State.data, pos]);
  const l2Map = useMemo(() => {
    if (!l2State.data) return null;
    const m = new Map<number, number>();
    for (const r of l2State.data.residues) if (r.p_gbdt !== null && r.p_gbdt !== undefined) m.set(r.pos, r.p_gbdt);
    return m;
  }, [l2State.data]);

  const impactInfo = useMemo(() => {
    if (!q) return null;
    const m = mutationOf(q);
    const bundleImpacts = impactsForMutation(gene?.chembl?.impacts, m);
    if (gene?.chembl?.mutation === m && bundleImpacts.length > 0) {
      return { impacts: bundleImpacts, source: `demo-data/genes/${gene.symbol}.json`, field: "chembl.impacts", fromL3Examples: false };
    }
    const ex = index?.l3_examples?.find((e: { symbol?: string; mutation?: string; impacts?: unknown[] }) => e.symbol === q.gene && e.mutation === m);
    if (ex?.impacts?.length) {
      return { impacts: ex.impacts, source: "demo-data/index.json", field: "l3_examples[].impacts", fromL3Examples: true };
    }
    return null;
  }, [q, gene, index]);

  const domain = useMemo(() => {
    if (!gene || pos === null) return null;
    const feats = gene.uniprot.features.filter((f) => f.begin <= pos && f.end >= pos);
    return feats.find((f) => f.type === "Domain") ?? feats.find((f) => f.type === "Region") ?? feats[0] ?? null;
  }, [gene, pos]);

  const pocketDistance = useMemo(() => {
    if (!gene || pos === null) return null;
    for (const p of gene.structure?.experimental?.pockets?.pockets ?? []) {
      if (!p.mutation || p.mutation.uniprot_pos !== pos) continue;
      const dist = p.mutation.min_dist_to_ligand ?? null;
      const inPocket = typeof p.mutation.in_pocket === "boolean" ? p.mutation.in_pocket : null;
      if (dist == null && inPocket == null) continue;
      return { dist, inPocket, comp: p.comp_id };
    }
    return null;
  }, [gene, pos]);

  const rmsd = useMemo(() => {
    const acc = gene?.uniprot?.accession;
    return meta?.checks?.superposition?.rows?.find((r: { accession?: string }) => r.accession === acc) ?? null;
  }, [meta, gene]);

  const maneBadge = transcript?.is_mane_select;
  const amAt = q?.alphamissense_at_site?.found ? q.alphamissense_at_site : null;
  const amValue = amAt && "am_pathogenicity" in (amAt as object) ? (amAt as { am_pathogenicity?: number }).am_pathogenicity : null;
  const amKlass = amAt && "am_class" in (amAt as object) ? (amAt as { am_class?: string }).am_class : null;
  const gnomadSite = q?.gnomad_at_site?.found
    ? q.gnomad_at_site?.chosen === "genome"
      ? q.gnomad_at_site.genome
      : q.gnomad_at_site?.exome ?? q.gnomad_at_site?.genome
    : null;

  const structureSentence = pocketDistance?.dist != null
    ? t("variant.summaryPocket", { dist: fmt(pocketDistance.dist, 2) })
    : structureState.data?.af
      ? t("variant.structureAvailable", { model: structureState.data.af.model_id })
      : structureState.data?.xp
        ? `PDB ${structureState.data.xp.pdb_id}`
        : t("variant.summaryNoStructure");

  const summary = !q
    ? ""
    : !consequence || !consequence.in_cds
      ? t("variant.summaryOutOfRange", {
          gene: q.gene,
          mut: mutationOf(q),
          transcript: transcript?.transcript_id ?? "—",
          length: transcript?.protein_length ?? consequence?.protein_pos ?? "—",
        })
      : consequence.so_term === "reference_mismatch"
        ? t("variant.summaryRefMismatch", {
            gene: q.gene,
            mut: mutationOf(q),
            transcript: transcript?.transcript_id ?? "—",
          })
        : domain
          ? t("variant.summaryText", {
              gene: q.gene,
              mut: mutationOf(q),
              transcript: transcript?.transcript_id ?? consequence?.transcript_id ?? "—",
              pos: pos ?? "—",
              domain: `${domain.description ?? domain.type} (${domain.begin}–${domain.end})`,
              structure: structureSentence,
            })
          : t("variant.summaryTextNoDomain", {
              gene: q.gene,
              mut: mutationOf(q),
              transcript: transcript?.transcript_id ?? consequence?.transcript_id ?? "—",
              pos: pos ?? "—",
              structure: structureSentence,
            });

  const amForTranscript = transcriptScoresApply ? amValue ?? null : null;
  const l2ForTranscript = transcriptScoresApply ? l2Residue?.p_gbdt ?? null : null;
  const experimentImpacts = (impactInfo?.impacts ?? []).filter((i) => i.source === "experiment");
  const landingFive = fiveWay({
    gbdt: l1ForTranscript,
    gnn: pGnn,
    am: amForTranscript,
    inPocket: pocketDistance?.inPocket ?? null,
    ligandDist: pocketDistance?.dist ?? null,
    chemblDrop: experimentImpacts.length ? experimentImpacts.filter((i) => i.y === 1).length : null,
    chemblN: experimentImpacts.length ? experimentImpacts.length : null,
  });

  const buildSession = (): Session | null => {
    if (!q || !gene) return null;
    return {
      schema: "landfall.session.v1",
      generated_at: new Date().toISOString(),
      language: lang,
      app: { name: "Landfall", version: "1.0.0", research_only: true },
      variant: {
        gene: q.gene,
        mutation: mutationOf(q),
        query: q.query,
        status: q.status,
        coordinates: q.coord_lock,
        transcript: {
          id: transcript?.transcript_id ?? consequence?.transcript_id ?? "",
          mane: !!transcript?.is_mane_select,
          protein_id: transcript?.protein_id ?? null,
          protein_length: transcript?.protein_length ?? 0,
          matches_uniprot: !!transcript?.matches_uniprot_sequence,
        },
        consequence,
      },
      scores: {
        l1: {
          model: gene.models?.l1?.model_version ?? "l1-evo-0.1",
          value: l1ForTranscript,
          wt: l1Cell?.wt ?? aaRef,
          alt: aaAlt,
          position: pos,
          origin: l1Origin,
          source: `demo-data/scores/l1_${gene.symbol}.json`,
        },
        l2: {
          model: l2State.data?.model_version ?? gene.models?.l2?.model_version ?? "l2-evo-0.3",
          value: l2ForTranscript,
          position: pos,
          missing: l2ForTranscript === null,
          source: `demo-data/scores/l2_${gene.symbol}.json`,
        },
        alphamissense: amForTranscript === null ? null : { value: amForTranscript, class: amKlass ?? null, source: `demo-data/genes/${gene.symbol}.json` },
        clinvar: (q.clinvar_at_site ?? []).map((c) => ({ id: c.clinvar_id, significance: c.clnsig ?? null, stars: c.stars ?? null })),
        gnomad: gnomadSite
          ? { af: gnomadSite.af ?? null, ac: gnomadSite.ac ?? null, an: gnomadSite.an ?? null, source: "demo-data/queries.json · gnomad_at_site" }
          : null,
      },
      compounds: {
        source: impactInfo?.source ?? `demo-data/genes/${gene.symbol}.json`,
        impacts: (impactInfo?.impacts ?? []).map((i: Record<string, unknown>) => ({
          chembl_id: (i.chembl_id as string) ?? null,
          name: (i.pref_name as string) ?? null,
          mutation: (i.mutation as string) ?? null,
          type: (i.standard_type as string) ?? null,
          wt_pchembl: (i.wt_pchembl as number) ?? null,
          mut_pchembl: (i.mut_pchembl as number) ?? null,
          delta_pchembl: (i.delta_pchembl as number) ?? null,
          drop10: i.y === 1,
          origin: (i.source as string) ?? "experiment",
          predictor: (i.predictor as string) ?? null,
        })),
      },
      structure: {
        alphafold: structureState.data?.af?.model_id ?? null,
        experimental_pdb: structureState.data?.xp?.pdb_id ?? null,
        lock: q.coord_lock?.structure ?? null,
        pocket_distance_A: pocketDistance?.dist ?? null,
        pocket_label: pocketDistance?.comp ?? null,
      },
      sources: [
        "demo-data/queries.json",
        `demo-data/genes/${gene.symbol}.json`,
        `demo-data/scores/l1_${gene.symbol}.json`,
        `demo-data/scores/l2_${gene.symbol}.json`,
        `structures/${gene.symbol}.json`,
        "results/l2_pocket_summary.json",
        "results/l2_v5_test.json",
      ],
    };
  };

  const doExport = (kind: "html" | "json" | "csv" | "sh") => {
    const s = buildSession();
    if (!s) return;
    const name = safeName(s);
    if (kind === "json") download(`${name}.json`, sessionJson(s), "application/json");
    if (kind === "csv") download(`${name}.csv`, sessionCsv(s), "text/csv");
    if (kind === "html") download(`${name}.html`, sessionHtml(s), "text/html");
    if (kind === "sh") download(`${name}_reproduce.sh`, sessionScript(s), "text/x-shellscript");
    showToast(t("export.done", { name: kind === "sh" ? `${name}_reproduce.sh` : `${name}.${kind}` }));
  };

  const otherQueries = queries.filter((x) => q && x.query !== q.query);
  const partner = q ? comparePartner(q.gene, mutationOf(q), queries) : { gene: "", mut: "" };
  const acc = gene?.uniprot?.accession ?? null;
  const afDb = acc ? `https://alphafold.ebi.ac.uk/entry/${acc}` : null;
  const pdbId = structureState.data?.xp?.pdb_id ?? q?.residue_hit?.pdb_id ?? null;
  const pdbe = pdbId ? `https://www.ebi.ac.uk/pdbe/entry/pdb/${pdbId.toLowerCase()}` : null;
  const alts = searchQueries(symbol, queries).slice(0, 5);

  return {
    t,
    symbol,
    mut,
    q,
    derived,
    dataError,
    suggestions,
    queries,
    gene,
    geneState,
    l1State,
    l2State,
    structureState,
    meta,
    index,
    transcriptId,
    transcript,
    consequence,
    pos,
    aaAlt,
    aaRef,
    uniprotConsistent,
    l1Cell,
    l1Value,
    l1ForTranscript,
    l1Origin,
    pGnn,
    neighbors10A,
    landingFive,
    l2Residue,
    l2Map,
    impactInfo,
    domain,
    pocketDistance,
    rmsd,
    maneBadge,
    amForTranscript,
    l2ForTranscript,
    transcriptScoresApply,
    summary,
    partner,
    otherQueries,
    acc,
    afDb,
    pdbId,
    pdbe,
    alts,
    active: viewActive,
    setActive,
    expandAll,
    tourStep,
    steps,
    setTid,
    setTourStep,
    startTour,
    closeTour,
    selectSection,
    toggleExpandAll,
    doExport,
  };
}
