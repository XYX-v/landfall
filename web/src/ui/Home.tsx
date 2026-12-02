import { useEffect, useMemo, useRef, useState } from "react";
import { findQuery } from "../data/select";
import { copy, LANDING_ENTRIES } from "../i18n";
import { useWorkspace } from "../store/workspace";
import { StructureView } from "./views";

type MetricCard = {
  id: string;
  label: string;
  results: string;
  demoFile: string;
  value: string | null;
};

type IndexDoc = {
  vep_compare?: { concordance?: number; n_concordant?: number; n_compared?: number };
  sifts_check?: { concordance?: number; n_concordant?: number; n_compared?: number };
  gold_standard?: { n_mapped?: number; n_queries?: number };
  public_reproductions?: Array<{ id?: string; summary?: string }>;
  superposition?: { experimental_rmsd_mean?: number };
  pocket_recall_drugs?: Array<{ landfall_recall?: number }>;
  genes?: string[];
  built_at?: string;
  chembl_release?: string;
};

function pct(n: number | undefined) {
  if (n == null || Number.isNaN(n)) return null;
  return `${(n * 100).toFixed(2)}%`;
}

function ratio(a?: number, b?: number) {
  if (a == null || b == null) return null;
  return `${a}/${b}`;
}

async function readJson(path: string): Promise<unknown | null> {
  try {
    const res = await fetch(path);
    if (!res.ok) return null;
    return res.json();
  } catch {
    return null;
  }
}

function metricValue(card: MetricCard): string {
  return card.value ?? `${copy.zh.unwritten}`;
}

export function Home() {
  const lang = useWorkspace((s) => s.lang);
  const t = copy[lang];
  const demo = useWorkspace((s) => s.demo);
  const pinQuery = useWorkspace((s) => s.pinQuery);
  const setPage = useWorkspace((s) => s.setPage);
  const reducedMotion = useWorkspace((s) => s.reducedMotion);
  const [heroQuery, setHeroQuery] = useState<string>(LANDING_ENTRIES[0]);
  const [phase, setPhase] = useState<"drop" | "focus" | "line">(reducedMotion ? "line" : "drop");
  const played = useRef(false);
  const [extraFiles, setExtraFiles] = useState<Record<string, unknown | null>>({});

  useEffect(() => {
    let alive = true;
    const names = [
      "gene_panel_250.json",
      "l1_evo_test.json",
      "l2_v5_test.json",
      "l2_external_validation.json",
      "l3_feasibility.json",
      "l2_pocket_summary.json",
    ];
    Promise.all(names.map((name) => readJson(`/demo-data/${name}`))).then((docs) => {
      if (!alive) return;
      const next: Record<string, unknown | null> = {};
      names.forEach((name, i) => {
        next[name] = docs[i];
      });
      setExtraFiles(next);
    });
    return () => {
      alive = false;
    };
  }, []);

  useEffect(() => {
    if (reducedMotion) {
      setPhase("line");
      return;
    }
    if (played.current) return;
    played.current = true;
    const a = window.setTimeout(() => setPhase("focus"), 280);
    const b = window.setTimeout(() => setPhase("line"), 560);
    return () => {
      window.clearTimeout(a);
      window.clearTimeout(b);
    };
  }, [reducedMotion]);

  const q = demo ? findQuery(demo.queries, heroQuery) : undefined;
  const gene = q?.gene && demo ? demo.genes[q.gene] : demo?.genes.BRAF;
  const residue =
    q?.consequences?.find((c) => c.is_mane)?.protein_pos ??
    (heroQuery.includes("V600") ? 600 : heroQuery.includes("T790") ? 790 : heroQuery.includes("T315") ? 315 : undefined);
  const resolved = q?.status === "resolved";

  const metrics: MetricCard[] = useMemo(() => {
    const idx = (demo?.index ?? {}) as IndexDoc;
    const vep = idx.vep_compare;
    const sifts = idx.sifts_check;
    const gold = idx.gold_standard;
    const pubs = idx.public_reproductions;
    const superpose = idx.superposition;
    const recall = idx.pocket_recall_drugs;
    const am = pubs?.find((row) => row.id === "alphamissense_clinvar");
    const kinase = pubs?.find((row) => row.id === "kinase_positions");
    const gnomad = pubs?.find((row) => row.id === "gnomad_constraint_clinvar");
    return [
      {
        id: "vep",
        label: t.metricVep,
        results: "results/consequence_vs_vep.json",
        demoFile: "demo-data/index.json · vep_compare.json",
        value: vep ? `${pct(vep.concordance) ?? t.unwritten}${vep.n_compared != null ? ` · ${ratio(vep.n_concordant, vep.n_compared)}` : ""}` : null,
      },
      {
        id: "sifts",
        label: t.metricSifts,
        results: "results/sifts_residue_check.json",
        demoFile: "demo-data/index.json · sifts_check.json",
        value: sifts ? `${pct(sifts.concordance) ?? t.unwritten}${sifts.n_compared != null ? ` · ${ratio(sifts.n_concordant, sifts.n_compared)}` : ""}` : null,
      },
      {
        id: "panel",
        label: "250 基因面板",
        results: "results/gene_panel_250.json",
        demoFile: "demo-data/gene_panel_250.json",
        value: extraFiles["gene_panel_250.json"] ? String((extraFiles["gene_panel_250.json"] as { n?: number }).n ?? "") : null,
      },
      {
        id: "gold",
        label: t.navAbout,
        results: "results/gold_standard.json",
        demoFile: "demo-data/index.json",
        value: gold ? ratio(gold.n_mapped, gold.n_queries) : null,
      },
      {
        id: "pub-am",
        label: "alphamissense_clinvar",
        results: "results/public_reproductions.json",
        demoFile: "demo-data/index.json",
        value: am?.summary ?? null,
      },
      {
        id: "pub-kin",
        label: "kinase_positions",
        results: "results/public_reproductions.json",
        demoFile: "demo-data/index.json",
        value: kinase?.summary ?? null,
      },
      {
        id: "pub-gn",
        label: "gnomad_constraint_clinvar",
        results: "results/public_reproductions.json",
        demoFile: "demo-data/index.json",
        value: gnomad?.summary ?? null,
      },
      {
        id: "l1",
        label: t.metricLandfallL1,
        results: "results/l1_evo_test.json",
        demoFile: "demo-data/l1_evo_test.json",
        value: null,
      },
      {
        id: "l2",
        label: t.metricLandfallL2,
        results: "results/l2_v5_test.json",
        demoFile: "demo-data/l2_v5_test.json",
        value: null,
      },
      {
        id: "l2x",
        label: t.externalChecks,
        results: "results/l2_external_validation.json",
        demoFile: "demo-data/l2_external_validation.json",
        value: null,
      },
      {
        id: "l3",
        label: t.metricLandfallL3,
        results: "results/l3_feasibility.json",
        demoFile: "demo-data/l3_feasibility.json",
        value: null,
      },
      {
        id: "super",
        label: t.superpositionMean,
        results: "results/superposition.json",
        demoFile: "demo-data/index.json",
        value: superpose?.experimental_rmsd_mean != null ? superpose.experimental_rmsd_mean.toFixed(3) : null,
      },
      {
        id: "pocket",
        label: t.metricPocketRecall,
        results: "results/pocket_recall_drugs.json",
        demoFile: "demo-data/index.json",
        value: recall?.length
          ? `${recall.length} sites · Landfall ${pct(recall.reduce((s, r) => s + (r.landfall_recall ?? 0), 0) / recall.length)}`
          : null,
      },
      {
        id: "pocket-sum",
        label: "l2_pocket_summary",
        results: "results/l2_pocket_summary.json",
        demoFile: "demo-data/l2_pocket_summary.json",
        value: null,
      },
    ];
  }, [demo, extraFiles, t]);

  const goExplore = () => {
    if (heroQuery) pinQuery(heroQuery);
    else setPage("explore");
  };

  return (
    <div className="home" data-testid="home-page">
      <section className="home-hero" data-phase={phase}>
        <div className="home-copy">
          <h1 className="home-title">{t.valueProp}</h1>
          <div className="home-cta-row">
            <button className="primary-btn home-cta" type="button" data-testid="start-explore" onClick={goExplore}>
              {t.startExplore}
            </button>
            <p className="home-hero-line" data-visible={phase === "line" || undefined}>
              {t.homeHeroLine}
            </p>
          </div>
        </div>
        <div className="home-stage" data-testid="home-hero">
          <StructureView
            title={t.mol}
            caption={gene?.structure?.alphafold?.model_id ?? t.homeHeroCaption}
            body={t.emptyMol}
            alphafold={{
              url: gene?.structure?.alphafold?.public_cif ?? gene?.structure?.alphafold?.cif_url,
              residue,
              label: gene?.structure?.alphafold?.model_id,
            }}
            forceModel="af"
            residueLabel={heroQuery.split(" ")[1] ?? "V600E"}
          />
          <div className="hero-needle" aria-hidden="true" data-phase={phase} />
        </div>
      </section>

      <section className="home-band home-steps" aria-labelledby="home-steps-title">
        <h2 id="home-steps-title">{t.homeStepsTitle}</h2>
        <ol className="step-list">
          <li>
            <b>①</b> {t.homeStep1}
          </li>
          <li>
            <b>②</b> {t.homeStep2}
          </li>
          <li>
            <b>③</b> {t.homeStep3}
          </li>
        </ol>
      </section>

      <section className="home-band home-examples" aria-labelledby="home-ex-title">
        <h2 id="home-ex-title">{t.homeExamplesTitle}</h2>
        <div className="example-row">
          {LANDING_ENTRIES.map((entry) => {
            const [geneName, mut] = entry.split(" ");
            const hit = demo ? findQuery(demo.queries, entry) : undefined;
            return (
              <button
                key={entry}
                className="example-pin"
                type="button"
                aria-label={entry}
                aria-pressed={heroQuery === entry}
                data-resolved={hit?.status === "resolved" || undefined}
                onClick={() => setHeroQuery(entry)}
              >
                <span className="example-gene">{geneName}</span>
                <span className="example-mut">{mut}</span>
                {demo && hit?.status !== "resolved" ? <small>{t.unresolvedParse}</small> : null}
              </button>
            );
          })}
        </div>
        {demo && !resolved && heroQuery ? <p className="home-note">{t.pendingParse}</p> : null}
      </section>

      <section className="home-band home-metrics" aria-labelledby="home-metrics-title">
        <h2 id="home-metrics-title">{t.homeMetricsTitle}</h2>
        <div className="metric-sheet">
          {metrics.map((row) => {
            const written = Boolean(row.value);
            return (
              <button
                key={row.id}
                className="metric-row"
                type="button"
                data-testid={`home-metric-${row.id}`}
                onClick={() => setPage(row.id.startsWith("l") || row.id === "pocket" ? "models" : row.id === "vep" || row.id === "sifts" ? "process" : "about")}
              >
                <span className="metric-label">{row.label}</span>
                <span className="metric-value" data-empty={!written || undefined}>
                  {written ? row.value : t.unwritten}
                </span>
                <span className="metric-src">
                  {written ? row.demoFile : `${t.fromFile} ${row.results}`}
                </span>
              </button>
            );
          })}
        </div>
      </section>

      <footer className="trust-bar" data-testid="trust-bar">
        <span>{t.statusDisclaimer}</span>
        <span>
          {demo?.index.assembly ?? "GRCh38"} · {demo?.index.built_at ?? t.pendingData} · {demo?.index.chembl_release ?? ""}
        </span>
        <span>
          {t.trustMit} · {t.trustChembl} · {t.trustAm}
        </span>
      </footer>
      <span hidden>{metricValue(metrics[0])}</span>
    </div>
  );
}
