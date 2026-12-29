import { useEffect, useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { asset, parseHash } from "../lib/url";
import { useJson } from "../lib/data";
import { fmt, fmtInt, fmtPct } from "../lib/format";
import { Badge, Loading, SectionHead, SourceChip } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import type { CoverageFile } from "../lib/types";

type PanelGene = {
  symbol: string;
  uniprot?: string;
  status: string;
  n: number;
  n_missing: number;
  missing: string | null;
  demo: boolean;
  model_version: string;
};

type PanelFile = {
  n_covered?: number;
  n_missing?: number;
  n_genes?: number;
  genes?: PanelGene[];
};

export function DataPage() {
  const { t, meta, index } = useApp();
  if (!meta) return <div className="container page"><Loading /></div>;
  const checks = meta.checks;
  const panel = meta.dataset;

  return (
    <div className="container page data-page">
      <header className="data-hero">
        <LabStrip />
        <h1 className="display">{t("data.titleFull")}</h1>
        <p className="lede">{t("data.sub")}</p>
        <div className="data-strip">
          <div>
            <span className="eyebrow">{t("data.assembled")}</span>
            <span className="mono">{meta.demo.assembly}</span>
          </div>
          <div>
            <span className="eyebrow">{t("data.chembl")}</span>
            <span className="mono">{meta.demo.chembl_release}</span>
          </div>
          <div>
            <span className="eyebrow">{t("data.entries")}</span>
            <span className="mono">{fmtInt(panel.manifest_entries)}</span>
          </div>
          <div>
            <span className="eyebrow">{t("data.status")}</span>
            <span className="mono">{panel.manifest_status === "partial" ? t("data.manifestPartial") : panel.manifest_status}</span>
          </div>
          <div>
            <span className="eyebrow">{t("data.built")}</span>
            <span className="mono">{meta.demo.built_at.slice(0, 10)}</span>
          </div>
          <div>
            <span className="eyebrow">{t("data.queries")}</span>
            <span className="mono">{fmtInt(meta.demo.queries)}</span>
          </div>
        </div>
      </header>

      <CoverageBoard />

      <section className="data-section">
        <SectionHead title={t("data.checks")} />
        <div className="check-grid">
          <div className="check-card">
            <span className="eyebrow">{t("data.vep")}</span>
            <span className="check-card__big mono">{checks.vep.n_concordant}/{checks.vep.n_compared}</span>
            <span className="mono tiny">{t("data.concordance")} {fmt(checks.vep.concordance, 3)} · {fmt(checks.vep.target, 3)}</span>
            <Badge tone={checks.vep.pass ? "good" : "bad"}>{checks.vep.pass ? t("data.pass") : t("data.fail")}</Badge>
            <p className="mono tiny muted">{t("data.codingSubset", { a: checks.vep.coding.n_concordant, b: checks.vep.coding.n_compared })}</p>
            <SourceChip path={checks.vep.source} field="n_compared / n_concordant" />
          </div>
          <div className="check-card">
            <span className="eyebrow">{t("data.sifts")}</span>
            <span className="check-card__big mono">{checks.sifts.n_concordant}/{checks.sifts.n_compared}</span>
            <span className="mono tiny">{t("data.concordance")} {fmt(checks.sifts.concordance, 3)} · {fmt(checks.sifts.target, 3)}</span>
            <Badge tone={checks.sifts.pass ? "good" : "bad"}>{checks.sifts.pass ? t("data.pass") : t("data.fail")}</Badge>
            <p className="mono tiny muted">{t("data.mismatchesKept", { n: checks.sifts.n_mismatches })}</p>
            <SourceChip path={checks.sifts.source} field="n_compared / n_concordant" />
          </div>
          <div className="check-card">
            <span className="eyebrow">{t("data.gold")}</span>
            <span className="check-card__big mono">{checks.gold.n_mapped}/{checks.gold.n_queries}</span>
            <span className="mono tiny">{t("data.mappedQueries")}</span>
            <Badge tone="amber">{t("data.goldManual")}</Badge>
            <p className="mono tiny muted">{t("data.unmappedStay")}</p>
            <SourceChip path={checks.gold.source} />
          </div>
          <div className="check-card">
            <span className="eyebrow">{t("home.repro.pub")}</span>
            <span className="check-card__big mono">{checks.reproductions.length}</span>
            <span className="mono tiny">{t("data.publicRepro")}</span>
            <Badge tone="good">≥3</Badge>
            <p className="mono tiny muted">{t("data.localVsPub")}</p>
            <SourceChip path="results/public_reproductions.json" />
          </div>
        </div>
      </section>

      <section className="data-section">
        <SectionHead
          title={t("data.goldTable")}
        />
        <div className="table-scroll">
          <table className="data-table">
            <thead>
              <tr>
                <th>{t("data.colGene")}</th>
                <th>{t("data.colMutation")}</th>
                <th>{t("data.colProtein")}</th>
                <th>HGVS c.</th>
                <th>HGVS p.</th>
                <th>{t("data.status")}</th>
                <th>{t("data.colDrugs")}</th>
              </tr>
            </thead>
            <tbody>
              {checks.gold.rows.map((r: any) => (
                <tr key={`${r.symbol}-${r.mutation}`}>
                  <td className="mono">{r.symbol}</td>
                  <td className="mono">{r.mutation}</td>
                  <td className="mono">{r.protein_pos ?? "—"}</td>
                  <td className="mono tiny">{r.hgvs_c ?? "—"}</td>
                  <td className="mono tiny">{r.hgvs_p ?? "—"}</td>
                  <td>
                    <Badge tone={r.status === "mapped" ? "good" : "amber"}>{r.status === "mapped" ? t("data.mapped") : t("data.unmapped")}</Badge>
                  </td>
                  <td className="tiny">{r.drugs?.length ? r.drugs.join(", ") : "—"}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <SourceChip path={checks.gold.source} field="rows[]" />
      </section>

      <section className="data-section">
        <SectionHead title={t("data.repro")} />
        <div className="repro-list-grid">
          {checks.reproductions.map((r: any) => (
            <div className="repro-row" key={r.id}>
              <span className="mono repro-row__id">{r.id}</span>
              <span className="mono tiny">{r.summary}</span>
              <SourceChip path={r.source} field={r.id} />
            </div>
          ))}
        </div>
      </section>

      <section className="data-section">
        <div className="data-two">
          <div>
            <SectionHead title={t("data.superposition")} />
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr><th>accession</th><th>PDB</th><th className="num">RMSD Å</th><th className="num">pairs</th><th>confidence</th></tr>
                </thead>
                <tbody>
                  {checks.superposition.rows.map((r: any) => (
                    <tr key={r.accession}>
                      <td className="mono">{r.accession}</td>
                      <td className="mono">{r.pdb_id}</td>
                      <td className={`num mono ${r.rmsd_ca > 5 ? "is-bad" : ""}`}>{fmt(r.rmsd_ca, 3)}</td>
                      <td className="num mono">{r.n_pairs}</td>
                      <td className="mono">{r.confidence ?? "—"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <p className="footnote mono">
              ABL1 full {fmt(checks.superposition.abl1_domain?.full_rmsd_ca, 2)} Å · domain {fmt(checks.superposition.abl1_domain?.domain_rmsd_ca, 2)} Å · {checks.superposition.abl1_domain?.reading ?? "—"}
            </p>
            <SourceChip path={checks.superposition.source} field="ligand_onto_alphafold" />
          </div>
          <div>
            <SectionHead title={t("data.pocketRecall")} />
            <div className="table-scroll">
              <table className="data-table">
                <thead>
                  <tr><th>pocket</th><th>PDB</th><th className="num">L2</th><th className="num">fpocket</th><th className="num">P2Rank</th></tr>
                </thead>
                <tbody>
                  {checks.pocket_recall.rows.map((r: any) => (
                    <tr key={`${r.label}-${r.pdb_id}`}>
                      <td>{r.label}</td>
                      <td className="mono">{r.pdb_id}</td>
                      <td className="num mono">{fmtPct(r.landfall_recall, 1)}</td>
                      <td className="num mono">{fmtPct(r.fpocket_recall, 1)}</td>
                      <td className="num mono">{fmtPct(r.p2rank_recall, 1)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <p className="footnote">L2 残基召回低于 fpocket。对照的是同一批实验残基。</p>
            <SourceChip path={checks.pocket_recall.source} />
          </div>
        </div>
      </section>

      <section className="data-section" id="panel-catalog">
        <SectionHead title={t("data.panel")} sub={t("data.panelSub")} />
        <p>
          <SourceChip path="docs/panel-support-matrix.md" kind="docs" label={t("data.matrixLink")} />
        </p>
        <div className="panel-grid">
          <div className="panel-card">
            <span className="eyebrow">{t("data.panelCard")}</span>
            <span className="mono panel-card__big">{panel.panel_250.n}</span>
            <span className="mono tiny">{panel.panel_250.rule}</span>
            <span className="mono tiny muted">{t("data.withUniprot", { n: panel.panel_250.n_with_uniprot })}</span>
            <SourceChip path={panel.panel_250.source} />
          </div>
          <div className="panel-card">
            <span className="eyebrow">{t("data.l1Coverage")}</span>
            <span className="mono panel-card__big">{panel.l1_panel.n_covered}<em>/{panel.l1_panel.n_panel}</em></span>
            <div className="coverage-bar"><span style={{ width: `${(panel.l1_panel.n_covered / panel.l1_panel.n_panel) * 100}%` }} /></div>
            <span className="mono tiny muted">
              {t("data.l1Reasons", { af: panel.l1_panel.reasons.no_af, uni: panel.l1_panel.reasons.no_uniprot, demo: panel.l1_panel.reasons.copied_demo })}
            </span>
            <SourceChip path={panel.l1_panel.source} />
          </div>
          <div className="panel-card">
            <span className="eyebrow">{t("data.l2Coverage")}</span>
            <span className="mono panel-card__big">{panel.l2_panel.n_covered}<em>/{panel.l2_panel.n_genes ?? panel.l2_panel.n_covered + panel.l2_panel.n_missing}</em></span>
            <div className="coverage-bar"><span style={{ width: `${(panel.l2_panel.n_covered / (panel.l2_panel.n_genes ?? panel.l2_panel.n_covered + panel.l2_panel.n_missing)) * 100}%` }} /></div>
            <span className="mono tiny muted">
              {t("data.l2Reasons", { missing: panel.l2_panel.n_missing, esm: panel.l2_panel.reasons.missing_esm_hidden, af: panel.l2_panel.reasons.no_af, uni: panel.l2_panel.reasons.no_uniprot })}
            </span>
            <SourceChip path={panel.l2_panel.source} />
          </div>
        </div>
        <PanelCatalog />
      </section>

      <section className="data-section">
        <SectionHead title={t("data.provenance")} />
        <div className="table-scroll">
          <table className="data-table provenance">
            <thead>
              <tr><th>{t("data.sourceCol")}</th><th>{t("data.version")}</th><th>{t("data.licenseCol")}</th><th>{t("data.usedFor")}</th></tr>
            </thead>
            <tbody>
              {[
                ["ClinVar GRCh38", "VCF", "NCBI data-use policy", "ClinVar at site; L1 labels"],
                ["UniProt Swiss-Prot", "REST", "CC BY 4.0", "protein features, sequence"],
                ["PDBe / SIFTS mmCIF", "1uwh, 4wd5, 7kyz, …", "CC0", "experimental structures, residue mapping"],
                ["AlphaFold DB", "model_v6", "CC BY 4.0", "full-length models, pLDDT"],
                ["AlphaMissense", "hg38 / aa substitutions", "CC BY 4.0", "external baseline; saturation map"],
                ["gnomAD", "v4.1 exomes", "CC0", "allele frequency, constraint"],
                ["GTEx", "v8", "GTEx attribution + version", "tissue expression"],
                ["ChEMBL", meta.demo.chembl_release, "CC BY-SA 3.0", "activities, WT/mutant pairs"],
                ["GENCODE", "v47", "Ensembl data terms", "transcripts, MANE"],
                ["IBM Plex", "1.1.0", "SIL OFL 1.1", "self-hosted fonts"],
                ["Landfall code", "1.1.0", "MIT", "this site"],
              ].map(([source, version, license, use]) => (
                <tr key={source}>
                  <td>{source}</td>
                  <td className="mono">{version}</td>
                  <td>{license}</td>
                  <td className="muted tiny">{use}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <div className="source-foot">
          <SourceChip path="reference/DATA_MANIFEST.json" />
          <SourceChip path="reference/NOTICE.md" />
          <SourceChip path="reference/LICENSE" />
        </div>
      </section>

      <section className="data-section">
        <SectionHead title={t("data.downloads")} />
        <div className="download-grid">
          {[
            ["demo-data/index.json", "index.json", "genes, queries, model summary"],
            ["demo-data/queries.json", "queries.json", "26 parsed records"],
            ["reference/DATA_MANIFEST.json", "DATA_MANIFEST.json", "versions, bytes, sha256"],
            ["reference/NOTICE.md", "NOTICE.md", "attribution and disclaimers"],
            ["reference/LICENSE", "LICENSE", "MIT"],
            ["reference/docs/evaluation.md", "evaluation.md", "evaluation rules"],
          ].map(([path, name, note]) => (
            <a className="download" key={path} href={asset(path)} target="_blank" rel="noreferrer">
              <span className="mono download__name">{name}</span>
              <span className="download__note">{note}</span>
              <span aria-hidden="true">↓</span>
            </a>
          ))}
        </div>
        <p className="page-foot mono">
          {index?.genes.length} genes · {index?.queries.length} queries · data built {meta.demo.built_at.slice(0, 10)} · manifest {panel.manifest_updated_at.slice(0, 10)}
        </p>
      </section>
    </div>
  );
}

function CoverageBoard() {
  const { t } = useApp();
  const file = useJson<CoverageFile>("demo-data/coverage.json");
  const cov = file.data;
  if (file.loading) return null;
  if (!cov) return null;
  const fields = Object.entries(cov.fields);
  return (
    <section className="data-section">
      <SectionHead title={t("data.coverage")} />
      <div className="coverage-board">
        <div className="check-card">
          <span className="eyebrow">{t("data.queries")}</span>
          <span className="check-card__big mono">{cov.n_queries}</span>
          <span className="mono tiny">{t("data.coverageGenes", { n: cov.n_genes })}</span>
        </div>
        {fields.map(([key, v]) => (
          <div className="check-card" key={key}>
            <span className="eyebrow">{key}</span>
            <span className="check-card__big mono">{v.present}<em>/{v.present + v.missing}</em></span>
            <span className="mono tiny muted">{t("data.fieldMissing")}: {v.missing}</span>
          </div>
        ))}
      </div>
      {cov.genes_without_query.length > 0 && (
        <p className="footnote">
          {t("data.noQueryGenes")}:{" "}
          {cov.genes_without_query.map((g) => (
            <a key={g} className="mono" href={`#/gene/${g}`}>
              {g}
            </a>
          ))}
        </p>
      )}
      <SourceChip path="demo-data/coverage.json" field="fields / genes_without_query" />
    </section>
  );
}

function PanelCatalog() {
  const { t, index } = useApp();
  const file = useJson<PanelFile>("reference/results/panel_l2_evo_precompute.json");
  const [q, setQ] = useState("");
  const [filter, setFilter] = useState<"all" | "demo" | "ok" | "missing">("all");
  const [showAll, setShowAll] = useState(false);
  const PAGE = 40;

  useEffect(() => {
    if (parseHash().params.get("view") !== "panel") return;
    window.setTimeout(() => document.getElementById("panel-catalog")?.scrollIntoView({ behavior: "smooth", block: "start" }), 40);
  }, [file.data]);

  const genes = file.data?.genes ?? [];
  const rows = useMemo(() => {
    const text = q.trim().toUpperCase();
    return genes.filter((g) => {
      if (filter === "demo" && !g.demo) return false;
      if (filter === "ok" && g.status !== "ok") return false;
      if (filter === "missing" && g.status === "ok") return false;
      if (text && !g.symbol.toUpperCase().includes(text) && !(g.uniprot ?? "").toUpperCase().includes(text)) return false;
      return true;
    });
  }, [genes, q, filter]);

  if (file.loading) return <Loading />;
  if (file.error || !genes.length) {
    return <p className="footnote muted">{t("data.panelLoadFail")}</p>;
  }

  const demoSet = new Set(index?.genes ?? []);

  return (
    <div className="panel-catalog">
      <div className="panel-catalog__bar">
        <input
          value={q}
          onChange={(e) => setQ(e.target.value)}
          placeholder={t("data.panelSearch")}
          aria-label={t("data.panelSearch")}
        />
        <div className="seg" role="tablist">
          {(["all", "demo", "ok", "missing"] as const).map((k) => (
            <button
              key={k}
              type="button"
              className={filter === k ? "is-on" : undefined}
              onClick={() => setFilter(k)}
            >
              {t(`data.panelFilter.${k}`)}
            </button>
          ))}
        </div>
        <span className="mono tiny muted">{t("data.panelShowing", { n: rows.length, total: genes.length })}</span>
      </div>
      <p className="footnote">{t("data.panelHonesty")}</p>
      <div className="table-scroll">
        <table className="data-table panel-table">
          <thead>
            <tr>
              <th>{t("common.gene")}</th>
              <th>UniProt</th>
              <th>{t("data.panelStatus")}</th>
              <th className="num">n</th>
              <th className="num">missing</th>
              <th>{t("data.panelDemo")}</th>
            </tr>
          </thead>
          <tbody>
            {(showAll ? rows : rows.slice(0, PAGE)).map((g) => {
              const canOpen = g.demo || demoSet.has(g.symbol);
              return (
                <tr key={g.symbol} className={g.status !== "ok" ? "is-missing-row" : undefined}>
                  <td className="mono">
                    {canOpen ? <a href={`#/gene/${g.symbol}`}>{g.symbol}</a> : g.symbol}
                  </td>
                  <td className="mono tiny">{g.uniprot ?? "—"}</td>
                  <td>
                    <Badge tone={g.status === "ok" ? "good" : "amber"}>{g.status === "ok" ? t("data.panelFilter.ok") : t("data.panelFilter.missing")}</Badge>
                  </td>
                  <td className="num mono">{g.n}</td>
                  <td className="num mono">{g.n_missing || "—"}</td>
                  <td className="tiny">
                    {canOpen ? (
                      <a href={`#/gene/${g.symbol}`}>{t("data.panelOpenGene")}</a>
                    ) : g.status === "ok" ? (
                      t("data.panelScoredNoDemo")
                    ) : (
                      t("data.panelNotWritten", { reason: g.missing ?? g.status })
                    )}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
      {rows.length > PAGE && (
        <button type="button" className="btn btn--ghost panel-more" onClick={() => setShowAll((v) => !v)}>
          {showAll
            ? t("data.panelLess")
            : t("data.panelMore", { shown: String(PAGE), total: String(rows.length) })}
        </button>
      )}
      <SourceChip path="results/panel_l2_evo_precompute.json" field="genes[]" />
    </div>
  );
}
