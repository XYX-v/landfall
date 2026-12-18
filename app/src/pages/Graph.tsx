import { useEffect, useMemo, useState } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { useJson } from "../lib/data";
import { download } from "../lib/export";
import { fmt } from "../lib/format";
import { Loading, SourceChip, cx } from "../components/ui";
import { LabStrip } from "../components/LabStrip";
import {
  GRAPH_PRESETS,
  activeGates,
  filterGraph,
  gateMissing,
  gatePass,
  geneScoped,
  graphCsv,
  type GateId,
  type GraphFilters,
  type GraphPack,
  type GraphRow,
} from "../lib/graph";

const PRESET_ORDER = ["egfr-intersect", "in-pocket", "l3-drop", "l1-am-both", "am-missing", "no-structure"] as const;

export function GraphPage() {
  const { t, showToast } = useApp();
  const route = useRoute();
  const pack = useJson<GraphPack>("demo-data/graph.json");
  const urlGene = (route.params.get("gene") || "").trim();
  const urlDrug = (route.params.get("drug") || "").trim();
  const fromUrl = !!(urlGene || urlDrug);
  const [preset, setPreset] = useState<string>(fromUrl ? "" : "egfr-intersect");
  const [gene, setGene] = useState(urlGene);
  const [drug, setDrug] = useState(urlDrug);
  const [flags, setFlags] = useState<GraphFilters>(fromUrl ? {} : GRAPH_PRESETS["egfr-intersect"]);

  useEffect(() => {
    if (urlGene) setGene(urlGene);
    if (urlDrug) setDrug(urlDrug);
    if (urlGene || urlDrug) {
      setPreset("");
      setFlags({});
    }
  }, [urlGene, urlDrug]);

  const applyPreset = (id: string) => {
    setPreset(id);
    const next = GRAPH_PRESETS[id] || {};
    setFlags({ ...next });
    setGene(next.gene || "");
    setDrug(next.drug || "");
  };

  const spec: GraphFilters = {
    ...flags,
    gene: gene.trim() || undefined,
    drug: drug.trim() || undefined,
  };
  const rows = useMemo(() => filterGraph(pack.data?.rows ?? [], spec), [pack.data, spec]);
  const gates = useMemo(() => activeGates(spec), [spec]);
  const matrixRows = useMemo(() => {
    const all = pack.data?.rows ?? [];
    if (spec.gene) return geneScoped(all, spec.gene);
    if (preset === "egfr-intersect") return geneScoped(all, "EGFR");
    return [];
  }, [pack.data, spec.gene, preset]);
  const showMatrix = matrixRows.length > 0 && gates.length > 0;
  const geneKey = (spec.gene || (preset === "egfr-intersect" ? "EGFR" : "")).trim().toUpperCase();

  const gateLabel = (row: GraphRow, gate: GateId) => {
    if (gate === "clinvar") {
      if (row.clnsig) return `${row.clnsig}${row.stars == null ? "" : ` ${row.stars}★`}`;
      return "—";
    }
    if (gate === "in_pocket") {
      if (row.in_pocket == null && row.ligand_dist == null) return "—";
      const pocket = row.in_pocket ? t("variant.pocketIn") : t("variant.pocketOut");
      return row.ligand_dist == null ? pocket : `${pocket} · ${fmt(row.ligand_dist, 2)} Å`;
    }
    if (gate === "l3_drop") return row.l3_n_pos == null ? "—" : String(row.l3_n_pos);
    const l1 = row.l1 == null ? "—" : fmt(row.l1, 3);
    const am = row.am == null ? "—" : fmt(row.am, 3);
    return `L1 ${l1} · AM ${am}`;
  };

  const exportCsv = () => {
    if (!rows.length) {
      showToast(t("graph.empty"));
      return;
    }
    download("landfall-graph.csv", graphCsv(rows), "text/csv;charset=utf-8");
  };

  if (pack.loading) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }

  return (
    <div className="container page graph-page">
      <header className="data-hero">
        <LabStrip />
        <h1 className="display">{t("graph.title")}</h1>
        <p className="lede">{t("graph.sub")}</p>
        <p className="muted">{t("graph.universe", { n: pack.data?.n ?? 0, hit: rows.length })}</p>
        <p className="lab-actions">
          <a className="btn btn--solid" href="#/disagree">
            {t("disagree.open")}
          </a>
        </p>
      </header>

      <section className="lab-filters">
        {PRESET_ORDER.map((id) => (
          <button key={id} type="button" className={cx("chip", preset === id && "is-on")} onClick={() => applyPreset(id)}>
            {t(`graph.preset.${id}`)}
          </button>
        ))}
      </section>
      <p className="muted">{preset === "egfr-intersect" ? t("graph.preset.egfrHint") : t("graph.filterHint")}</p>

      <div className="lab-actions">
        <label className="lab-label">
          {t("common.gene")}
          <input className="lab-search" value={gene} onChange={(e) => setGene(e.target.value)} placeholder="EGFR" />
        </label>
        <label className="lab-label">
          {t("graph.drug")}
          <input className="lab-search" value={drug} onChange={(e) => setDrug(e.target.value)} placeholder="DASATINIB" />
        </label>
        {(
          [
            ["in_pocket", "in_pocket"],
            ["l3_drop", "l3_drop"],
            ["am_and_l1", "am_and_l1"],
            ["am_missing", "am_missing"],
            ["no_structure", "no_structure"],
          ] as const
        ).map(([key, label]) => (
          <button
            key={key}
            type="button"
            className={cx("chip", flags[key] && "is-on")}
            onClick={() => {
              setPreset("");
              setFlags((f) => ({ ...f, [key]: !f[key] }));
            }}
          >
            {t(`graph.flag.${label}`)}
          </button>
        ))}
        <button
          type="button"
          className={cx("chip", flags.clinvar === "pathogenic" && "is-on")}
          onClick={() => {
            setPreset("");
            setFlags((f) => ({ ...f, clinvar: f.clinvar === "pathogenic" ? undefined : "pathogenic" }));
          }}
        >
          {t("graph.flag.pathogenic")}
        </button>
        <button type="button" className="btn btn--ghost" onClick={exportCsv}>
          {t("lab.exportCsv")}
        </button>
        {drug.trim() && (
          <a className="btn btn--ghost" href={`#/drug/${encodeURIComponent(drug.trim())}`}>
            {t("drug.openPage")}
          </a>
        )}
        {gene.trim() && (
          <a className="btn btn--ghost" href={`#/gene/${encodeURIComponent(gene.trim().toUpperCase())}`}>
            {t("gene.openPage")}
          </a>
        )}
      </div>

      {showMatrix && (
        <section className="lab-results">
          <h2>{t("graph.gates")}</h2>
          <p className="muted">{t("graph.gatesSub")}</p>
          <div className="table-wrap">
            <table className="mini-table gate-table">
              <thead>
                <tr>
                  <th>{t("lab.col.query")}</th>
                  {gates.map((gate) => (
                    <th key={gate}>{t(`graph.gate.${gate}`)}</th>
                  ))}
                  <th>{t("lab.col.open")}</th>
                </tr>
              </thead>
              <tbody>
                {matrixRows.map((row) => (
                  <tr key={row.query}>
                    <td className="mono">{row.query}</td>
                    {gates.map((gate) => {
                      const pass = gatePass(row, gate);
                      const missing = gateMissing(row, gate);
                      return (
                        <td
                          key={gate}
                          className={cx("gate-cell", pass && "is-pass", !pass && "is-fail", missing && "is-missing")}
                        >
                          <span className="mono tiny">{pass ? t("graph.gatePass") : missing ? t("graph.gateMissing") : t("graph.gateFail")}</span>
                          <span className="gate-detail">{gateLabel(row, gate)}</span>
                        </td>
                      );
                    })}
                    <td>
                      <a className="link-arrow" href={row.href}>
                        {t("action.open")}
                      </a>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div className="source-foot">
            {geneKey && <SourceChip path={`demo-data/genes/${geneKey}.json`} field="clinvar / pockets" />}
            {geneKey && <SourceChip path={`demo-data/scores/l1_${geneKey}.json`} field="p_gbdt" />}
            <SourceChip path="demo-data/catalog.json" field="alphamissense_at_site" />
            <SourceChip path="demo-data/index.json" field="l3_examples" />
          </div>
        </section>
      )}

      <section className="lab-results">
        <div className="table-wrap">
          <table className="mini-table">
            <thead>
              <tr>
                <th>{t("lab.col.query")}</th>
                <th>ClinVar</th>
                <th className="num">L1</th>
                <th className="num">AM</th>
                <th>{t("graph.pocket")}</th>
                <th>L3 ≥10×</th>
                <th>{t("lab.col.open")}</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((row) => (
                <tr key={row.query}>
                  <td>
                    <span className="mono">{row.query}</span>
                    {row.clnsig && <span className="lab-reason">{row.clnsig}</span>}
                  </td>
                  <td className="mono">{row.stars == null ? "—" : `${row.stars}★`}</td>
                  <td className="num mono">{row.l1 == null ? "—" : fmt(row.l1, 3)}</td>
                  <td className="num mono">{row.am == null ? "—" : fmt(row.am, 3)}</td>
                  <td>
                    {row.in_pocket == null ? "—" : row.in_pocket ? t("variant.pocketIn") : t("variant.pocketOut")}
                    {row.ligand_dist != null ? ` · ${fmt(row.ligand_dist, 2)} Å` : ""}
                  </td>
                  <td className="mono">{row.l3_n_pos == null ? "—" : row.l3_n_pos}</td>
                  <td>
                    <a className="link-arrow" href={row.href}>
                      {t("action.open")}
                    </a>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        {!rows.length && (
          <p className="muted">
            {preset === "egfr-intersect" ? t("graph.egfrZero") : t("graph.empty")}
          </p>
        )}
      </section>

      <section className="course-section">
        <h2>{t("graph.questions")}</h2>
        <ol className="guide-steps">
          <li>
            <div>
              <h3>{t("graph.q1")}</h3>
              <p>{t("graph.a1")}</p>
            </div>
          </li>
          <li>
            <div>
              <h3>{t("graph.q2")}</h3>
              <p>{t("graph.a2")}</p>
            </div>
          </li>
          <li>
            <div>
              <h3>{t("graph.q3")}</h3>
              <p>{t("graph.a3")}</p>
            </div>
          </li>
        </ol>
      </section>
      <p className="lab-foot-disc" role="note">
        {t("footer.disclaimer")}
      </p>
    </div>
  );
}
