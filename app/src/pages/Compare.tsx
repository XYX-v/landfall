import { useEffect, useMemo } from "react";
import { useRoute } from "../lib/router";
import { useApp } from "../lib/store";
import { navigate } from "../lib/url";
import { findQuery, humanStructureLock, mutationOf } from "../lib/query";
import { useGene, useL1, useL2, useStructure } from "../lib/data";
import { activeConsequence } from "../lib/query";
import { clnsig, fmt, fmtAf, fmtStars } from "../lib/format";
import { download } from "../lib/export";
import { SourceChip } from "../components/ui";
import { HeroTrace } from "../components/HeroTrace";
import { ScoreStrip } from "../instrument/ScoreStrip";

function parseSide(v: string | null): { gene: string; mut: string } | null {
  if (!v) return null;
  const [gene, mut] = v.split(":");
  if (!gene || !mut) return null;
  return { gene: gene.toUpperCase(), mut: mut.toUpperCase() };
}

export function Compare() {
  const route = useRoute();
  const { t, lang, queries, index, showToast } = useApp();
  const leftKey = route.params.get("left");
  const rightKey = route.params.get("right");
  useEffect(() => {
    if (leftKey || rightKey) return;
    navigate("/compare?left=BRAF:V600E&right=EGFR:T790M", { replace: true });
  }, [leftKey, rightKey]);
  const left = parseSide(leftKey);
  const right = parseSide(rightKey);
  const lq = left ? findQuery(queries, left.gene, left.mut) : null;
  const rq = right ? findQuery(queries, right.gene, right.mut) : null;
  const lg = useGene(lq?.gene ?? null);
  const rg = useGene(rq?.gene ?? null);
  const ll1 = useL1(lq?.gene ?? null);
  const rl1 = useL1(rq?.gene ?? null);
  const ll2 = useL2(lq?.gene ?? null);
  const rl2 = useL2(rq?.gene ?? null);
  const ls = useStructure(lq?.gene ?? null);
  const rs = useStructure(rq?.gene ?? null);

  const value = (q: any, gene: any, l1: any, l2: any) => {
    if (!q) return null;
    const c = activeConsequence(q);
    const pos = c?.protein_pos ?? q.parsed.aa_pos;
    const cell = l1?.cells?.find((x: any) => x.pos === pos && x.alt === q.parsed.aa_alt) ?? null;
    const residue = l2?.residues?.find((x: any) => x.pos === pos) ?? null;
    const am = q.alphamissense_at_site?.found ? q.alphamissense_at_site : null;
    const ex = q.gene && q ? index?.l3_examples?.find((e: any) => e.symbol === q.gene && e.mutation === mutationOf(q)) : null;
    const impacts = gene?.chembl?.mutation === mutationOf(q) ? gene?.chembl?.impacts ?? [] : ex?.impacts ?? [];
    const pocket = gene?.structure?.experimental?.pockets?.pockets?.find((p: any) => p.mutation?.uniprot_pos === pos) ?? null;
    return {
      consequence: c,
      pos,
      l1: cell?.p_gbdt ?? null,
      l2: residue?.p_gbdt ?? null,
      am: am?.am_pathogenicity ?? null,
      amClass: am?.am_class ?? null,
      clinvar: q.clinvar_at_site?.[0] ?? null,
      gnomad: q.gnomad_at_site?.found ? (q.gnomad_at_site.chosen === "genome" ? q.gnomad_at_site.genome?.af : q.gnomad_at_site.exome?.af ?? q.gnomad_at_site.genome?.af) : null,
      impacts: impacts.length,
      drop: impacts.filter((i: any) => i.y === 1).length,
      pocket,
      af: ls.data?.af?.model_id ?? null,
    };
  };
  const lv = value(lq, lg.data, ll1.data, ll2.data);
  const rv = value(rq, rg.data, rl1.data, rl2.data);

  const rows = useMemo(
    () => [
      { label: t("common.mutation"), l: lq ? mutationOf(lq) : "—", r: rq ? mutationOf(rq) : "—" },
      { label: t("common.transcript"), l: lv?.consequence?.transcript_id ?? "—", r: rv?.consequence?.transcript_id ?? "—" },
      { label: "HGVS c.", l: lv?.consequence?.hgvs_c ?? "—", r: rv?.consequence?.hgvs_c ?? "—" },
      { label: "HGVS p.", l: lv?.consequence?.hgvs_p ?? "—", r: rv?.consequence?.hgvs_p ?? "—" },
      { label: t("variant.coordGenome"), l: lq?.coord_lock?.genome ?? "—", r: rq?.coord_lock?.genome ?? "—" },
      { label: t("variant.coordStructure"), l: humanStructureLock(lq?.coord_lock?.structure, t("variant.structurePending"), lang), r: humanStructureLock(rq?.coord_lock?.structure, t("variant.structurePending"), lang) },
      { label: "L1", l: lv?.l1 === null || lv?.l1 === undefined ? "—" : fmt(lv.l1, 3), r: rv?.l1 === null || rv?.l1 === undefined ? "—" : fmt(rv.l1, 3) },
      { label: "AlphaMissense", l: lv?.am === null || lv?.am === undefined ? "—" : fmt(lv.am, 3), r: rv?.am === null || rv?.am === undefined ? "—" : fmt(rv.am, 3) },
      { label: "L2", l: lv?.l2 === null || lv?.l2 === undefined ? "—" : fmt(lv.l2, 3), r: rv?.l2 === null || rv?.l2 === undefined ? "—" : fmt(rv.l2, 3) },
      {
        label: "ClinVar",
        l: lv?.clinvar ? `${clnsig(lv.clinvar.clnsig, lang)} · ${fmtStars(lv.clinvar.stars)}` : "—",
        r: rv?.clinvar ? `${clnsig(rv.clinvar.clnsig, lang)} · ${fmtStars(rv.clinvar.stars)}` : "—",
      },
      {
        label: "gnomAD AF",
        l: lv?.gnomad === null || lv?.gnomad === undefined ? "—" : fmtAf(lv.gnomad),
        r: rv?.gnomad === null || rv?.gnomad === undefined ? "—" : fmtAf(rv.gnomad),
      },
      {
        label: t("variant.pocketDistance"),
        l: lv?.pocket?.mutation?.min_dist_to_ligand !== undefined ? `${fmt(lv.pocket.mutation.min_dist_to_ligand, 2)} Å` : "—",
        r: rv?.pocket?.mutation?.min_dist_to_ligand !== undefined ? `${fmt(rv.pocket.mutation.min_dist_to_ligand, 2)} Å` : "—",
      },
      { label: t("compare.chembl"), l: lv ? lv.impacts : "—", r: rv ? rv.impacts : "—" },
      { label: t("compare.drops"), l: lv ? lv.drop : "—", r: rv ? rv.drop : "—" },
      { label: "AlphaFold", l: ls.data?.af?.model_id ?? "—", r: rs.data?.af?.model_id ?? "—" },
      { label: "PDB", l: ls.data?.xp?.pdb_id ?? "—", r: rs.data?.xp?.pdb_id ?? "—" },
    ],
    [t, lang, lq, rq, lv, rv, ls.data, rs.data],
  );

  const setSide = (side: "left" | "right", key: string) => {
    const params = new URLSearchParams();
    const nextLeft = side === "left" ? key : (leftKey ?? "");
    const nextRight = side === "right" ? key : (rightKey ?? "");
    if (nextLeft) params.set("left", nextLeft);
    if (nextRight) params.set("right", nextRight);
    navigate(`/compare${params.toString() ? `?${params}` : ""}`);
  };

  const optionList = (exclude?: string | null) =>
    queries
      .filter((q) => !exclude || `${q.gene}:${mutationOf(q)}` !== exclude)
      .map((q) => (
        <option key={q.query} value={`${q.gene}:${mutationOf(q)}`}>
          {q.gene} {mutationOf(q)}
        </option>
      ));

  const picks = (
    <div className="compare-toolbar">
      <div className="compare-picks">
        <label className="compare-pick">
          <span>{t("compare.pickLeft")}</span>
          <select value={leftKey ?? ""} onChange={(e) => setSide("left", e.target.value)} aria-label={t("compare.pickLeft")}>
            <option value="">{t("compare.pickLeft")}…</option>
            {optionList(rightKey)}
          </select>
        </label>
        <span className="compare-vs" aria-hidden="true">vs</span>
        <label className="compare-pick">
          <span>{t("compare.pickRight")}</span>
          <select value={rightKey ?? ""} onChange={(e) => setSide("right", e.target.value)} aria-label={t("compare.pickRight")}>
            <option value="">{t("compare.pickRight")}…</option>
            {optionList(leftKey)}
          </select>
        </label>
      </div>
      <a className="compare-example" href="#/compare?left=BRAF:V600E&right=EGFR:T790M">
        {t("compare.example")}
      </a>
    </div>
  );

  const leftScores = [
    { label: "L1", value: lv?.l1 != null ? fmt(lv.l1, 3) : "—" },
    { label: "AM", value: lv?.am != null ? fmt(lv.am, 3) : "—" },
    { label: "L2", value: lv?.l2 != null ? fmt(lv.l2, 3) : "—" },
  ];
  const rightScores = [
    { label: "L1", value: rv?.l1 != null ? fmt(rv.l1, 3) : "—" },
    { label: "AM", value: rv?.am != null ? fmt(rv.am, 3) : "—" },
    { label: "L2", value: rv?.l2 != null ? fmt(rv.l2, 3) : "—" },
  ];

  if (!lq || !rq) {
    return (
      <div className="container page compare-page">
        <header className="compare-empty">
          <h1 className="display">{t("compare.emptyTitle")}</h1>
          <p className="lede">{t("compare.emptyHint")}</p>
          {picks}
        </header>
      </div>
    );
  }

  return (
    <div className="container page compare-page">
      {picks}
      <div className="compare-head">
        <h1 className="display">
          {lq.gene} {mutationOf(lq)}
          <span className="compare-vs"> {lang === "zh" ? "与" : "vs"} </span>
          {rq.gene} {mutationOf(rq)}
        </h1>
        <button
          type="button"
          className="btn btn--ghost"
          onClick={() => {
            download(`landfall_compare_${lq.gene}_${rq.gene}.json`, JSON.stringify({ left: lq, right: rq, rows }, null, 2), "application/json");
            showToast(t("export.done", { name: "comparison.json" }));
          }}
        >
          {t("compare.export")}
        </button>
      </div>
      <div className="compare-traces">
        <aside className="compare-trace">
          <div className="compare-trace__view">
            <HeroTrace symbol={lq.gene} pos={lv?.pos ?? 1} mutation={mutationOf(lq)} fill />
            <a className="compare-open" href={`#/v/${lq.gene}/${mutationOf(lq)}`}>
              {t("compare.open")} {lq.gene} {mutationOf(lq)}
            </a>
          </div>
          <div className="compare-trace-scores">
            <ScoreStrip items={leftScores} />
          </div>
        </aside>
        <aside className="compare-trace">
          <div className="compare-trace__view">
            <HeroTrace symbol={rq.gene} pos={rv?.pos ?? 1} mutation={mutationOf(rq)} fill />
            <a className="compare-open" href={`#/v/${rq.gene}/${mutationOf(rq)}`}>
              {t("compare.open")} {rq.gene} {mutationOf(rq)}
            </a>
          </div>
          <div className="compare-trace-scores">
            <ScoreStrip items={rightScores} />
          </div>
        </aside>
      </div>
      <div className="compare-table-wrap">
        <table className="compare-table">
          <thead>
            <tr>
              <th>{t("compare.field")}</th>
              <th>{lq.gene} {mutationOf(lq)}</th>
              <th>{rq.gene} {mutationOf(rq)}</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((r) => (
              <tr key={r.label}>
                <th>{r.label}</th>
                <td className="mono">{String(r.l)}</td>
                <td className="mono">{String(r.r)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <p className="footnote">{t("compare.l1Note")}</p>
      </div>
      <div className="source-foot">
        <SourceChip path="demo-data/queries.json" field="consequences / clinvar_at_site / gnomad_at_site" />
        {lq && <SourceChip path={`demo-data/scores/l1_${lq.gene}.json`} field="cells" />}
        {rq && rq.gene !== lq?.gene && <SourceChip path={`demo-data/scores/l1_${rq.gene}.json`} field="cells" />}
        {lq && <SourceChip path={`demo-data/scores/l2_${lq.gene}.json`} field="residues" />}
        {rq && rq.gene !== lq?.gene && <SourceChip path={`demo-data/scores/l2_${rq.gene}.json`} field="residues" />}
        <SourceChip path="results/l2_pocket_summary.json" />
      </div>
    </div>
  );
}
