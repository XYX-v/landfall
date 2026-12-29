import { useMemo, useState } from "react";
import { useApp } from "../lib/store";
import { useGene, useL1, useL2, useStructure } from "../lib/data";
import { altsAt, countRanges, deriveRecord, inRanges, type Resolution } from "../lib/lookup";
import { amClass as amClassText, clnsig, fmt, fmtInt, fmtStars } from "../lib/format";
import { ErrorBox, Loading, Missing, SectionHead, SourceChip, cx } from "../components/ui";
import { ProteinTrack } from "../components/ProteinTrack";
import { StructureViewer } from "../components/StructureViewer";
import { ScoreStrip } from "../instrument/ScoreStrip";

/**
 * A substitution that the bundles can score but that has no full demo record.
 * Only fields present in demo-data are rendered; the rest say "not recorded".
 */
export function DerivedVariant({ res }: { res: Extract<Resolution, { ok: true }> }) {
  const { t, lang, fullSet } = useApp();
  const symbol = res.gene.symbol;
  const geneState = useGene(symbol);
  const l1State = useL1(symbol);
  const l2State = useL2(symbol);
  const structureState = useStructure(symbol);
  const gene = geneState.data;
  const [altOpen, setAltOpen] = useState(false);

  const record = useMemo(
    () => deriveRecord(gene, l1State.data, l2State.data, res),
    [gene, l1State.data, l2State.data, res],
  );

  const alts = useMemo(
    () => (l1State.data ? altsAt(l1State.data, res.pos, res.wt) : []),
    [l1State.data, res.pos, res.wt],
  );

  const l2Map = useMemo(() => {
    if (!l2State.data) return null;
    const m = new Map<number, number>();
    for (const r of l2State.data.residues) if (r.p_gbdt !== null && r.p_gbdt !== undefined) m.set(r.pos, r.p_gbdt);
    return m;
  }, [l2State.data]);

  if (geneState.error) return <div className="container page"><ErrorBox error={geneState.error} /></div>;
  if (!gene || !record) return <div className="container page"><Loading label={`${symbol} ${res.mutation}`} /></div>;

  const hasPockets = (gene.structure?.experimental?.pockets?.pockets ?? []).length > 0;
  const l1Covered = inRanges(res.gene.l1_positions, res.pos);
  const l2Covered = inRanges(res.gene.l2_positions, res.pos);
  const ranked = [...alts].sort((a, b) => (b.l1 ?? -1) - (a.l1 ?? -1));
  const rank = ranked.findIndex((a) => a.alt === res.alt);
  const scored = ranked.filter((a) => a.l1 !== null).length;

  return (
    <div className="desk desk--stack">
      <aside className="desk__stage" aria-label={t("variant.structureViewer")}>
        {structureState.loading ? (
          <Loading />
        ) : (
          <StructureViewer
            structure={structureState.data}
            gene={gene}
            pos={res.pos}
            l2Map={l2Map}
            mutationLabel={`p.${res.wt}${res.pos}${res.alt}`}
            neighborPos={null}
          />
        )}
        <ScoreStrip
          label={t("variant.scoreStrip")}
          items={[
            { label: "L1", value: fmt(record.l1, 3) },
            { label: "AM", value: fmt(record.am, 3) },
            { label: "L2", value: fmt(record.l2, 3) },
          ]}
        />
      </aside>

      <div className="desk__report">
        <div className="desk__ident-wrap">
          <nav className="crumb" aria-label="Breadcrumb">
            <a href="#/">Landfall</a>
            <span className="crumb__sep" aria-hidden="true">›</span>
            <a href={`#/gene/${symbol}`}>{symbol}</a>
            <span className="crumb__sep" aria-hidden="true">›</span>
            <span>{res.mutation}</span>
          </nav>
          <div className="desk__ident">
            <h1 className="variant-title display">
              <span className="variant-title__gene">{symbol}</span>{" "}
              <span className="variant-title__mut mono">{res.mutation}</span>
            </h1>
            <p className="desk__ident-meta">
              {t("derived.badge")} · {res.gene.uniprot} {t("derived.residueOf", { pos: String(res.pos), length: fmtInt(res.gene.length) })}
            </p>
          </div>
        </div>

        <div className="desk__scroll">
          <div className="variant-grid">
            <div className="variant-main">
              <section className="vsection">
                <p className="notice notice--amber derived-note">
                  {t("derived.explain", { gene: symbol })}{" "}
                  {res.gene.full_records > 0 && <a href={`#/gene/${symbol}`}>{t("derived.seeFull", { n: String(res.gene.full_records) })}</a>}
                </p>

                <dl className="landing-five__grid derived-grid">
                  <div>
                    <dt>{t("derived.l1")}</dt>
                    <dd className="mono">{record.l1 === null ? <Missing /> : fmt(record.l1, 3)}</dd>
                    <dd className="derived-grid__note">
                      {l1State.error
                        ? t("derived.loadFailed")
                        : !l1State.data
                        ? t("derived.loading")
                        : record.l1 === null
                        ? l1Covered
                          ? t("derived.l1NoCell")
                          : t("derived.l1NoPos")
                        : t("derived.l1Rank", { rank: String(rank + 1), n: String(scored) })}
                    </dd>
                  </div>
                  <div>
                    <dt>AlphaMissense</dt>
                    <dd className="mono">{record.am === null ? <Missing /> : fmt(record.am, 3)}</dd>
                    <dd className="derived-grid__note">
                      {record.am === null
                        ? res.gene.alphamissense
                          ? t("derived.amNoCell")
                          : t("derived.amNoGene")
                        : amClassText(record.amClass, lang)}
                    </dd>
                  </div>
                  <div>
                    <dt>{t("derived.l2")}</dt>
                    <dd className="mono">{record.l2 === null ? <Missing /> : fmt(record.l2, 3)}</dd>
                    <dd className="derived-grid__note">
                      {l2State.error
                        ? t("derived.loadFailed")
                        : !l2State.data
                        ? t("derived.loading")
                        : record.l2 === null
                        ? t("derived.l2NoPos")
                        : t("derived.l2Residue")}
                    </dd>
                  </div>
                  <div>
                    <dt>{t("derived.pocket")}</dt>
                    <dd className="mono">
                      {!hasPockets ? <Missing /> : record.inExperimentalPocket ? t("variant.pocketIn") : t("derived.pocketOut")}
                    </dd>
                    <dd className="derived-grid__note">
                      {!hasPockets
                        ? t("derived.pocketNoData")
                        : record.pocketLigands.length
                        ? t("derived.pocketLigand", { ligand: record.pocketLigands.join(" · ") })
                        : t("derived.pocketNoDist")}
                    </dd>
                  </div>
                  <div>
                    <dt>ClinVar</dt>
                    <dd className="mono">
                      {record.clinvarExact
                        ? fmtStars(record.clinvarExact.stars)
                        : record.clinvarAtResidue.length
                          ? t("derived.clinvarResidueOnly")
                          : "—"}
                    </dd>
                    <dd className="derived-grid__note">
                      {record.clinvarExact
                        ? clnsig(record.clinvarExact.clnsig, lang)
                        : gene?.clinvar?.n_records_in_geneinfo
                          ? t("derived.clinvarCount", { n: String(record.clinvarAtResidue.length) })
                          : t("derived.clinvarNone")}
                    </dd>
                  </div>
                </dl>

                <p className="muted tiny">{t("derived.missingRule")}</p>
                <div className="source-foot">
                  <SourceChip path={`demo-data/scores/l1_${symbol}.json`} field={`cells · pos ${res.pos} · alt ${res.alt}`} />
                  <SourceChip path={`demo-data/scores/l2_${symbol}.json`} field={`residues · pos ${res.pos}`} />
                  <SourceChip path={`demo-data/genes/${symbol}.json`} field="alphamissense.saturation / clinvar.sites / structure" />
                  <SourceChip path="demo-data/lookup.json" field={`genes[${symbol}].wt`} />
                </div>
              </section>

              {record.domain && (
                <section className="vsection">
                  <SectionHead title={t("derived.context")} />
                  <p className="lede">
                    {t("derived.contextText", {
                      gene: symbol,
                      mut: res.mutation,
                      domain: record.domain.description ?? record.domain.type,
                      begin: String(record.domain.begin),
                      end: String(record.domain.end),
                    })}
                  </p>
                </section>
              )}

              <section className="vsection">
                <SectionHead
                  title={t("derived.sameResidue", { wt: res.wt, pos: String(res.pos) })}
                  actions={
                    <button type="button" className="btn btn--ghost btn--tiny" onClick={() => setAltOpen((v) => !v)}>
                      {altOpen ? t("derived.collapse") : t("derived.expand", { n: String(alts.length) })}
                    </button>
                  }
                />
                <p className="muted">{t("derived.sameResidueSub")}</p>
                <div className={cx("alt-grid", altOpen && "is-open")}>
                  {(altOpen ? ranked : ranked.slice(0, 6)).map((a) => {
                    const mutation = `${res.wt}${res.pos}${a.alt}`;
                    const isSelf = a.alt === res.alt;
                    const full = fullSet.has(`${symbol} ${mutation}`);
                    return (
                      <a
                        key={a.alt}
                        className={cx("alt-cell", isSelf && "is-self", full && "is-full")}
                        href={`#/v/${symbol}/${mutation}`}
                        aria-current={isSelf ? "page" : undefined}
                      >
                        <span className="alt-cell__mut mono">{mutation}</span>
                        <span className="alt-cell__score mono">{a.l1 === null ? "—" : fmt(a.l1, 3)}</span>
                        {full && <span className="alt-cell__flag">{t("derived.hasFull")}</span>}
                      </a>
                    );
                  })}
                </div>
                <SourceChip path={`demo-data/scores/l1_${symbol}.json`} field={`cells · pos ${res.pos}`} />
              </section>

              {record.clinvarAtResidue.length > 0 && (
                <section className="vsection">
                  <SectionHead title={t("derived.clinvarHere", { pos: String(res.pos) })} />
                  <div className="table-scroll"><table className="data-table">
                    <thead>
                      <tr>
                        <th>{t("common.mutation")}</th>
                        <th>{t("common.significance")}</th>
                        <th>{t("common.stars")}</th>
                        <th>ClinVar</th>
                      </tr>
                    </thead>
                    <tbody>
                      {record.clinvarAtResidue.map((c, i) => {
                        return (
                          <tr key={`${c.clinvar_id}-${i}`} className={cx(c.aa_alt === res.alt && "is-current")}>
                            <td className="mono">{c.aa_alt ? `${c.aa_ref}${res.pos}${c.aa_alt}` : "—"}</td>
                            <td>{clnsig(c.clnsig, lang)}</td>
                            <td className="mono">{fmtStars(c.stars)}</td>
                            <td className="mono">{c.clinvar_id ?? "—"}</td>
                          </tr>
                        );
                      })}
                    </tbody>
                  </table></div>
                  <SourceChip path={`demo-data/genes/${symbol}.json`} field="clinvar.sites + transcripts[].cds" />
                </section>
              )}

              <section className="vsection">
                <SectionHead
                  title={t("variant.proteinMap")}
                  actions={<span className="mono tiny muted">{res.gene.uniprot} · {fmtInt(res.gene.length)} aa</span>}
                />
                <div className="track-frame">
                  <ProteinTrack gene={gene} pos={res.pos} l1={l1State.data} l2={l2State.data} />
                </div>
                <p className="muted tiny">
                  {t("derived.coverage", {
                    l1: fmtInt(countRanges(res.gene.l1_positions)),
                    l2: fmtInt(countRanges(res.gene.l2_positions)),
                    length: fmtInt(res.gene.length),
                  })}
                  {l2Covered ? "" : ` · ${t("derived.l2NoPos")}`}
                </p>
              </section>
            </div>
          </div>
        </div>
      </div>
    </div>
  );
}
