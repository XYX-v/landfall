import { useEffect, useMemo, useState } from "react";
import { useParams, useSearchParams } from "react-router-dom";
import { copy } from "../../i18n";
import { assetUrl } from "../../lib/assets";
import { coordsFor, humanLine } from "../../lib/human";
import {
  amAtSite,
  ancestryPops,
  chemblActivities,
  formatAf,
  formatAmScore,
  formatL1Query,
  gnomadChosen,
  pocketsForSource,
  primaryHit,
  queryMutation,
  transcriptOf,
} from "../../lib/select";
import { findQuery } from "../../lib/select";
import { queryFromRoute } from "../../lib/parseQuery";
import type { PocketSource } from "../../lib/types";
import { POCKETS, useSession, type EvidenceTab } from "../../store/session";
import { ExportSheet } from "../chrome/ExportSheet";
import { MolStage } from "../mol/MolStage";
import { ProteinRuler } from "../viz/ProteinRuler";
import { SaturationMap } from "../viz/SaturationMap";
import { TranscriptTrack } from "../viz/TranscriptTrack";

const CHAPTERS = ["identity", "isoform", "structure", "pocket", "chem", "evidence", "models"] as const;
type Chapter = (typeof CHAPTERS)[number];

export function Report() {
  const { gene, variant } = useParams();
  const [params, setParams] = useSearchParams();
  const demo = useSession((s) => s.demo);
  const status = useSession((s) => s.demoStatus);
  const lang = useSession((s) => s.lang);
  const pinQuery = useSession((s) => s.pinQuery);
  const setSheetOpen = useSession((s) => s.setSheetOpen);
  const reduced = useSession((s) => s.reducedMotion);
  const t = copy(lang);
  const queryText = queryFromRoute(gene, variant) ?? "";
  const qdoc = demo ? findQuery(demo.queries, queryText) : undefined;
  const bundle = qdoc?.gene && demo ? demo.genes[qdoc.gene] : undefined;

  const iso = params.get("iso") || qdoc?.active_transcript_id || bundle?.active_transcript_id || bundle?.transcripts[0]?.transcript_id || "";
  const ev = (params.get("ev") as EvidenceTab) || "clinvar";
  const pocket = (params.get("pocket") as PocketSource) || "experimental";
  const posParam = params.get("pos");

  const transcript = transcriptOf(bundle, iso);
  const hit = primaryHit(qdoc, iso);
  const mutPos = hit?.protein_pos ?? null;
  const [focus, setFocus] = useState<number | null>(posParam ? Number(posParam) : mutPos);
  const [chapter, setChapter] = useState<Chapter>("identity");

  useEffect(() => {
    setFocus(posParam ? Number(posParam) : mutPos);
  }, [mutPos, posParam, iso]);

  function patch(next: Record<string, string | null>) {
    const n = new URLSearchParams(params);
    for (const [k, v] of Object.entries(next)) {
      if (!v) n.delete(k);
      else n.set(k, v);
    }
    setParams(n, { replace: true });
  }

  function pickPos(pos: number) {
    setFocus(pos);
    patch({ pos: String(pos), ev: ev || "clinvar" });
  }

  function pickIso(id: string) {
    patch({ iso: id, pos: null });
  }

  useEffect(() => {
    const nodes = CHAPTERS.map((id) => document.getElementById(`ch-${id}`)).filter(Boolean) as HTMLElement[];
    if (!nodes.length) return;
    const obs = new IntersectionObserver(
      (entries) => {
        const vis = [...entries].filter((e) => e.isIntersecting).sort((a, b) => b.intersectionRatio - a.intersectionRatio)[0];
        if (vis?.target.id.startsWith("ch-")) setChapter(vis.target.id.slice(3) as Chapter);
      },
      { rootMargin: "-20% 0px -55% 0px", threshold: [0.15, 0.4] },
    );
    nodes.forEach((n) => obs.observe(n));
    return () => obs.disconnect();
  }, [qdoc?.query]);

  const coords = coordsFor(qdoc, bundle, iso);
  const summary = humanLine(qdoc, bundle, hit, lang);
  const cifAf = assetUrl(bundle?.structure?.alphafold?.public_cif ?? bundle?.structure?.alphafold?.cif_url);
  const cifExp = assetUrl(bundle?.structure?.experimental?.public_cif ?? null);
  const useAf = chapter !== "pocket" || pocket !== "experimental" || !cifExp;
  const cif = useAf ? cifAf : cifExp || cifAf;
  const pockets = pocketsForSource(bundle, pocket);
  const pocketResidues = (pockets[0]?.residues ?? [])
    .map((r) => r.uniprot_pos)
    .filter((p): p is number => typeof p === "number");
  const dist = pockets[0]?.mutation?.min_dist_to_ligand ?? pockets[0]?.mutation?.min_dist_to_center;
  const gnomad = gnomadChosen(qdoc);
  const am = amAtSite(qdoc, bundle);
  const activities = chemblActivities(bundle);
  const pops = ancestryPops(gnomad);
  const l1 = formatL1Query(bundle, t.none);
  const l2note = bundle?.models?.l2?.model_version ?? t.unwritten;
  const residue = focus ?? mutPos ?? undefined;

  const maxAf = useMemo(() => Math.max(0.0000001, ...pops.map((p) => p.af ?? 0)), [pops]);

  if (status === "loading") {
    return (
      <div className="page" data-testid="page-report">
        <div className="skel" />
        <div className="skel" />
      </div>
    );
  }
  if (!qdoc) {
    return (
      <div className="page" data-testid="page-report">
        <p className="err">{t.noMatch}</p>
      </div>
    );
  }

  const looks: Record<Chapter, string> = {
    identity: t.lookIdentity,
    isoform: t.lookIsoform,
    structure: t.lookStructure,
    pocket: t.lookPocket,
    chem: t.lookChem,
    evidence: t.lookEvidence,
    models: t.lookModels,
  };
  const titles: Record<Chapter, string> = {
    identity: t.chIdentity,
    isoform: t.chIsoform,
    structure: t.chStructure,
    pocket: t.chPocket,
    chem: t.chChem,
    evidence: t.chEvidence,
    models: t.chModels,
  };

  return (
    <div className="report" data-testid="page-report">
      <aside className="stage-col">
        <MolStage
          cifUrl={cif}
          residue={residue}
          alphafoldView={useAf}
          pocketResidues={chapter === "pocket" ? pocketResidues : undefined}
          fallback={t.empty}
          onResidueClick={pickPos}
        />
        <div className="stage-meta">
          <span data-testid="mol-focus">
            {t.mutFocus} p.{residue ?? t.none}
          </span>
          <span>{useAf ? "AlphaFold pLDDT" : t.ligandLegend}</span>
        </div>
      </aside>
      <div className="chapters">
        <nav className="progress" aria-label={t.reportNav} data-testid="chapter-nav">
          {CHAPTERS.map((id) => (
            <button
              key={id}
              type="button"
              aria-current={chapter === id}
              onClick={() =>
                document.getElementById(`ch-${id}`)?.scrollIntoView({ behavior: reduced ? "auto" : "smooth" })
              }
            >
              {titles[id]}
            </button>
          ))}
        </nav>
        <div className="report-actions">
          <button type="button" className="chip" onClick={() => pinQuery(qdoc.query)}>
            {t.pin}
          </button>
          <button type="button" className="chip" onClick={() => setSheetOpen(true)} data-testid="open-export">
            {t.export}
          </button>
        </div>

        <section className="chapter" id="ch-identity" data-testid="ch-identity">
          <p className="look">{looks.identity}</p>
          <h2>{titles.identity}</h2>
          <p className="summary" data-testid="human-summary">
            {summary}
          </p>
          <dl className="coords" data-testid="coord-lock">
            <div>
              <dt>{t.genome}</dt>
              <dd>{coords.genome}</dd>
            </div>
            <div>
              <dt>{t.cdna}</dt>
              <dd>{coords.cdna}</dd>
            </div>
            <div>
              <dt>{t.uniprot}</dt>
              <dd>{coords.uniprot}</dd>
            </div>
            <div>
              <dt>{t.structure}</dt>
              <dd>{coords.structure}</dd>
            </div>
          </dl>
        </section>

        <section className="chapter" id="ch-isoform" data-testid="ch-isoform">
          <p className="look">{looks.isoform}</p>
          <h2>{titles.isoform}</h2>
          <div className="iso-list">
            {(bundle?.transcripts ?? []).map((tr) => {
              const h = primaryHit(qdoc, tr.transcript_id);
              return (
                <button
                  key={tr.transcript_id}
                  type="button"
                  aria-pressed={iso === tr.transcript_id}
                  data-testid={`isoform-${tr.transcript_id}`}
                  onClick={() => pickIso(tr.transcript_id)}
                >
                  <span>{tr.is_mane_select ? <span className="badge">{t.mane}</span> : null}</span>
                  <span>{tr.transcript_id}</span>
                  <span>{h?.hgvs_p ?? h?.so_term ?? t.none}</span>
                </button>
              );
            })}
          </div>
          <TranscriptTrack
            chrom={bundle?.gene.chrom}
            geneStart={bundle?.gene.start}
            geneEnd={bundle?.gene.end}
            exons={transcript?.exons}
            variantPos={hit?.pos}
            transcriptId={iso}
          />
          <ProteinRuler
            length={transcript?.protein_length ?? bundle?.uniprot.length}
            features={bundle?.uniprot.features}
            activePos={residue}
            onPickPos={pickPos}
          />
        </section>

        <section className="chapter" id="ch-structure" data-testid="ch-structure">
          <p className="look">{looks.structure}</p>
          <h2>{titles.structure}</h2>
          <p>
            {t.mutFocus} p.{residue ?? t.none} · {useAf ? t.plddt : t.ligandLegend}
          </p>
          <div className="legend">
            <span>
              <i className="swatch" style={{ background: "var(--plddt-90)" }} />
              pLDDT ≥90
            </span>
            <span>
              <i className="swatch" style={{ background: "var(--plddt-70)" }} />
              70–90
            </span>
            <span>
              <i className="swatch" style={{ background: "var(--plddt-50)" }} />
              50–70
            </span>
            <span>
              <i className="swatch" style={{ background: "var(--plddt-low)" }} />
              &lt;50
            </span>
          </div>
        </section>

        <section className="chapter" id="ch-pocket" data-testid="ch-pocket">
          <p className="look">{looks.pocket}</p>
          <h2>{titles.pocket}</h2>
          <p>{t.pocketHint}</p>
          <div className="pockets">
            {POCKETS.map((src) => (
              <button
                key={src}
                type="button"
                data-kind={src}
                aria-pressed={pocket === src}
                data-testid={`pocket-${src}`}
                onClick={() => patch({ pocket: src })}
              >
                {src === "experimental" ? t.pocketExperimental : src === "fpocket" ? t.pocketFpocket : src === "p2rank" ? t.pocketP2rank : t.pocketLandfall}
              </button>
            ))}
          </div>
          <p>
            {pockets.length ? `${pockets.length} · dist ${dist ?? t.none}` : t.unwritten}
          </p>
        </section>

        <section className="chapter" id="ch-chem" data-testid="ch-chem">
          <p className="look">{looks.chem}</p>
          <h2>{titles.chem}</h2>
          <p>{t.chemCaption}</p>
          <p>{t.noPose}</p>
          <div data-testid="view-chem">
            <table className="table">
              <thead>
                <tr>
                  <th>ChEMBL</th>
                  <th>pChEMBL</th>
                  <th>type</th>
                </tr>
              </thead>
              <tbody>
                {activities.slice(0, 24).map((row) => (
                  <tr key={`${row.chembl_id}-${row.assay_chembl_id}-${row.mutation}`}>
                    <td>{row.pref_name || row.chembl_id}</td>
                    <td>{row.pchembl ?? t.none}</td>
                    <td>{row.standard_type ?? t.none}</td>
                  </tr>
                ))}
                {!activities.length && (
                  <tr>
                    <td colSpan={3}>{t.unwritten}</td>
                  </tr>
                )}
              </tbody>
            </table>
          </div>
        </section>

        <section className="chapter" id="ch-evidence" data-testid="ch-evidence">
          <p className="look">{looks.evidence}</p>
          <h2>{titles.evidence}</h2>
          <div className="pockets">
            {(["clinvar", "gnomad", "am", "gtex"] as EvidenceTab[]).map((tab) => (
              <button key={tab} type="button" aria-pressed={ev === tab} onClick={() => patch({ ev: tab })}>
                {tab === "clinvar" ? t.tabClinvar : tab === "gnomad" ? t.tabGnomad : tab === "am" ? t.tabAm : t.tabGtex}
              </button>
            ))}
          </div>
          <div data-testid="right-evidence" data-pos={residue ?? ""} data-ev={ev}>
            <p data-testid="evidence-pos">
              pos {residue ?? t.none} · {queryMutation(qdoc.query) ?? ""}
            </p>
            {ev === "clinvar" && (
              <ul>
                {(qdoc.clinvar_at_site ?? []).map((c) => (
                  <li key={c.clinvar_id}>
                    {c.clnsig ?? t.none} · ★{c.stars ?? 0}
                  </li>
                ))}
                {!(qdoc.clinvar_at_site ?? []).length && <li>{t.unwritten}</li>}
              </ul>
            )}
            {ev === "gnomad" && (
              <>
                <p>
                  {t.metricAf}: {formatAf(gnomad?.af) ?? t.gnomadMissing}
                </p>
                <div className="bars">
                  {pops.map((p) => (
                    <div className="bar" key={p.id}>
                      <span>{p.id}</span>
                      <i style={{ width: `${((p.af ?? 0) / maxAf) * 100}%` }} />
                      <span>{formatAf(p.af) ?? t.none}</span>
                    </div>
                  ))}
                </div>
              </>
            )}
            {ev === "am" && (
              <>
                <p>
                  {t.metricAm}: {formatAmScore(am?.am_pathogenicity) ?? t.amMissing} · {am?.am_class ?? t.none}
                </p>
                <p>{t.satCaption}</p>
                <SaturationMap
                  scores={bundle?.alphamissense?.saturation?.scores}
                  wt={bundle?.alphamissense?.saturation?.wt ?? transcript?.protein}
                  center={residue ?? mutPos ?? undefined}
                  onPick={(pos) => pickPos(pos)}
                />
              </>
            )}
            {ev === "gtex" && (
              <ul>
                {(bundle?.gtex?.tissues ?? []).slice(0, 8).map((row) => (
                  <li key={row.tissue}>
                    {row.tissue}: {row.median_tpm}
                  </li>
                ))}
                {!(bundle?.gtex?.tissues ?? []).length && <li>{t.unwritten}</li>}
              </ul>
            )}
          </div>
        </section>

        <section className="chapter" id="ch-models" data-testid="ch-models">
          <p className="look">{looks.models}</p>
          <h2>{titles.models}</h2>
          <p>{t.l1Cover}</p>
          <p data-testid="l1-score">L1 {l1}</p>
          <p>{t.l2Cover}</p>
          <p>L2 {l2note}</p>
          <p>{t.amBaseline}</p>
        </section>
        <ExportSheet activeQuery={qdoc.query} isoform={iso} pocket={pocket} />
      </div>
    </div>
  );
}
