import { useEffect } from "react";
import { useApp } from "../lib/store";
import { useRoute } from "../lib/router";
import { navigate } from "../lib/url";
import { findQuery, mutationOf, queryHref } from "../lib/query";
import { useGene } from "../lib/data";
import { codonArrow, lengthSplit, lockCase, lockHref, resolveLockAlias } from "../lib/lock";
import { CopyButton, Loading, SourceChip, cx } from "../components/ui";

function dash(v: string | number | null | undefined): string {
  if (v == null || v === "") return "—";
  return String(v);
}

export function LockPage() {
  const { t, queries } = useApp();
  const route = useRoute();
  const geneSeg = (route.segments[1] ?? "").toUpperCase();
  const mutSeg = (route.segments[2] ?? "").toUpperCase();
  const alias = route.params.get("q");

  useEffect(() => {
    if (geneSeg && mutSeg) return;
    if (!alias) return;
    const hit = resolveLockAlias(alias, queries);
    if (hit) navigate(`/lock/${hit.gene}/${hit.mut}`, { replace: true });
  }, [geneSeg, mutSeg, alias, queries]);

  if (!geneSeg) {
    return <LockIndex />;
  }

  const q = findQuery(queries, geneSeg, mutSeg);
  if (!q && queries.length > 0) {
    return (
      <div className="container page">
        <span className="eyebrow">{t("lock.title")}</span>
        <h1 className="display">{t("lock.notFound")}</h1>
        <p className="lede">{t("lock.notFoundHint")}</p>
        <a className="btn btn--ghost" href="#/lock">
          {t("lock.index")}
        </a>
      </div>
    );
  }
  if (!q) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }
  return <LockCaseView />;
}

function LockIndex() {
  const { t, queries } = useApp();
  const nHit = queries.filter((q) => q.residue_hit != null).length;
  return (
    <div className="container page lock-page">
      <header className="lock-hero">
        <span className="eyebrow">{t("lock.title")}</span>
        <h1 className="display">{t("lock.headline")}</h1>
        <p className="lede">{t("lock.lede")}</p>
        <p className="muted">
          {t("lock.coverage", { n: queries.length, hit: nHit, miss: queries.length - nHit })}
        </p>
      </header>
      <ol className="lock-index">
        {queries.map((q) => {
          const mut = mutationOf(q);
          const hit = q.residue_hit != null;
          return (
            <li key={q.query}>
              <a href={lockHref(q.gene, mut)}>
                <strong className="mono">
                  {q.gene} {mut}
                </strong>
                <span className="mono muted">{q.coord_lock?.genome ?? "—"}</span>
                <span className={cx("lock-index__hit", !hit && "is-missing")}>
                  {hit ? t("lock.hitOk") : t("lock.hitMissing")}
                </span>
              </a>
            </li>
          );
        })}
      </ol>
      <div className="source-foot">
        <SourceChip path="demo-data/queries.json" field="coord_lock / residue_hit / ensembl_map_check" />
      </div>
    </div>
  );
}

function LockCaseView() {
  const { t } = useApp();
  const route = useRoute();
  const { queries } = useApp();
  const geneSeg = (route.segments[1] ?? "").toUpperCase();
  const mutSeg = (route.segments[2] ?? "").toUpperCase();
  const q = findQuery(queries, geneSeg, mutSeg);
  const geneState = useGene(q?.gene ?? null);
  if (!q) return null;
  const row = lockCase(q);
  const split = lengthSplit(geneState.data, q);
  const codon = codonArrow(row.codonRef, row.codonAlt);
  const pdb = row.pdbId ? row.pdbId.toUpperCase() : null;

  const steps = [
    { id: "genome", n: "1", label: t("lock.stepGenome"), value: dash(row.genome), copy: row.genome },
    {
      id: "cdna",
      n: "2",
      label: t("lock.stepCdna"),
      value: dash(row.cdna),
      extra: [codon ? `${t("lock.codon")} ${codon}` : null, row.hgvsP].filter(Boolean).join(" · ") || null,
      copy: row.cdna,
    },
    { id: "uniprot", n: "3", label: t("lock.stepUniprot"), value: dash(row.uniprot), copy: row.uniprot },
    {
      id: "af",
      n: "4",
      label: t("lock.stepAf"),
      value: row.afId && row.afRes != null ? `${row.afId} res ${row.afRes}` : "—",
      copy: row.afId,
    },
    {
      id: "pdb",
      n: "5",
      label: t("lock.stepPdb"),
      value: pdb && row.pdbChain ? `${pdb} ${row.pdbChain}` : "—",
      extra: pdb
        ? `${t("lock.auth")} ${dash(row.authSeq)} · ${t("lock.label")} ${dash(row.labelSeq)}`
        : t("lock.noResidueHit"),
      copy: pdb,
    },
  ];

  return (
    <div className="container page lock-page">
      <nav className="crumb" aria-label="Breadcrumb">
        <a href="#/lock">{t("lock.index")}</a>
        <span className="crumb__sep" aria-hidden="true">
          ›
        </span>
        <a href={queryHref(q)}>
          {row.gene} {row.mut}
        </a>
      </nav>
      <header className="lock-hero">
        <span className="eyebrow">{t("lock.title")}</span>
        <h1 className="display">
          {row.gene} {row.mut}
        </h1>
        <p className="lede">{t("lock.headline")}</p>
      </header>

      <ol className="lock-chain">
        {steps.map((step) => (
          <li key={step.id} className="lock-step">
            <span className="lock-step__n mono" aria-hidden="true">
              {step.n}
            </span>
            <div>
              <span className="eyebrow">{step.label}</span>
              <p className={cx("lock-step__value mono", step.value === "—" && "is-missing")}>{step.value}</p>
              {step.extra && <p className="muted">{step.extra}</p>}
              {step.copy && step.value !== "—" && <CopyButton value={step.copy} />}
            </div>
          </li>
        ))}
      </ol>

      <section className="lock-defs">
        <h2>{t("lock.defsTitle")}</h2>
        <dl>
          <div>
            <dt className="mono">{t("lock.auth")}</dt>
            <dd>{t("lock.authDef")}</dd>
          </div>
          <div>
            <dt className="mono">{t("lock.label")}</dt>
            <dd>{t("lock.labelDef")}</dd>
          </div>
        </dl>
        {row.gene === "BRAF" && row.mut === "V600E" && (
          <p className="lock-example mono">{t("lock.brafExample")}</p>
        )}
      </section>

      {split && (
        <section className="lock-split">
          <h2>{t("lock.splitTitle")}</h2>
          <p>
            {t("lock.splitBody", {
              transcript: split.transcriptId,
              mane: split.maneLength,
              acc: split.uniprotAcc,
              uni: split.uniprotLength,
            })}
          </p>
          {row.gene === "KRAS" && <p>{t("lock.splitKras")}</p>}
          <p className="muted">{t("lock.splitScore")}</p>
          <SourceChip path={`demo-data/genes/${row.gene}.json`} field="uniprot.length / transcripts[].protein_length" />
        </section>
      )}

      {!row.residueHitRecorded && (
        <p className="notice notice--amber">{t("lock.residueMissing")}</p>
      )}

      <section className="lock-ensembl">
        <h2>{t("lock.ensemblTitle")}</h2>
        <p className="mono">
          HTTP {dash(row.ensemblStatus)}
          {row.mappingNote ? ` · ${row.mappingNote}` : ""}
        </p>
        {row.ensemblUrl && (
          <p className="mono tiny">
            <a href={row.ensemblUrl} target="_blank" rel="noreferrer">
              {row.ensemblUrl}
            </a>
          </p>
        )}
        <pre className="lock-json">{row.ensemblPayload != null ? JSON.stringify(row.ensemblPayload, null, 2) : "—"}</pre>
      </section>

      <div className="lock-actions">
        <a className="btn btn--ghost" href={queryHref(q)}>
          {t("lock.openVariant")}
        </a>
        <a className="btn btn--ghost" href="#/lock">
          {t("lock.index")}
        </a>
      </div>
      <div className="source-foot">
        <SourceChip path="demo-data/queries.json" field="coord_lock" />
        <SourceChip path="demo-data/queries.json" field="residue_hit" />
        <SourceChip path="demo-data/queries.json" field="ensembl_map_check" />
        <SourceChip path="demo-data/queries.json" field="consequences[].codon_ref / codon_alt" />
      </div>
    </div>
  );
}
