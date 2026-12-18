import { useApp } from "../lib/store";
import { useRoute } from "../lib/router";
import { useGene } from "../lib/data";
import { fmt, fmtDelta } from "../lib/format";
import { Badge, Loading, SourceChip } from "../components/ui";
import {
  PAIR_SCOPE,
  buildPair,
  collapseImpacts,
  inPairScope,
  pairHref,
  pairPack,
} from "../lib/pair";

function dash(v: string | number | null | undefined): string {
  if (v == null || v === "") return "—";
  return String(v);
}

export function PairPage() {
  const route = useRoute();
  const gene = (route.segments[1] ?? "").toUpperCase();
  const mut = (route.segments[2] ?? "").toUpperCase();
  const chembl = (route.segments[3] ?? "").toUpperCase();
  if (!gene) return <PairIndex />;
  if (!mut) return <PairIndex />;
  if (!chembl) return <PairVariant gene={gene} mut={mut} />;
  return <PairCase gene={gene} mut={mut} chembl={chembl} />;
}

function PairIndex() {
  const { t } = useApp();
  return (
    <div className="container page lock-page">
      <header className="lock-hero">
        <span className="eyebrow">{t("pair.title")}</span>
        <h1 className="display">{t("pair.headline")}</h1>
        <p className="lede">{t("pair.lede")}</p>
        <p className="muted">{t("pair.scope")}</p>
      </header>
      <ol className="lock-index">
        {PAIR_SCOPE.map((s) => (
          <li key={`${s.gene}-${s.mut}`}>
            <a href={s.gene === "BRAF" && s.mut === "V600E" ? pairHref("BRAF", "V600E", "CHEMBL2348989") : pairHref(s.gene, s.mut)}>
              <strong className="mono">
                {s.gene} {s.mut}
              </strong>
              <span className="muted">{s.source === "bundle" ? t("pair.srcBundle") : t("pair.srcL3")}</span>
              <span className="mono">{s.gene === "BRAF" && s.mut === "V600E" ? "CHEMBL2348989" : ""}</span>
            </a>
          </li>
        ))}
      </ol>
      <div className="source-foot">
        <SourceChip path="demo-data/genes/BRAF.json" field="chembl.pairs / chembl.impacts" />
        <SourceChip path="demo-data/index.json" field="l3_examples" />
      </div>
    </div>
  );
}

function PairVariant({ gene, mut }: { gene: string; mut: string }) {
  const { t, index } = useApp();
  const scope = inPairScope(gene, mut);
  const geneState = useGene(scope?.source === "bundle" ? gene : null);
  if (!scope) {
    return (
      <div className="container page">
        <h1 className="display">{t("pair.outOfScope")}</h1>
        <p className="lede">{t("pair.scope")}</p>
        <a className="btn btn--ghost" href="#/pair">
          {t("pair.index")}
        </a>
      </div>
    );
  }
  if (scope.source === "bundle" && geneState.loading) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }
  if (scope.source === "l3_examples" && !index) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }
  const pack = pairPack(geneState.data, index, gene, mut);
  if (!pack) {
    return (
      <div className="container page">
        <h1 className="display">{t("pair.notFound")}</h1>
        <a className="btn btn--ghost" href="#/pair">
          {t("pair.index")}
        </a>
      </div>
    );
  }
  const list = collapseImpacts(pack.impacts);
  const fromPairs = pack.pairs.filter((p) => !list.some((i) => i.chembl_id === p.chembl_id));
  return (
    <div className="container page lock-page">
      <nav className="crumb" aria-label="Breadcrumb">
        <a href="#/pair">{t("pair.index")}</a>
        <span className="crumb__sep">›</span>
        <span className="mono">
          {gene} {mut}
        </span>
      </nav>
      <header className="lock-hero">
        <h1 className="display">
          {gene} {mut}
        </h1>
        <p className="lede">{t("pair.variantSub")}</p>
      </header>
      <ol className="lock-index">
        {list.map((i) => (
          <li key={`${i.chembl_id}-${i.source}-${i.standard_type}`}>
            <a href={pairHref(gene, mut, i.chembl_id)}>
              <strong className="mono">{i.pref_name ?? i.chembl_id}</strong>
              <span className="muted">
                {i.source ?? "—"}
                {i.n_assays > 1 ? ` · ${i.n_assays}` : ""}
              </span>
              <span className="mono">{i.y === 1 ? "≥10×" : dash(fmtDelta(i.delta_pchembl, 2))}</span>
            </a>
          </li>
        ))}
        {fromPairs.map((p) => (
          <li key={`pair-${p.chembl_id}`}>
            <a href={pairHref(gene, mut, p.chembl_id)}>
              <strong className="mono">{p.pref_name ?? p.chembl_id}</strong>
              <span className="muted">{t("pair.layerExperiment")}</span>
              <span className="mono">{dash(fmtDelta(p.delta_pchembl, 2))}</span>
            </a>
          </li>
        ))}
      </ol>
      <div className="source-foot">
        <SourceChip path={pack.dataSource} field={pack.dataField} />
      </div>
    </div>
  );
}

function PairCase({ gene, mut, chembl }: { gene: string; mut: string; chembl: string }) {
  const { t, index } = useApp();
  const scope = inPairScope(gene, mut);
  const geneState = useGene(scope?.source === "bundle" ? gene : null);
  if (!scope) {
    return (
      <div className="container page">
        <h1 className="display">{t("pair.outOfScope")}</h1>
        <a className="btn btn--ghost" href="#/pair">
          {t("pair.index")}
        </a>
      </div>
    );
  }
  if (scope.source === "bundle" && geneState.loading) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }
  if (scope.source === "l3_examples" && !index) {
    return (
      <div className="container page">
        <Loading />
      </div>
    );
  }
  const pack = pairPack(geneState.data, index, gene, mut);
  const row = pack ? buildPair(pack, chembl) : null;
  if (!pack || !row) {
    return (
      <div className="container page">
        <h1 className="display">{t("pair.notFound")}</h1>
        <a className="btn btn--ghost" href={pairHref(gene, mut)}>
          {gene} {mut}
        </a>
      </div>
    );
  }
  const impact = row.impacts[0] ?? null;
  return (
    <div className="container page lock-page">
      <nav className="crumb" aria-label="Breadcrumb">
        <a href="#/pair">{t("pair.index")}</a>
        <span className="crumb__sep">›</span>
        <a href={pairHref(gene, mut)}>
          {gene} {mut}
        </a>
        <span className="crumb__sep">›</span>
        <span className="mono">{row.chemblId}</span>
      </nav>
      <header className="lock-hero">
        <span className="eyebrow">{t("pair.title")}</span>
        <h1 className="display">{row.name ?? row.chemblId}</h1>
        <p className="lede">
          {gene} {mut}
        </p>
      </header>

      <section className="lock-defs">
        <h2>1. {t("pair.layerExperiment")}</h2>
        <p className="muted">{t("pair.layerExperimentNote")}</p>
        <dl className="lock-defs-grid">
          <div>
            <dt>WT pChEMBL</dt>
            <dd className="mono">{fmt(row.pair?.wt_pchembl ?? impact?.wt_pchembl, 2)}</dd>
          </div>
          <div>
            <dt>mut pChEMBL</dt>
            <dd className="mono">{fmt(row.pair?.mut_pchembl ?? impact?.mut_pchembl, 2)}</dd>
          </div>
          <div>
            <dt>Δ</dt>
            <dd className="mono">{fmtDelta(row.pair?.delta_pchembl ?? impact?.delta_pchembl, 2)}</dd>
          </div>
          <div>
            <dt>{t("variant.type")}</dt>
            <dd className="mono">{dash(row.pair?.standard_type ?? impact?.standard_type)}</dd>
          </div>
          <div>
            <dt>units</dt>
            <dd className="mono">{dash(row.pair?.standard_units)}</dd>
          </div>
          <div>
            <dt>source</dt>
            <dd className="mono">{dash(impact?.source ?? (row.pair ? "pairs" : null))}</dd>
          </div>
        </dl>
        {row.pairMethod && <p className="footnote mono">{row.pairMethod}</p>}
      </section>

      <section className="lock-defs">
        <h2>2. {t("pair.layerL3")}</h2>
        <p className="muted">{t("pair.layerL3Note")}</p>
        {row.impacts.length === 0 ? (
          <p className="muted">—</p>
        ) : (
          row.impacts.map((i) => (
            <dl className="lock-defs-grid" key={`${i.source}-${i.standard_type}`}>
              <div>
                <dt>y ≥10×</dt>
                <dd>{i.y === 1 ? <Badge tone="bad">y=1</Badge> : i.y == null ? "—" : "0"}</dd>
              </div>
              <div>
                <dt>{t("variant.colVolume")}</dt>
                <dd className="mono">{i.abs_delta_volume == null ? "—" : fmt(i.abs_delta_volume, 1)}</dd>
              </div>
              <div>
                <dt>split</dt>
                <dd className="mono">{dash(i.split)}</dd>
              </div>
              <div>
                <dt>predictor</dt>
                <dd className="mono">{dash(i.predictor)}</dd>
              </div>
              <div>
                <dt>GBDT</dt>
                <dd className="mono">{fmt(i.p_gbdt, 3)}</dd>
              </div>
              <div>
                <dt>assays</dt>
                <dd className="mono">{i.n_assays}</dd>
              </div>
            </dl>
          ))
        )}
      </section>

      <section className="lock-split">
        <h2>3. {t("pair.layerContext")}</h2>
        <p>
          {t("pair.contextBody", {
            pairs: dash(row.nPairsAll ?? row.nPairs),
            impacts: row.nImpacts,
            exp: row.nExperiment,
            pred: row.nPrediction,
            pos: dash(row.nPosAll),
            split: dash(row.split),
          })}
        </p>
        <p className="muted">{t("pair.scope")}</p>
      </section>

      <div className="lock-actions">
        <a className="btn btn--ghost" href={`#/v/${gene}/${mut}?sec=compounds`}>
          {t("pair.openCompounds")}
        </a>
        <a className="btn btn--ghost" href={pairHref(gene, mut)}>
          {gene} {mut}
        </a>
      </div>
      <div className="source-foot">
        <SourceChip path={row.dataSource} field={row.dataField} />
      </div>
    </div>
  );
}
