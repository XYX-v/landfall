import { Link } from "react-router-dom";
import { copy } from "../../i18n";
import { coordsFor, humanLine } from "../../lib/human";
import { findQuery, formatAf, gnomadChosen, primaryHit, transcriptOf } from "../../lib/select";
import { reportPath } from "../../lib/parseQuery";
import { useSession } from "../../store/session";
import { ProteinRuler } from "../viz/ProteinRuler";
import { TranscriptTrack } from "../viz/TranscriptTrack";

export function ReportPreview({ query }: { query: string }) {
  const lang = useSession((s) => s.lang);
  const demo = useSession((s) => s.demo);
  const t = copy(lang);
  const qdoc = demo ? findQuery(demo.queries, query) : undefined;
  const bundle = qdoc?.gene && demo ? demo.genes[qdoc.gene] : undefined;
  const iso = qdoc?.active_transcript_id || bundle?.active_transcript_id || bundle?.transcripts[0]?.transcript_id;
  const transcript = transcriptOf(bundle, iso);
  const hit = primaryHit(qdoc, iso);
  const coords = coordsFor(qdoc, bundle, iso);
  const summary = humanLine(qdoc, bundle, hit, lang);
  const gnomad = gnomadChosen(qdoc);
  const pos = hit?.protein_pos ?? undefined;

  return (
    <div className="preview-frame" data-testid="home-preview" id="screen-preview">
      <div className="preview-chrome">
        <span className="preview-dots" aria-hidden="true" />
        <span className="preview-title">
          Landfall · {qdoc?.query ?? query}
        </span>
        <Link className="preview-open" to={reportPath(query)}>
          {t.startCta}
        </Link>
      </div>
      <div className="preview-body">
        <p className="preview-summary">{summary || t.unwritten}</p>
        <dl className="preview-coords">
          <div>
            <dt>{t.genome}</dt>
            <dd>{coords.genome}</dd>
          </div>
          <div>
            <dt>{t.uniprot}</dt>
            <dd>{coords.uniprot}</dd>
          </div>
          <div>
            <dt>gnomAD</dt>
            <dd>{formatAf(gnomad?.af) ?? t.unwritten}</dd>
          </div>
        </dl>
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
          activePos={pos}
        />
      </div>
    </div>
  );
}
