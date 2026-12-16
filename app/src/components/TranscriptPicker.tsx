import { useMemo } from "react";
import type { GeneBundle, QueryRecord } from "../lib/types";
import { useApp } from "../lib/store";
import { soTerm } from "../lib/format";
import { Badge } from "./ui";

export function TranscriptPicker({
  gene,
  query,
  transcriptId,
  onChange,
}: {
  gene: GeneBundle;
  query: QueryRecord;
  transcriptId: string;
  onChange: (id: string) => void;
}) {
  const { t, lang } = useApp();
  const rows = useMemo(() => {
    const withCons = new Map(query.consequences.map((c) => [c.transcript_id, c]));
    return gene.transcripts
      .map((tr) => ({ tr, c: withCons.get(tr.transcript_id) ?? null }))
      .sort((a, b) => {
        if (a.tr.is_mane_select !== b.tr.is_mane_select) return a.tr.is_mane_select ? -1 : 1;
        if (!!a.c !== !!b.c) return a.c ? -1 : 1;
        return b.tr.protein_length - a.tr.protein_length;
      });
  }, [gene.transcripts, query.consequences]);

  const current = rows.find((r) => r.tr.transcript_id === transcriptId);
  const label = (r: (typeof rows)[number]) => {
    const bits = [r.tr.transcript_id];
    if (r.tr.is_mane_select) bits.push("MANE");
    bits.push(`${r.tr.protein_length} aa`);
    if (r.c) bits.push(r.c.in_cds ? soTerm(r.c.so_term, lang) : t("variant.transcriptOutOfRange"));
    else bits.push("—");
    return bits.join(" · ");
  };

  return (
    <div className="tx-picker">
      <div className="tx-picker__top">
        <span className="eyebrow">{t("variant.transcriptPicker")}</span>
        <span className="tiny muted">{t("variant.transcriptCount", { n: gene.transcripts.length })}</span>
      </div>
      <select
        className="tx-picker__select"
        value={transcriptId}
        onChange={(e) => onChange(e.target.value)}
        aria-label={t("variant.transcriptPicker")}
      >
        {rows.map((r) => (
          <option key={r.tr.transcript_id} value={r.tr.transcript_id}>
            {label(r)}
          </option>
        ))}
      </select>
      {current && (
        <div className="tx-picker__detail">
          <div className="tx-picker__badges">
            {current.tr.is_mane_select && <Badge tone="accent">{t("variant.mane")}</Badge>}
            <Badge tone={current.tr.matches_uniprot_sequence ? "good" : "bad"}>
              {current.tr.matches_uniprot_sequence ? t("variant.matchesUniprot") : t("variant.mismatchUniprot")}
            </Badge>
            {current.c?.so_term === "reference_mismatch" && <Badge tone="amber">{t("variant.transcriptRefMismatch")}</Badge>}
            {current.c && !current.c.in_cds && <Badge tone="amber">{t("variant.transcriptOutOfRange")}</Badge>}
          </div>
          <dl className="tx-picker__meta mono">
            <div>
              <dt>{t("common.protein")}</dt>
              <dd>{current.tr.protein_id ?? "—"}</dd>
            </div>
            <div>
              <dt>CDS</dt>
              <dd>{current.tr.cds_length} nt</dd>
            </div>
            <div>
              <dt>exons</dt>
              <dd>{current.tr.exons.length}</dd>
            </div>
            <div>
              <dt>strand</dt>
              <dd>{current.tr.strand === -1 ? "−" : "+"}</dd>
            </div>
          </dl>
          <p className="tx-picker__hint muted">{t("variant.transcriptHint")}</p>
        </div>
      )}
    </div>
  );
}
