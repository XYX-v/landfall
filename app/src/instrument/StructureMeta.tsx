import { Missing, SourceChip, cx } from "../components/ui";
import { fmt } from "../lib/format";
import { useApp } from "../lib/store";
import type { GeneBundle, StructurePayload } from "../lib/types";

type RmsdRow = { rmsd_ca: number; n_pairs: number; confidence?: string | null } | null;

export function StructureMeta({
  gene,
  structure,
  rmsd,
  afDb,
  acc,
  pdbe,
  pdbId,
}: {
  gene: GeneBundle;
  structure: StructurePayload | null;
  rmsd: RmsdRow;
  afDb: string | null;
  acc: string | null;
  pdbe: string | null;
  pdbId: string | null;
}) {
  const { t } = useApp();
  return (
    <div className="structure-block structure-block--meta">
      <aside className="structure-meta">
        <div className="sm-row">
          <span className="eyebrow">AlphaFold</span>
          <span className="mono">{structure?.af?.model_id ?? t("state.missing")}</span>
        </div>
        <div className="sm-row">
          <span className="eyebrow">{t("variant.meanPlddt")}</span>
          <span className="mono">{fmt(structure?.af?.mean_plddt, 1)}</span>
        </div>
        <div className="sm-row">
          <span className="eyebrow">{t("variant.coverage")}</span>
          <span className="mono">{structure?.af?.coverage ? `${fmt(structure.af.coverage * 100, 1)}%` : "—"}</span>
        </div>
        <div className="sm-row">
          <span className="eyebrow">{t("variant.experimentalPdb")}</span>
          <span className="mono">{structure?.xp?.pdb_id ?? t("state.missing")}</span>
        </div>
        <div className="sm-row">
          <span className="eyebrow">{t("variant.ligands")}</span>
          <span className="mono">{structure?.xp ? structure.xp.ligands.length : "—"}</span>
        </div>
        <div className="sm-row">
          <span className="eyebrow">{t("variant.rmsd")}</span>
          {rmsd ? (
            <span className={cx("mono", rmsd.rmsd_ca > 5 && "is-bad")}>
              {t("variant.rmsdValue", { v: fmt(rmsd.rmsd_ca, 2), n: rmsd.n_pairs, c: rmsd.confidence ?? "—" })}
            </span>
          ) : (
            <Missing>{t("variant.rmsdNone")}</Missing>
          )}
        </div>
        <p className="footnote">{t("variant.structureCaNote")}</p>
        <p className="footnote">
          {t("variant.structureSource")}:{" "}
          <span className="mono">{structure?.af?.source_file ?? structure?.xp?.source_file ?? "—"}</span>
        </p>
        <div className="structure-ext structure-ext--stack">
          {afDb && (
            <a href={afDb} target="_blank" rel="noreferrer">
              {t("variant.openAfDb", { acc: acc ?? "" })}
            </a>
          )}
          {pdbe && pdbId && (
            <a href={pdbe} target="_blank" rel="noreferrer">
              {t("variant.openPdbe", { pdb: pdbId })}
            </a>
          )}
        </div>
        {rmsd && rmsd.rmsd_ca > 5 && <p className="notice notice--amber">{t("variant.rmsdConflict")}</p>}
        <SourceChip path={`structures/${gene.symbol}.json`} field="af.ca / xp.ca / ligands" />
        <SourceChip path="results/superposition.json" field="ligand_onto_alphafold" />
      </aside>
    </div>
  );
}
