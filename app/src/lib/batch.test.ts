import { describe, expect, test } from "vitest";
import { honestyReport, parseBatchText, parseVcfText, payloadCsv, type AnnotatePayload, type LabRow } from "./batch";

describe("parseBatchText", () => {
  test("plain lines become numbered queries", () => {
    const rows = parseBatchText("BRAF V600E\nEGFR T790M\n");
    expect(rows).toEqual([
      { input_id: "row-1", query: "BRAF V600E" },
      { input_id: "row-2", query: "EGFR T790M" },
    ]);
  });

  test("csv keeps input_id", () => {
    const rows = parseBatchText("input_id,query\nr1,BRAF V600E\nr2,EGFR T790M\n");
    expect(rows).toEqual([
      { input_id: "r1", query: "BRAF V600E" },
      { input_id: "r2", query: "EGFR T790M" },
    ]);
  });

  test("gene columns assemble a query", () => {
    const rows = parseBatchText("gene,ref,pos,alt\nBRAF,V,600,E\n");
    expect(rows).toEqual([{ input_id: "row-1", query: "BRAF V600E" }]);
  });

  test("vcf keeps missense and does not drop indels", () => {
    const text = [
      "##fileformat=VCFv4.2",
      "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp\">",
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
      "7\t140753336\trs1\tA\tT\t.\tPASS\t.",
      "7\t140753336\tbraf_csq\tA\tT\t.\tPASS\tCSQ=T|missense_variant|MODERATE|BRAF|ENSG|Transcript|ENST|protein_coding|15/18||c.1799T>A|p.Val600Glu",
      "2\t123\tindel1\tAC\tA\t.\tPASS\t.",
    ].join("\n");
    const rows = parseBatchText(text);
    expect(rows.map((r) => r.query)).toEqual([
      "chr7:140753336A>T",
      "BRAF V600E",
      "UNSUPPORTED 2:123 AC>A",
    ]);
    expect(parseVcfText(text)).toHaveLength(3);
  });

  test("vcf splits multi-allelic SNVs", () => {
    const text = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", "7\t1\t.\tA\tT,C\t.\t.\t."].join("\n");
    expect(parseVcfText(text).map((r) => r.query)).toEqual(["chr7:1A>T", "chr7:1A>C"]);
  });

  test("maf keeps non-missense", () => {
    const text = "Hugo_Symbol\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\nBRAF\tMissense_Mutation\tp.V600E\ts1\nTP53\tNonsense_Mutation\tp.R213*\ts2\n";
    const rows = parseBatchText(text);
    expect(rows[0]).toEqual({ input_id: "s1", query: "BRAF V600E" });
    expect(rows[1].query.toLowerCase()).toContain("unsupported");
  });
});

describe("payloadCsv", () => {
  test("writes release and disclaimer, never a numeric zero for missing AM", () => {
    const payload: AnnotatePayload = {
      schema: "landfall.annotation.v1",
      release: "2026.12",
      disclaimer: "research/teaching only; not for clinical decision-making",
      n: 1,
      rows: [
        {
          schema: "landfall.annotation.v1",
          input_id: "r1",
          query: "EGFR T790M",
          status: "partial",
          reason: "missing am",
          gene: "EGFR",
          mutation: "T790M",
          protein_pos: 790,
          aa_ref: "T",
          aa_alt: "M",
          transcript: null,
          catalog_hit: true,
          detail_href: "#/v/EGFR/T790M",
          l1_p: 0.9,
          l1_missing: false,
          l1_model: "l1-evo-0.1",
          l1_reason: null,
          am_p: null,
          am_missing: true,
          l2_p: 0.6,
          l2_missing: false,
          l2_model: "l2-evo-0.3",
          l2_reason: null,
          l3_available: true,
          l3_reason: null,
          scores: {
            l1: { value: 0.9, available: true },
            am: { value: null, available: false, reason: "missing" },
            l2: { value: 0.6, available: true },
            l3: { value: 1, available: true },
          },
          clinvar_summary: "drug_response",
          gnomad_af: null,
          structure_summary: null,
          error: null,
          disclaimer: "research/teaching only; not for clinical decision-making",
        },
      ],
    };
    const csv = payloadCsv(payload);
    expect(csv).toContain("2026.12");
    expect(csv).toContain("research/teaching only");
    const amCol = csv.trim().split("\n")[1].split(",")[7];
    expect(amCol).toBe("");
  });
});

describe("honestyReport", () => {
  const base = (over: Partial<LabRow> & Pick<LabRow, "query" | "status" | "scores">): LabRow => ({
    schema: "landfall.annotation.v1",
    input_id: "r",
    reason: null,
    gene: "BRAF",
    mutation: "V600E",
    protein_pos: 600,
    aa_ref: "V",
    aa_alt: "E",
    transcript: null,
    catalog_hit: true,
    detail_href: "#/v/BRAF/V600E",
    l1_p: over.scores.l1.value,
    l1_missing: !over.scores.l1.available,
    l1_model: "l1-evo-0.1",
    l1_reason: over.scores.l1.reason ?? null,
    am_p: over.scores.am.value,
    am_missing: !over.scores.am.available,
    l2_p: over.scores.l2.value,
    l2_missing: !over.scores.l2.available,
    l2_model: null,
    l2_reason: over.scores.l2.reason ?? null,
    l3_available: false,
    l3_reason: "open the variant page",
    clinvar_summary: null,
    gnomad_af: null,
    structure_summary: "mapped",
    error: null,
    disclaimer: "research/teaching only; not for clinical decision-making",
    ...over,
  });

  test("counts missing AM and ClinVar conflict without filling zeros", () => {
    const rows = [
      base({
        query: "BRAF V600E",
        status: "ok",
        clinvar_summary: "Conflicting interpretations of pathogenicity",
        scores: {
          l1: { value: 0.992, available: true },
          am: { value: 0.993, available: true },
          l2: { value: 0.597, available: true },
          l3: { value: null, available: false, reason: "open page" },
        },
      }),
      base({
        query: "EGFR T790M",
        status: "partial",
        gene: "EGFR",
        mutation: "T790M",
        structure_summary: null,
        scores: {
          l1: { value: 0.949, available: true },
          am: { value: null, available: false, reason: "not recorded" },
          l2: { value: 0.4, available: true },
          l3: { value: null, available: false },
        },
      }),
      base({
        query: "COL6A3 R1H",
        status: "partial",
        gene: "COL6A3",
        catalog_hit: false,
        detail_href: null,
        model_domain: "panel",
        scores: {
          l1: { value: 0.2, available: true },
          am: { value: null, available: false, reason: "panel has no AM" },
          l2: { value: 0.1, available: true },
          l3: { value: null, available: false },
        },
      }),
    ];
    const report = honestyReport(rows);
    expect(report.missingAm).toEqual(["EGFR T790M", "COL6A3 R1H"]);
    expect(report.noStructure).toEqual(["EGFR T790M"]);
    expect(report.noAtlas).toEqual(["COL6A3 R1H"]);
    expect(report.highScoreConflict).toEqual(["BRAF V600E"]);
    expect(report.byStatus.ok).toBe(1);
    expect(report.byStatus.partial).toBe(2);
  });
});
