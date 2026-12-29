import { useState } from "react";
import { useApp } from "../lib/store";
import { navigate } from "../lib/url";
import { parseInput } from "../lib/query";
import { geneOf, resolveMutation, suggestAlts } from "../lib/lookup";

/** Open any substitution of this gene. Typing a site alone lists its 19 options. */
export function GeneOpen({ symbol }: { symbol: string }) {
  const { t, lookup, fullSet } = useApp();
  const [text, setText] = useState("");
  const [error, setError] = useState<string | null>(null);
  const gene = geneOf(lookup, symbol);
  if (!gene?.wt) return null;

  const raw = text.trim().replace(new RegExp(`^${symbol}[\\s:]+`, "i"), "");
  const site = raw.match(/^(?:p\.)?([A-Z])?(\d{1,5})$/i);
  const options = site ? suggestAlts(lookup, symbol, Number(site[2]), site[1]?.toUpperCase() ?? null, fullSet, 19) : [];

  const explain = (mut: string | null): string | null => {
    const r = resolveMutation(lookup, symbol, mut);
    if (r.ok) return null;
    if (r.reason === "wrong-wt") {
      return t("miss.wrongWt", { gene: symbol, pos: String(r.pos ?? ""), given: (mut ?? "").slice(0, 1), expected: r.expectedWt ?? "—" });
    }
    if (r.reason === "out-of-range") return t("miss.outOfRange", { gene: symbol, length: String(gene.length) });
    if (r.reason === "same-aa") return t("miss.sameAa");
    return t("miss.badFormat");
  };

  return (
    <form
      className="gene-open"
      onSubmit={(e) => {
        e.preventDefault();
        if (options.length) return;
        if (site) {
          const pos = Number(site[2]);
          const ref = gene.wt?.[pos - 1];
          setError(ref
            ? t("miss.wrongWt", { gene: symbol, pos: String(pos), given: (site[1] ?? "").toUpperCase(), expected: ref })
            : t("miss.outOfRange", { gene: symbol, length: String(gene.length) }));
          return;
        }
        const mut = parseInput(`${symbol} ${raw}`).mut;
        const problem = explain(mut);
        if (problem) setError(problem);
        else navigate(`/v/${symbol}/${mut}`);
      }}
    >
      <label htmlFor="gene-open-input">{t("gene.openAny", { gene: symbol })}</label>
      <div className="gene-open__row">
        <input
          id="gene-open-input"
          value={text}
          onChange={(e) => {
            setText(e.target.value);
            setError(null);
          }}
          placeholder={t("gene.openPlaceholder", { ex: `${gene.wt[Math.min(9, gene.wt.length - 1)]}${Math.min(10, gene.wt.length)}` })}
          autoComplete="off"
          autoCapitalize="characters"
          spellCheck={false}
          aria-describedby="gene-open-note"
          aria-invalid={!!error}
        />
        <button type="submit" className="btn btn--solid" disabled={!raw}>{t("action.open")}</button>
      </div>
      <p id="gene-open-note" className={error ? "gene-open__error" : "muted"} role={error ? "alert" : undefined}>
        {error ?? t("gene.openNote", { length: String(gene.length) })}
      </p>
      {options.length > 0 && (
        <div className="alt-grid">
          {options.map((o) => (
            <a key={o.mutation} className={o.full ? "alt-cell is-full" : "alt-cell"} href={`#/v/${o.symbol}/${o.mutation}`}>
              <span className="alt-cell__mut mono">{o.mutation}</span>
              {o.full && <span className="alt-cell__flag">{t("derived.hasFull")}</span>}
            </a>
          ))}
        </div>
      )}
    </form>
  );
}
