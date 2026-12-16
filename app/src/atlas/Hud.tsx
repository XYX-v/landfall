import { useEffect, useState } from "react";
import { probeApi } from "../lib/api";
import { useJson } from "../lib/data";
import { useApp } from "../lib/store";
import type { CoverageFile } from "../lib/types";

export function AtlasHud() {
  const { t } = useApp();
  const file = useJson<CoverageFile>("demo-data/coverage.json");
  const [live, setLive] = useState<"off" | "on">("off");

  useEffect(() => {
    let alive = true;
    probeApi().then((base) => {
      if (alive) setLive(base ? "on" : "off");
    });
    return () => {
      alive = false;
    };
  }, []);

  const cov = file.data;
  if (!cov) return null;
  const am = cov.fields.am;
  return (
    <div className="atlas-hud" aria-label={t("live.hud")}>
      <span className="atlas-hud__chip mono">
        {cov.n_genes} · {cov.n_queries}
      </span>
      {am && (
        <span className="atlas-hud__chip mono" title={t("data.coverageSub")}>
          AM {am.present}/{cov.n_queries}
        </span>
      )}
      {cov.genes_without_query.map((g) => (
        <a key={g} className="atlas-hud__chip" href={`#/gene/${g}`}>
          {g} {t("search.noDemo")}
        </a>
      ))}
      <span className={`atlas-hud__chip atlas-hud__live${live === "on" ? " is-on" : ""}`}>
        {live === "on" ? t("live.on") : t("live.off")}
      </span>
    </div>
  );
}
