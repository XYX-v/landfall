import { useEffect, useState } from "react";
import {
  disableLocalApi,
  enableLocalApi,
  isPublicHost,
  probeApi,
  subscribeLocalApi,
  wantsLocalApi,
} from "../lib/api";
import { useJson } from "../lib/data";
import { useApp } from "../lib/store";
import type { CoverageFile } from "../lib/types";

export function AtlasHud() {
  const { t } = useApp();
  const file = useJson<CoverageFile>("demo-data/coverage.json");
  const [live, setLive] = useState<"off" | "on" | "probing">("off");

  useEffect(() => {
    let alive = true;
    const refresh = () => {
      if (isPublicHost() && !wantsLocalApi()) {
        if (alive) setLive("off");
        return;
      }
      if (alive) setLive("probing");
      probeApi().then((base) => {
        if (alive) setLive(base ? "on" : "off");
      });
    };
    refresh();
    const unsub = subscribeLocalApi(refresh);
    return () => {
      alive = false;
      unsub();
    };
  }, []);

  const cov = file.data;
  if (!cov) return null;
  const am = cov.fields.am;

  const onToggle = async () => {
    if (live === "on") {
      disableLocalApi();
      setLive("off");
      return;
    }
    setLive("probing");
    const base = await enableLocalApi();
    setLive(base ? "on" : "off");
  };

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
      <button
        type="button"
        className={`atlas-hud__chip atlas-hud__live${live === "on" ? " is-on" : ""}`}
        onClick={onToggle}
        disabled={live === "probing"}
      >
        {live === "on" ? t("live.on") : live === "probing" ? t("live.connecting") : isPublicHost() ? t("live.connect") : t("live.off")}
      </button>
    </div>
  );
}
