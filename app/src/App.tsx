import { useEffect } from "react";
import { useRoute } from "./lib/router";
import { usePointerFollow } from "./lib/motion";
import { useApp } from "./lib/store";
import { navigate } from "./lib/url";
import { tourSeen } from "./lib/tour";
import { Header, Footer, DisclaimerStrip } from "./components/Chrome";
import { cx } from "./components/ui";
import { CommandPalette, SourceDrawer, Toast } from "./components/Overlays";
import { SearchPage } from "./pages/Search";
import { Variant } from "./pages/Variant";
import { Compare } from "./pages/Compare";
import { Models } from "./lab/Models";
import { Research } from "./lab/Research";
import { DataPage } from "./lab/Data";
import { About, NotFound } from "./lab/About";
import { Guide } from "./lab/Guide";
import { GenePage } from "./pages/Gene";
import { LabPage } from "./pages/Lab";
import { CoursePage } from "./pages/Course";
import { AuditPage } from "./pages/Audit";
import { GraphPage } from "./pages/Graph";
import { DrugPage } from "./pages/Drug";
import { LockPage } from "./pages/Lock";
import { PairPage } from "./pages/Pair";
import { DisagreePage } from "./pages/Disagree";

export function App() {
  const route = useRoute();
  const { t, queries } = useApp();
  usePointerFollow();
  const [head, sub] = route.segments;
  const tool = !head || head === "v" || head === "search" || head === "gene";
  const lab = head === "models" || head === "research" || head === "data" || head === "about" || head === "guide" || head === "compare" || head === "lab" || head === "course" || head === "audit" || head === "graph" || head === "drug" || head === "lock" || head === "pair" || head === "disagree";

  useEffect(() => {
    if (!queries.length || tourSeen()) return;
    if (head === "v") return;
    if (head && head !== "search") return;
    if (route.params.get("q")) return;
    navigate("/v/BRAF/V600E?tour=1", { replace: true });
  }, [queries.length, head, route.params.get("q")]);

  useEffect(() => {
    window.scrollTo({ top: 0, behavior: "auto" });
    const names: Record<string, string> = {
      models: t("nav.models"),
      research: t("nav.research"),
      data: t("nav.data"),
      about: t("nav.about"),
      search: t("nav.search"),
      compare: t("compare.title"),
      guide: t("nav.guide"),
      lab: t("nav.lab"),
      course: t("nav.course"),
      audit: t("nav.audit"),
      graph: t("nav.graph"),
      drug: t("drug.catalog"),
      lock: t("lock.title"),
      pair: t("pair.title"),
      disagree: t("disagree.title"),
    };
    if (head === "v" && sub) {
      document.title = `${sub} ${route.segments[2] ?? ""} — Landfall`;
    } else if (head === "lock" && sub) {
      document.title = `${sub} ${route.segments[2] ?? ""} — ${t("lock.title")}`;
    } else if (head === "pair" && sub) {
      document.title = `${sub} ${route.segments[2] ?? ""} — ${t("pair.title")}`;
    } else if (head === "gene" && sub) {
      document.title = `${sub} — Landfall`;
    } else if (head === "drug" && sub) {
      document.title = `${sub} — Landfall`;
    } else {
      document.title = head ? `Landfall — ${names[head] ?? head}` : `Landfall — ${t("brand.tagline")}`;
    }
  }, [route.path, t]);

  let page: React.ReactNode;
  if (!head) page = <SearchPage />;
  else if (head === "v" && sub) page = <Variant />;
  else if (head === "search") page = <SearchPage />;
  else if (head === "compare") page = <Compare />;
  else if (head === "models") page = <Models />;
  else if (head === "research") page = <Research />;
  else if (head === "data") page = <DataPage />;
  else if (head === "about") page = <About />;
  else if (head === "guide") page = <Guide />;
  else if (head === "lab") page = <LabPage />;
  else if (head === "course") page = <CoursePage />;
  else if (head === "audit") page = <AuditPage />;
  else if (head === "graph") page = <GraphPage />;
  else if (head === "drug") page = <DrugPage />;
  else if (head === "lock") page = <LockPage />;
  else if (head === "pair") page = <PairPage />;
  else if (head === "disagree") page = <DisagreePage />;
  else if (head === "gene" && sub) page = <GenePage />;
  else page = <NotFound />;

  return (
    <>
      <a className="skip-link" href="#main">
        跳到主内容 / Skip to content
      </a>
      <Header />
      {tool && <DisclaimerStrip />}
      <main
        id="main"
        key={route.path}
        className={cx(
          (!head || head === "v" || head === "search" || head === "gene") && "main--desk",
          lab && "main--lab",
          tool && "has-disclaimer",
        )}
      >
        {page}
      </main>
      {!tool && <Footer />}
      <CommandPalette />
      <SourceDrawer />
      <Toast />
    </>
  );
}
