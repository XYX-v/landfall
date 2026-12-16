import { useEffect } from "react";
import { useRoute } from "./lib/router";
import { usePointerFollow } from "./lib/motion";
import { useApp } from "./lib/store";
import { Header, Footer } from "./components/Chrome";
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

export function App() {
  const route = useRoute();
  const { t } = useApp();
  usePointerFollow();
  const [head, sub] = route.segments;
  const tool = !head || head === "v" || head === "search" || head === "gene";
  const lab = head === "models" || head === "research" || head === "data" || head === "about" || head === "guide" || head === "compare";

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
    };
    if (head === "v" && sub) {
      document.title = `${sub} ${route.segments[2] ?? ""} — Landfall`;
    } else if (head === "gene" && sub) {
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
  else if (head === "gene" && sub) page = <GenePage />;
  else page = <NotFound />;

  return (
    <>
      <a className="skip-link" href="#main">
        跳到主内容 / Skip to content
      </a>
      <Header />
      <main
        id="main"
        key={route.path}
        className={cx(
          (!head || head === "v" || head === "search" || head === "gene") && "main--desk",
          lab && "main--lab",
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
