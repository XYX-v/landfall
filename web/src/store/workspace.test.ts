import { beforeEach, describe, expect, it } from "vitest";
import { DEFAULT_LAYOUT, useWorkspace } from "./workspace";

describe("workspace layout", () => {
  beforeEach(() => {
    localStorage.clear();
    useWorkspace.setState({
      layout: { ...DEFAULT_LAYOUT },
      pinned: [],
      page: "home",
      guideOpen: false,
      sheetOpen: false,
    });
  });

  it("clamps panel sizes", () => {
    useWorkspace.getState().patchLayout({ leftWidth: 20, rightWidth: 9000 });
    const layout = useWorkspace.getState().layout;
    expect(layout.leftWidth).toBe(180);
    expect(layout.rightWidth).toBe(480);
  });

  it("round-trips URL state without layout pixels", () => {
    useWorkspace.getState().setTheme("light");
    useWorkspace.getState().pinQuery("BRAF V600E");
    useWorkspace.getState().setSelectedIsoform("ENST1");
    useWorkspace.getState().setEvidenceTab("am");
    useWorkspace.getState().setPocketSource("fpocket");
    useWorkspace.getState().setGuideOpen(true);
    const params = useWorkspace.getState().toUrlParams();
    expect(params.get("page")).toBe("explore");
    expect(params.get("q")).toBe("BRAF V600E");
    expect(params.get("iso")).toBe("ENST1");
    expect(params.get("ev")).toBe("am");
    expect(params.get("pins")).toContain("BRAF");
    expect(params.get("pocket")).toBe("fpocket");
    expect(params.get("guide")).toBe("1");
    expect(params.get("left")).toBeNull();
    expect(params.get("theme")).toBe("light");
    useWorkspace.getState().setTheme("dark");
    useWorkspace.getState().setActiveQuery(null);
    useWorkspace.getState().setSelectedIsoform(null);
    useWorkspace.getState().setGuideOpen(false);
    useWorkspace.getState().setPage("home");
    useWorkspace.getState().applyUrl(params);
    expect(useWorkspace.getState().theme).toBe("light");
    expect(useWorkspace.getState().page).toBe("explore");
    expect(useWorkspace.getState().activeQuery).toBe("BRAF V600E");
    expect(useWorkspace.getState().selectedIsoform).toBe("ENST1");
    expect(useWorkspace.getState().evidenceTab).toBe("am");
    expect(useWorkspace.getState().pocketSource).toBe("fpocket");
    expect(useWorkspace.getState().guideOpen).toBe(true);
  });

  it("maps legacy investigate URLs onto explore", () => {
    useWorkspace.getState().applyUrl(new URLSearchParams("page=investigate&q=EGFR%20T790M"));
    expect(useWorkspace.getState().page).toBe("explore");
    expect(useWorkspace.getState().activeQuery).toBe("EGFR T790M");
  });
});
