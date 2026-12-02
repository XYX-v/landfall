import { beforeEach, describe, expect, it } from "vitest";
import { DEFAULT_LAYOUT, useWorkspace } from "./workspace";

describe("workspace layout", () => {
  beforeEach(() => {
    localStorage.clear();
    useWorkspace.setState({ layout: { ...DEFAULT_LAYOUT }, pinned: [] });
  });

  it("clamps panel sizes", () => {
    useWorkspace.getState().patchLayout({ leftWidth: 20, rightWidth: 9000 });
    const layout = useWorkspace.getState().layout;
    expect(layout.leftWidth).toBe(180);
    expect(layout.rightWidth).toBe(480);
  });

  it("round-trips URL state", () => {
    useWorkspace.getState().patchLayout({ leftWidth: 300, bottomCollapsed: false });
    useWorkspace.getState().setTheme("light");
    useWorkspace.getState().pinQuery("BRAF V600E");
    useWorkspace.getState().setSelectedIsoform("ENST1");
    useWorkspace.getState().setEvidenceTab("am");
    useWorkspace.getState().setDrawerTab("export");
    const params = useWorkspace.getState().toUrlParams();
    expect(params.get("q")).toBe("BRAF V600E");
    expect(params.get("iso")).toBe("ENST1");
    expect(params.get("ev")).toBe("am");
    expect(params.get("drawer")).toBe("export");
    expect(params.get("pins")).toContain("BRAF");
    useWorkspace.getState().resetLayout();
    useWorkspace.getState().setTheme("dark");
    useWorkspace.getState().setActiveQuery(null);
    useWorkspace.getState().setSelectedIsoform(null);
    useWorkspace.getState().applyUrl(params);
    expect(useWorkspace.getState().theme).toBe("light");
    expect(useWorkspace.getState().layout.leftWidth).toBe(300);
    expect(useWorkspace.getState().layout.bottomCollapsed).toBe(false);
    expect(useWorkspace.getState().activeQuery).toBe("BRAF V600E");
    expect(useWorkspace.getState().selectedIsoform).toBe("ENST1");
    expect(useWorkspace.getState().evidenceTab).toBe("am");
    expect(useWorkspace.getState().drawerTab).toBe("export");
  });
});
