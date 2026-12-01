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
    const params = useWorkspace.getState().toUrlParams();
    useWorkspace.getState().resetLayout();
    useWorkspace.getState().setTheme("dark");
    useWorkspace.getState().applyUrl(params);
    expect(useWorkspace.getState().theme).toBe("light");
    expect(useWorkspace.getState().layout.leftWidth).toBe(300);
    expect(useWorkspace.getState().layout.bottomCollapsed).toBe(false);
  });
});
