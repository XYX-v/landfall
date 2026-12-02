import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it } from "vitest";
import { App } from "./App";
import { DEFAULT_LAYOUT, useWorkspace } from "./store/workspace";

describe("W1 website shell", () => {
  beforeEach(() => {
    localStorage.clear();
    window.location.hash = "";
    useWorkspace.setState({
      lang: "zh",
      theme: "dark",
      page: "home",
      layout: { ...DEFAULT_LAYOUT },
      query: "",
      paletteOpen: false,
      aboutOpen: false,
      settingsOpen: false,
      guideOpen: false,
      sheetOpen: false,
      exploreStep: 1,
      pinned: [],
      candidates: [],
      evidenceTab: "clinvar",
      drawerTab: "log",
      demo: null,
      activeQuery: null,
      selectedIsoform: null,
      reducedMotion: false,
      timeline: [],
      focusPos: null,
      poseNote: null,
    });
  });

  afterEach(() => {
    cleanup();
  });

  it("opens on the home page with a value proposition and three examples", () => {
    render(<App />);
    expect(screen.getByTestId("home-page")).toBeInTheDocument();
    expect(screen.getByRole("heading", { name: /输入一条突变/ })).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "BRAF V600E" })).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "EGFR T790M" })).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "ABL1 T315I" })).toBeInTheDocument();
    expect(screen.queryByTestId("view-track")).not.toBeInTheDocument();
    expect(screen.getByText("仅用于研究与教学，不用于临床决策。")).toBeInTheDocument();
  });

  it("keeps the visitor on home when an example is clicked, then explore mounts five views", () => {
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "EGFR T790M" }));
    expect(screen.getByTestId("home-page")).toBeInTheDocument();
    fireEvent.click(screen.getByTestId("start-explore"));
    expect(screen.getByTestId("explore-page")).toBeInTheDocument();
    expect(screen.getByTestId("view-track")).toBeInTheDocument();
    expect(screen.getByTestId("view-protein")).toBeInTheDocument();
    expect(screen.getByTestId("view-mol")).toBeInTheDocument();
    expect(screen.getByTestId("view-chem")).toBeInTheDocument();
    expect(screen.getByTestId("right-evidence")).toBeInTheDocument();
    expect(screen.getByTestId("coord-lock")).toBeInTheDocument();
  });

  it("mounts the five linked views together on an empty explore page", () => {
    useWorkspace.getState().setPage("explore");
    render(<App />);
    expect(screen.getByTestId("view-track")).toBeInTheDocument();
    expect(screen.getByTestId("view-protein")).toBeInTheDocument();
    expect(screen.getByTestId("view-mol")).toBeInTheDocument();
    expect(screen.getByTestId("view-chem")).toBeInTheDocument();
    expect(screen.getByTestId("right-evidence")).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "BRAF V600E" })).toBeInTheDocument();
  });

  it("pins a demo entry without inventing coordinates", () => {
    useWorkspace.getState().setPage("explore");
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "BRAF V600E" }));
    expect(screen.getAllByText("BRAF V600E").length).toBeGreaterThan(1);
    expect(screen.getAllByText("等待解析管线").length).toBeGreaterThan(0);
    expect(screen.getAllByText("未锁定").length).toBe(4);
  });

  it("toggles theme onto the document", () => {
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "浅色" }));
    expect(document.documentElement.dataset.theme).toBe("light");
  });

  it("opens the command palette with Ctrl+K", () => {
    render(<App />);
    fireEvent.keyDown(window, { key: "k", ctrlKey: true });
    expect(screen.getByRole("dialog", { name: "命令" })).toBeInTheDocument();
  });

  it("restores page, query, isoform, evidence, pins, pocket, guide, lang and theme from the URL", () => {
    const params = new URLSearchParams(
      "page=explore&q=BRAF%20V600E&iso=ENST1&ev=am&pins=BRAF%20V600E&pocket=fpocket&guide=1&lang=en&theme=light",
    );
    useWorkspace.getState().applyUrl(params);
    render(<App />);
    expect(useWorkspace.getState().page).toBe("explore");
    expect(useWorkspace.getState().activeQuery).toBe("BRAF V600E");
    expect(useWorkspace.getState().selectedIsoform).toBe("ENST1");
    expect(useWorkspace.getState().evidenceTab).toBe("am");
    expect(useWorkspace.getState().pocketSource).toBe("fpocket");
    expect(useWorkspace.getState().guideOpen).toBe(true);
    expect(useWorkspace.getState().lang).toBe("en");
    expect(useWorkspace.getState().theme).toBe("light");
    const out = useWorkspace.getState().toUrlParams();
    expect(out.get("page")).toBe("explore");
    expect(out.get("q")).toBe("BRAF V600E");
    expect(out.get("iso")).toBe("ENST1");
    expect(out.get("ev")).toBe("am");
    expect(out.get("pocket")).toBe("fpocket");
    expect(out.get("guide")).toBe("1");
    expect(out.get("left")).toBeNull();
    expect(out.get("right")).toBeNull();
    expect(out.get("bottom")).toBeNull();
    expect(screen.getByTestId("onboarding")).toBeInTheDocument();
  });

  it("opens models, process and about as structured placeholders without invented numbers", () => {
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "模型与评估" }));
    expect(screen.getByTestId("models-page")).toHaveTextContent("W2 将填充");
    expect(screen.getByTestId("models-page")).not.toHaveTextContent("0.812");
    fireEvent.click(screen.getByRole("button", { name: "研究过程" }));
    expect(screen.getByTestId("process-page")).toHaveTextContent("W2 将填充");
    fireEvent.click(screen.getByRole("button", { name: "数据与关于" }));
    expect(screen.getByTestId("about-page")).toHaveTextContent("W2 将填充");
  });

  it("writes the reduced-motion setting into the store", () => {
    render(<App />);
    fireEvent.keyDown(window, { key: "k", ctrlKey: true });
    fireEvent.click(screen.getByRole("button", { name: "设置" }));
    fireEvent.click(screen.getByTestId("settings-reduced-motion"));
    expect(useWorkspace.getState().reducedMotion).toBe(true);
    expect(document.documentElement.dataset.motion).toBe("off");
  });
});
