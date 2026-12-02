import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it } from "vitest";
import { App } from "./App";
import { DEFAULT_LAYOUT, useWorkspace } from "./store/workspace";

describe("M0 workspace", () => {
  beforeEach(() => {
    localStorage.clear();
    useWorkspace.setState({
      lang: "zh",
      theme: "dark",
      page: "investigate",
      layout: { ...DEFAULT_LAYOUT },
      query: "",
      paletteOpen: false,
      aboutOpen: false,
      settingsOpen: false,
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

  it("shows four empty views plus coordinate lock", () => {
    render(<App />);
    expect(screen.getByTestId("view-track")).toBeInTheDocument();
    expect(screen.getByTestId("view-protein")).toBeInTheDocument();
    expect(screen.getByTestId("view-mol")).toBeInTheDocument();
    expect(screen.getByTestId("view-chem")).toBeInTheDocument();
    expect(screen.getByTestId("coord-lock")).toBeInTheDocument();
    expect(screen.getByText("仅用于研究与教学，不用于临床决策。")).toBeInTheDocument();
  });

  it("offers the three classic landings on an empty stage", () => {
    render(<App />);
    expect(screen.getByRole("button", { name: "BRAF V600E" })).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "EGFR T790M" })).toBeInTheDocument();
    expect(screen.getByRole("button", { name: "ABL1 T315I" })).toBeInTheDocument();
  });

  it("pins a demo entry without inventing coordinates", () => {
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

  it("keeps investigation views mounted when opening the structure depth", () => {
    // Theater zoom must not unmount track/protein/mol/chem; CSS may compress them.
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "结构" }));
    expect(screen.getByTestId("structure-page")).toBeInTheDocument();
    expect(screen.getByTestId("view-track")).toBeInTheDocument();
    expect(screen.getByTestId("view-protein")).toBeInTheDocument();
    expect(screen.getByTestId("view-mol")).toBeInTheDocument();
    expect(screen.getByTestId("view-chem")).toBeInTheDocument();
  });

  it("writes the reduced-motion setting into the store", () => {
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "设置" }));
    fireEvent.click(screen.getByTestId("settings-reduced-motion"));
    expect(useWorkspace.getState().reducedMotion).toBe(true);
    expect(document.documentElement.dataset.motion).toBe("off");
  });
});
