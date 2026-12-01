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
      pinned: [],
      evidenceTab: "clinvar",
      drawerTab: "log",
      demo: null,
      activeQuery: null,
      selectedIsoform: null,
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

  it("opens the scrolling structure entry from the nav", () => {
    render(<App />);
    fireEvent.click(screen.getByRole("button", { name: "结构" }));
    expect(screen.getByTestId("structure-page")).toBeInTheDocument();
    expect(screen.queryByTestId("view-track")).not.toBeInTheDocument();
  });
});
