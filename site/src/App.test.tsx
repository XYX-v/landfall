import { cleanup, render, screen, within } from "@testing-library/react";
import userEvent from "@testing-library/user-event";
import { MemoryRouter } from "react-router-dom";
import { beforeEach, describe, expect, it } from "vitest";
import { AppShell } from "./App";
import { findQuery } from "./lib/select";
import { useSession } from "./store/session";
import { fixture } from "./test/fixture";

function mount(path: string) {
  return render(
    <MemoryRouter initialEntries={[path]}>
      <AppShell initialDemo={fixture} />
    </MemoryRouter>,
  );
}

beforeEach(() => {
  cleanup();
  localStorage.clear();
  useSession.setState({
    lang: "zh",
    theme: "dark",
    reducedMotion: true,
    paletteOpen: false,
    guideOpen: false,
    sheetOpen: false,
    demo: fixture,
    demoStatus: "ready",
    pinned: [],
  });
});

describe("routes", () => {
  it("renders magazine home", () => {
    mount("/");
    expect(screen.getByTestId("page-home")).toBeInTheDocument();
    expect(screen.getByTestId("home-mast")).toBeInTheDocument();
    expect(screen.getByTestId("home-hero")).toBeInTheDocument();
    expect(screen.getByTestId("home-steps")).toBeInTheDocument();
    expect(screen.getByTestId("home-metrics")).toBeInTheDocument();
    expect(screen.getByTestId("home-trust")).toBeInTheDocument();
  });

  it("renders explore, models, process, about, 404", () => {
    mount("/explore");
    expect(screen.getByTestId("page-explore")).toBeInTheDocument();
    cleanup();
    mount("/models");
    expect(screen.getByTestId("page-models")).toBeInTheDocument();
    cleanup();
    mount("/process");
    expect(screen.getByTestId("page-process")).toBeInTheDocument();
    cleanup();
    mount("/about");
    expect(screen.getByTestId("page-about")).toBeInTheDocument();
    cleanup();
    mount("/no-such-page");
    expect(screen.getByTestId("page-404")).toBeInTheDocument();
  });
});

describe("examples resolved", () => {
  it("marks BRAF V600E, EGFR T790M, ABL1 T315I resolved", () => {
    for (const q of ["BRAF V600E", "EGFR T790M", "ABL1 T315I"]) {
      expect(findQuery(fixture.queries, q)?.status).toBe("resolved");
    }
    mount("/explore");
    expect(screen.getByTestId("specimen-BRAF-V600E")).toHaveAttribute("data-status", "resolved");
    expect(screen.getByTestId("specimen-EGFR-T790M")).toHaveAttribute("data-status", "resolved");
    expect(screen.getByTestId("specimen-ABL1-T315I")).toHaveAttribute("data-status", "resolved");
  });
});

describe("URL restore", () => {
  it("restores isoform, evidence tab and pocket from search", () => {
    mount("/m/BRAF/V600E?iso=ENST00000496384&ev=gnomad&pocket=p2rank&pos=610");
    expect(screen.getByTestId("page-report")).toBeInTheDocument();
    expect(screen.getByTestId("isoform-ENST00000496384")).toHaveAttribute("aria-pressed", "true");
    expect(screen.getByTestId("right-evidence")).toHaveAttribute("data-ev", "gnomad");
    expect(screen.getByTestId("pocket-p2rank")).toHaveAttribute("aria-pressed", "true");
    expect(screen.getByTestId("mol-focus")).toHaveTextContent("610");
    expect(screen.getByTestId("right-evidence")).toHaveAttribute("data-pos", "610");
  });
});

describe("omnibox UI", () => {
  it("shows candidates for ambiguous G12", async () => {
    const user = userEvent.setup();
    mount("/explore");
    await user.type(screen.getByTestId("omnibox"), "G12");
    expect(screen.getByTestId("omnibox-candidates")).toBeInTheDocument();
    expect(within(screen.getByTestId("omnibox-candidates")).getByText("KRAS G12C")).toBeInTheDocument();
  });
});

describe("home example switch", () => {
  it("switches the hero protein before navigation", async () => {
    const user = userEvent.setup();
    mount("/");
    await user.click(screen.getByTestId("example-EGFR-T790M"));
    expect(screen.getByTestId("protein-hero")).toHaveAttribute("data-gene", "EGFR");
    expect(screen.getByTestId("protein-hero")).toHaveAttribute("data-residue", "790");
  });
});

describe("command palette", () => {
  it("opens with ctrl/cmd k", async () => {
    const user = userEvent.setup();
    mount("/");
    await user.keyboard("{Control>}k{/Control}");
    expect(screen.getByTestId("command-palette")).toBeInTheDocument();
  });
});
