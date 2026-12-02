import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import userEvent from "@testing-library/user-event";
import { MemoryRouter } from "react-router-dom";
import { beforeEach, describe, expect, it } from "vitest";
import { AppShell } from "../../App";
import { useSession } from "../../store/session";
import { fixture } from "../../test/fixture";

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

describe("report linkage", () => {
  it("clicking the protein ruler updates 3D focus and evidence", () => {
    mount("/m/BRAF/V600E");
    const svg = screen.getByTestId("protein-ruler");
    svg.getBoundingClientRect = () =>
      ({ left: 0, width: 1000, top: 0, height: 96, right: 1000, bottom: 96, x: 0, y: 0, toJSON() {} }) as DOMRect;
    fireEvent.click(svg, { clientX: 900, clientY: 10 });
    const focus = screen.getByTestId("mol-focus").textContent ?? "";
    const pos = screen.getByTestId("right-evidence").getAttribute("data-pos");
    expect(pos).toBeTruthy();
    expect(focus).toContain(pos);
    expect(screen.getByTestId("view-mol")).toHaveAttribute("data-residue", pos);
  });

  it("switching isoform updates summary and track", async () => {
    const user = userEvent.setup();
    mount("/m/BRAF/V600E");
    expect(screen.getByTestId("view-track")).toHaveAttribute("data-transcript", "ENST00000646891");
    await user.click(screen.getByTestId("isoform-ENST00000496384"));
    expect(screen.getByTestId("isoform-ENST00000496384")).toHaveAttribute("aria-pressed", "true");
    expect(screen.getByTestId("view-track")).toHaveAttribute("data-transcript", "ENST00000496384");
    expect(screen.getByTestId("human-summary").textContent).toMatch(/BRAF/);
    expect(screen.getByTestId("coord-lock")).toBeInTheDocument();
  });
});
