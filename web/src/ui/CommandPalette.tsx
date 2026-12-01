import { useMemo, useState } from "react";
import { copy } from "../i18n";
import { useWorkspace } from "../store/workspace";

export function CommandPalette() {
  const open = useWorkspace((s) => s.paletteOpen);
  const setOpen = useWorkspace((s) => s.setPaletteOpen);
  const t = copy[useWorkspace((s) => s.lang)];
  const toggleTheme = useWorkspace((s) => s.toggleTheme);
  const setLang = useWorkspace((s) => s.setLang);
  const lang = useWorkspace((s) => s.lang);
  const resetLayout = useWorkspace((s) => s.resetLayout);
  const setPage = useWorkspace((s) => s.setPage);
  const patchLayout = useWorkspace((s) => s.patchLayout);
  const layout = useWorkspace((s) => s.layout);
  const [q, setQ] = useState("");

  const commands = useMemo(
    () => [
      { id: "go-bench", label: t.navInvestigate, run: () => setPage("investigate") },
      { id: "go-struct", label: t.navStructure, run: () => setPage("structure") },
      { id: "go-chem", label: t.navChemistry, run: () => setPage("chemistry") },
      { id: "go-models", label: t.navModels, run: () => setPage("models") },
      { id: "go-about", label: t.navAbout, run: () => setPage("about") },
      { id: "theme", label: `${t.themeDark} / ${t.themeLight}`, run: toggleTheme },
      { id: "lang", label: lang === "zh" ? "English" : "中文", run: () => setLang(lang === "zh" ? "en" : "zh") },
      { id: "left", label: t.outline, run: () => patchLayout({ leftCollapsed: !layout.leftCollapsed }) },
      { id: "right", label: t.evidence, run: () => patchLayout({ rightCollapsed: !layout.rightCollapsed }) },
      { id: "bottom", label: t.log, run: () => patchLayout({ bottomCollapsed: !layout.bottomCollapsed }) },
      { id: "reset", label: t.resetLayout, run: resetLayout },
    ],
    [lang, layout, patchLayout, resetLayout, setLang, setPage, t, toggleTheme],
  );

  const filtered = commands.filter((c) => c.label.toLowerCase().includes(q.toLowerCase()));
  if (!open) return null;

  return (
    <div className="scrim" onClick={() => setOpen(false)} role="presentation">
      <div
        className="palette"
        role="dialog"
        aria-label={t.paletteTitle}
        onClick={(e) => e.stopPropagation()}
      >
        <input
          autoFocus
          value={q}
          onChange={(e) => setQ(e.target.value)}
          placeholder={t.paletteTitle}
        />
        <ul>
          {filtered.length === 0 && <li className="empty">{t.paletteEmpty}</li>}
          {filtered.map((c, i) => (
            <li key={c.id}>
              <button
                type="button"
                data-active={i === 0}
                onClick={() => {
                  c.run();
                  setOpen(false);
                  setQ("");
                }}
              >
                {c.label}
              </button>
            </li>
          ))}
        </ul>
      </div>
    </div>
  );
}
