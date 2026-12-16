import { useMemo, useState } from "react";
import { useNavigate } from "react-router-dom";
import { copy } from "../../i18n";
import { reportPath } from "../../lib/parseQuery";
import { useSession } from "../../store/session";

export function CommandPalette() {
  const open = useSession((s) => s.paletteOpen);
  const setOpen = useSession((s) => s.setPaletteOpen);
  const lang = useSession((s) => s.lang);
  const toggleTheme = useSession((s) => s.toggleTheme);
  const setLang = useSession((s) => s.setLang);
  const setGuideOpen = useSession((s) => s.setGuideOpen);
  const reduced = useSession((s) => s.reducedMotion);
  const setReducedMotion = useSession((s) => s.setReducedMotion);
  const t = copy(lang);
  const nav = useNavigate();
  const [q, setQ] = useState("");

  const commands = useMemo(
    () => [
      { id: "home", label: t.brand, run: () => nav("/") },
      { id: "explore", label: t.navStart, run: () => nav("/explore") },
      { id: "models", label: t.navModels, run: () => nav("/models") },
      { id: "process", label: t.navProcess, run: () => nav("/process") },
      { id: "about", label: t.navAbout, run: () => nav("/about") },
      { id: "v600e", label: "BRAF V600E", run: () => nav(reportPath("BRAF V600E")) },
      { id: "t790m", label: "EGFR T790M", run: () => nav(reportPath("EGFR T790M")) },
      { id: "t315i", label: "ABL1 T315I", run: () => nav(reportPath("ABL1 T315I")) },
      { id: "theme", label: `${t.themeDark} / ${t.themeLight}`, run: () => toggleTheme() },
      { id: "lang", label: lang === "zh" ? "EN" : "中", run: () => setLang(lang === "zh" ? "en" : "zh") },
      { id: "guide", label: t.howTo, run: () => setGuideOpen(true) },
      { id: "motion", label: t.reduceMotion, run: () => setReducedMotion(!reduced) },
    ],
    [lang, nav, reduced, setGuideOpen, setLang, setReducedMotion, t, toggleTheme],
  );

  const shown = commands.filter((c) => c.label.toLowerCase().includes(q.trim().toLowerCase()));
  if (!open) return null;
  return (
    <>
      <div className="backdrop" onClick={() => setOpen(false)} />
      <div className="palette" role="dialog" aria-label={t.paletteTitle} data-testid="command-palette">
        <input
          autoFocus
          value={q}
          onChange={(e) => setQ(e.target.value)}
          placeholder={t.paletteTitle}
          onKeyDown={(e) => {
            if (e.key === "Escape") setOpen(false);
            if (e.key === "Enter" && shown[0]) {
              shown[0].run();
              setOpen(false);
            }
          }}
        />
        {shown.length === 0 && <p>{t.paletteEmpty}</p>}
        {shown.map((c) => (
          <button
            key={c.id}
            type="button"
            onClick={() => {
              c.run();
              setOpen(false);
            }}
          >
            {c.label}
          </button>
        ))}
      </div>
    </>
  );
}
