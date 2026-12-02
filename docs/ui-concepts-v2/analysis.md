# Landfall UI v2 — skills, sites, rules

Measured 2026-12-03. Star counts via `gh repo view` JSON `stargazerCount`. Screenshots 1440×900 in `refs/`. Rules are methods, not copied assets.

## Skills used (highest applicable, verified)

| Skill | Repo | Stars | License | URL |
|-------|------|------:|---------|-----|
| frontend-design | anthropics/skills | 203575 | Apache-2.0 (`skills/frontend-design/LICENSE.txt`) | https://github.com/anthropics/skills |
| UI/UX Pro Max | nextlevelbuilder/ui-ux-pro-max-skill | 157480 | MIT | https://github.com/nextlevelbuilder/ui-ux-pro-max-skill |
| awesome-design-md | VoltAgent/awesome-design-md | 131117 | MIT | https://github.com/VoltAgent/awesome-design-md |
| shadcn/ui | shadcn-ui/ui | 129783 | MIT | https://github.com/shadcn-ui/ui |
| impeccable | pbakaus/impeccable | 120835 | Apache-2.0 | https://github.com/pbakaus/impeccable |

Also checked, not in the top five for this brief: tailwindcss 99092 MIT; magicui 23821 MIT; ComposioHQ/awesome-claude-skills 80857; aceternity/ui **not found** (no official high-star skill repo).

### Executable checklist (from those sources)

**Type** (impeccable typeset + frontend-design + Pro Max §6): roles display / title / body / data / caption. Body ≥16px (P2 dense 15px with 1.5 lh). Display lh 1.05–1.12, tracking −0.03 to −0.045em. Body 45–75ch, lh 1.5–1.55. `text-wrap: balance` on headings. Tabular/mono for residues and metrics. Dark: slightly more tracking and weight.

**Spacing** (impeccable layout + Pro Max §5): 4-unit scale 4/8/12/16/24/32/48/72/96. Tight inside a group, generous between groups. Content width ~1120px. Sticky chrome reserves height.

**Color** (impeccable colorize + Stripe/Linear DESIGN.md): 4–6 primitives, then semantic roles (canvas, ink, ink-muted, line, accent, pin, danger). One accent owns action/selection. Dark is a composed surface ladder, not an invert. WCAG AA 4.5:1 body, 3:1 UI. Color never the only code.

**Layout beyond cards** (frontend-design + Linear/Vercel/gnomAD): hero is the job (search or command), not a 3-card row. Lists, spec tables, protein tracks, app shells. Numbered markers only for real sequences.

**Motion** (impeccable animate + Pro Max §7): one authored moment. 150–300ms state, 300–500ms overlay. Exit faster. Transform/opacity. Hover must not move the hit target. `prefers-reduced-motion` keeps meaning, drops travel.

**Data viz** (Pro Max charts + Nextstrain/Observable): the figure *is* the content. Label axes/residues in text. Missing values stay “—”, hashed/empty track, not fake bars.

**A11y** (Pro Max §1–2 + shadcn/Radix): visible focus 2px, skip link, sequential headings, 24–44px targets, keyboard for palette, `aria-pressed`/`aria-current`, lang attribute.

**Anti-template** (frontend-design): no cream+terracotta, no acid-green-on-black, no identical rounded cards + grey shadow, no ALL-CAPS eyebrows, no “Word — fragment” labels, no → on every CTA, no per-section fade-up.

## Site notes (1440×900)

| Site | File | Opened | What the first screen actually does |
|------|------|--------|-------------------------------------|
| AlphaFold DB | alphafold.png | yes | Navy bar, full-bleed structure photo, **search + example chips** as the job, then two browse tiles. Cookie banner. |
| gnomAD | gnomad.png | yes | White, logo, **search is the page**, “Or” list of tasks, concrete example queries (gene/transcript/variant). |
| cBioPortal | cbioportal.png | yes | Tool IA: study index, left filters, sticky Query/Explore. Dense, dated chrome — borrow IA, not look. |
| Mutation Mapper | mutation-mapper.png | **blocked** | Cloudflare 403 “Just a moment…”. |
| ProteinPaint | proteinpaint.png | yes | Search + genome build, left track catalog, right app launch. Grey tool UI. |
| Nextstrain | nextstrain.png | yes | Quiet type, 2×3 text grid, **featured analyses are real plots**. |
| Our World in Data | owid.png | yes | Navy map hero, search, topic chips, editorial cards; yellow cookie bar. |
| Observable | observable.png | yes | Dark editorial hero, then **live chart documents** sliding up. |
| Linear | linear.png | yes | Near-black, huge tight headline, **product UI as the hero image**. Hairlines, one white Sign up. |
| Stripe | stripe.png | yes | White + thin display type, mesh only in one region, dual CTA. Craft, not science. |
| Vercel | vercel.png | yes | Vast white, one black triangle, two buttons, logo row. Hierarchy by emptiness. |
| Apple.com | apple.png | yes | Memorial photography page (Buffett). Type 56px / 17px, chrome recedes. |
| Apple MacBook Pro | apple-macbook.png | yes | Black canvas, product tiles, one Action Blue pill. |
| Raycast | raycast.png | yes | Black, floating pill nav, centered slogan, **one white CTA**. Product *is* command. |

## 10 rules → this product

1. **The first screen is the mutation, not a pitch deck.** AlphaFold/gnomAD/Raycast. P1: field + protein pin. P2: command list. Examples BRAF V600E / EGFR T790M / ABL1 T315I.
2. **One signature interaction.** P1 pin slides on the isoform ruler; P2 Ctrl/⌘K palette. Nothing else choreographs.
3. **Report is a document with a rail**, like a variant page, not a dashboard of six cards. Sticky identity, six named sections.
4. **Spec table / definition list instead of feature cards.** Linear/Vercel emptiness + gnomAD lists. How-to is a real 1–2–3 sequence (numbering allowed).
5. **Hairline + one elevation.** Composer/command gets the only shadow. Scientific pages that look like 2012 tools (cBioPortal, ProteinPaint) are the anti-goal.
6. **Type: serif display only on P1 (literature); Inter + mono on P2 (instrument).** Scale display ~2.1–3.5rem / title 1.375 / body 15–16 / caption 12–13 / mono 12–14.
7. **Palette from the subject.** P1 paper + navy ink + teal (lab glass, not Stripe indigo). P2 #07080a ladder + one instrument blue. Pin orange is the residue, not a brand rainbow.
8. **Charts are honest.** Frozen L1/L2/L3 test numbers only. Variant-level outputs, AF, IC50, pLDDT stay “—”. Empty bar is hashed, not filled.
9. **Dark and light are both designed.** P1 default light (AlphaFold/Stripe paper). P2 default dark (Linear/Raycast). Toggle + `prefers-color-scheme` seed + `prefers-reduced-motion`.
10. **New-user copy names the action.** “打开报告” / “打开一条突变。” Errors and empties stay directional. Non-clinical in the footer, not a metaphor.

P1 follows AlphaFold search-first + Stripe paper craft. P2 follows Linear shell + Raycast command as the product.
