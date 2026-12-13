# Gate 1: the legend's and the grouped list's API, read against C2 and C4; what ROWS changed in Struct\*

ROWS (`e5a006d00`), LEGEND (`2de3f2137`) and LIST (`81ec06801`) are merged on `ui/scaffold`, each reviewed by a second
agent before its merge; every confirmed finding and every plausible one found real was fixed with a test (ROWS 6,
LEGEND 6, LIST 9 and a reuse). Read the API below against `design/components.md` C2 and C4; each question has a
recommendation.

## What was built

| Design | API | Where |
|---|---|---|
| C2 | `LegendItem.id?` (default the label; ids unique, a duplicate warned); `LegendProps`: `shown?` and `toggle?(id)`, `selected?` and `select?(id)`, `menu?(id, anchor, { keyboard, onClose }) → close`, `header?`; glyphs `outline`, `hatched`; an acting legend bounded by `--msui-legend-min` (180), `--msui-legend-max` (240), `--msui-legend-max-height` | `components/legend/` |
| C4 | `GroupedList`: groups (a head, a count, a fold), rows, `detail(row: ReadonlyState<R>)` opening a body in place, `openMany`, the selection over the app's port, sticky heads, the tree's keys, `aria-posinset`/`setsize`/`level` | `components/list/` |
| C4 (reuse) | `listWindow` takes `offsets` (a row's top each, then the total) for rows of different heights, `update()`, `scrollToIndex(i, inset)`; its fixed-height callers unchanged | `components/virtual-list/list-window.ts` |
| C1, C7, C12 | cut text whole on hover only while cut (rows, a toolbar's captions, a selection bar's words; never over a native title, never twice); `data-*` on `Button`, `OverlayButton`, `ActionToolbar`; `Meter`; a toolbar badge on its icon; `StepCard`'s `textSize` | `components/tooltip/`, `toolbar/`, `button/`, `meter/`, `status/` |

Played before this sheet: Storybook › Components/Legend/Acting (hover shows ⋯ and the eye; Tab, ↓, Space toggle) and
Components/List/Grouped (a body opened in place, a Shift range as one block, a head sticky on scroll); Struct\*'s viewer
with its legends shown (a plain legend fits its content, 63 px, and lets the pointer through to the canvas but its
title). Two small items placed in FIXES: an opened row's chevron stays pointing to the side; the legend's story has no
tooltip layer, so a cut entry cannot show whole there.

## Questions

1. **What the lanes added beyond the design**: the legend's `menu` gets `{ keyboard, onClose }` and returns the menu's
   close (the legend closes a menu when its entries change, and knows when it closed on its own); an entry's `id`
   defaults to its label (existing callers compile), a duplicate warned once; `listWindow` takes `offsets`,
   `update()` and an `inset` (the grouped list's window on the one the package has, not a copy); a body is passed its
   row as a state, so it is kept while its row's key stays. **Recommended**: keep all; C2 and C4 gain them.
2. **A plain legend and the width bounds**: the design says a legend's width is 180–240 px, and that a legend with no
   eye, select or menu is today's legend. As merged, only an acting legend (or one with a header) is bounded; a plain
   one is as before. Bounding plain legends too would make Struct\*'s corner legends at least 180 px wide even folded
   (today 63 px for "Chain Id"), cap its theme help's legend and the params help's colour ramp at 240 px, and leave the
   params help's table unchanged. **Recommended**: only acting legends bounded (as merged); C2 says so.
3. **A hidden entry's look**: an entry hidden by its eye looks as a shown one, but for its pressed eye. **Recommended**:
   a hidden entry's mark and label in the muted ink (as a hidden layer reads in Figma), a FIXES item.
4. **Struct\*'s failed-cell button** ("Pick the next failed cell", its state tree): Struct\* has always passed
   `data-state-tree-failed`, and its own rule colours it danger; `Button` used to drop the attribute, so it drew muted.
   Now `Button` passes `data-*` (C7) and it draws red. **Recommended**: keep it red (what Struct\*'s rule meant); a
   line in Struct\*'s spec. Else Struct\* drops the attribute and the rule.
5. **Struct\*'s hosts prompt** ("Allow once: a.org, b.org, …", the hosts a session would reach): its caption was drawn
   whole at any length; now it fades past 240 px, whole only on hover, which a touch screen never shows. The list is
   what the person allows. **Recommended**: the prompt's caption stays whole (Struct\* marks it not to be cut, or the
   caption wraps in its prompt); the 240 px cut for every other caption.
6. **A real-layout test tier**: jsdom has no layout, so cut text, sticky heads and the legend's bounds are proved on
   stubbed boxes and played by hand. TREE builds `tree-focus.browser.ts` (`test:browser`, by hand, never in CI).
   **Recommended**: TREE's browser tier also carries one case each for cut text and a sticky head, at the gate only.

## Answered

Agreed 2026-12-06 as recommended (the authors: "Yes, as recommended"): C2 and C4 amended in the design (questions
1–3); FIXES carries a hidden entry's muted ink, Struct\*'s failed-cell button's spec line and its hosts prompt's caption
kept whole; TREE's browser tier carries a cut-text and a sticky-head case.
