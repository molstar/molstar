# Tabs: the specification

`packages/ui/core/src/components/tabs/`: a part's tabs (`TabStrip`), one panel shown, the tabs that do not fit behind a
menu or the strip one select. Code comments cite its sections (`tabs §1`).

| File              | What                                                          |
| ----------------- | ------------------------------------------------------------- |
| `tabs.tsx`        | `TabStrip`, `TabItem`, `DefaultTabLabels` (§1)                |
| `fit.ts`          | `overflowTabs`, `tabsFit`: the overflow's fit, pure (§1)      |
| `tabs.module.css` | its look: tabs a strip high, the selected underlined, the "»" |

## 1. Tabs

- **Tabs and panels** (WAI-ARIA's Tabs pattern): `role="tablist"` (named by `aria-label`), each tab a `role="tab"`
  button, `aria-selected` the selected one; one panel shown, the selected tab's, `role="tabpanel"` labelled by its tab
  (`aria-labelledby`), the tab `aria-controls` it once it is built. Why not `Segmented`: a radio group's semantics (a
  value, not panels) hide the panels' relation.
- **A key** (`data-tab`, the tab's id): what a test or a tour finds a tab by. Why: a label is translated and may repeat.
- **The value is the caller's** (`value: State<string>`): a pick writes it; a write elsewhere selects that tab.
- **Keys**: one Tab stop (`rovingFocus`: the focused tab, else the selected; the focus back in lands on the selected); ←
  → (swapped right to left) move along the strip, wrapping; Home and End jump; Enter or Space selects (manual
  activation: a tab's button press). Why manual: a panel may be heavy to build, and the arrows pass through it.
- **Panels kept** (`Kept`): a panel is built the first time its tab is selected, then only shown and hidden (a draft, a
  scroll, a plot's zoom stay); a tab never selected never builds its panel. A panel hidden with the focus inside gives
  it to the selected tab.
- **Icon only** (`iconOnly`): each tab a square a strip high, its label its accessible name and its tip.
- **Disabled** (`disabled: true | reason`): greyed, reached by the arrows (its reason read in its tip), never selected.
  In the overflow's menu one without a reason says `labels.disabled`: a greyed row says why, never its own name again.
  Why reached: a reason no one can reach says nothing.
- **Hidden** (`hidden`, a value or a state): the tab takes no place and moves no other (the others keep their order and
  their panels); the arrows, the menu and the select skip it. A hidden tab's panel never shows.
- **A selection that names no shown tab not disabled** (the selected tab hidden, a disabled tab's value, a value of no
  tab's): the first shown tab not disabled is selected and written to `value`; with none, the value stays (a hidden
  tab's: no panel shows). A tab hidden with the focus, or with the focus in its panel, gives it to the tab selected in
  its place; a tab the focus left for the page pulls nothing back. Why written: the caller's value says what shows,
  never a tab that is not there or cannot be chosen.
- **Overflow** (`overflow`): `menu` (default): the tabs that do not fit the strip's width go behind a "More tabs" button
  at its end (`labels.more`, an icon with its name in the tip), in their order; the selected tab never goes (its room
  taken first), the run of tabs before it shortened; the strip shows a run from the first tab, then the selected. A pick
  in the menu selects the tab, brought into the strip with the focus; a tab that goes with the focus gives it to the
  selected tab; the arrows skip the tabs that went. The open menu closes on a resize and when a tab hides or shows (its
  rows would be stale), the focus it held back on its button, or on the selected tab when the button went. Its "»"
  points along the strip: mirrored right to left. `select`: below the width of its shown tabs the whole strip is one
  select of them (its module loaded on first need, the tabs until then), named by the strip's name only (none: its value
  alone, never a tab's label that goes stale); the focus follows it there and back. The widths are measured once per
  resize (every tab laid out once, the button too); a pick or a tab shown again fits from them. The fit is a pure
  function (`overflowTabs`, `tabsFit`), tested with fed widths. Why not a scrolled strip: a tab past the edge is found
  by no one.
- **Distinct from the shell's group tabs**: those are bound to views; these are a part's own.

## Configuration

| Item                 | Default     | Why                        | Alternatives       |
| -------------------- | ----------- | -------------------------- | ------------------ |
| activation           | manual      | a panel may be heavy       | automatic          |
| `overflow`           | `menu`      | the tabs keep their order  | `select`           |
| `labels.more`        | "More tabs" | the package's words        | the app's          |
| `--msui-tabs-height` | 28 px       | between a row and a header | a token's override |
