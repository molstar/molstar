# Components: the smaller parts every app composes, each fixed once in the package

## Intent

A row cut short shows its whole text; a legend acts on what it lists and says what it answers; a timeline's rows read
whole; a grouped list folds its groups and opens a row in place; every form field has a name; a button carries the
attributes an app gives it; a choice strip works in a narrow column; a part hidden and shown again is not rebuilt.
Each is one pattern in `@molstar/ui`, fixed here once and taken by every view (styles › 10).

## Precedents

- macOS's and Figma's truncated labels: taken, the whole text on hover only while cut.
- Figma's layer legend, Google Maps' layers: taken, an eye per entry, a click to select what an entry lists, a menu per
  entry; not taken, a legend that edits the colours (the app's theme does).
- VS Code's explorer with groups, GitHub's grouped notifications: taken, groups that fold with their counts, a row that
  opens in place.
- WAI-ARIA's form practices: taken, every control named by its visible label.

## Decision

- **C1. Cut text** (`data-tip-overflow`, the tooltip layer's rule): `ViewRow`'s and `TreeRowView`'s label and description, the
  toolbar's words, a selection bar's words and a legend's entries take it; the tip joins a row's label and description
  with " · " (`data-tip-overflow="row"`); it shows only while the text is cut, never over a title the element has.
- **C2. A legend that acts** (`Legend`): an entry gains `id`, and the legend `shown?: ReadonlyState<ReadonlySet<id>>`
  with `toggle?(id)` (an eye per entry: a pressed toggle, "Hide <label>" / "Show <label>"), `selected?: ReadonlyState<id
  | undefined>` with `select?(id)` (the label a button, the selected one in the accent), `menu?(id, anchor)` (a ⋯ per
  entry and its right-click: the app's rows, menus-and-selection M1; `menu(id, anchor, { keyboard, onClose })` returns
  the menu's close, so the legend closes it when its entries change), `header?: Child` (under the title: what the
  legend answers, a choice of question), the glyphs `outline` and `hatched` (a pattern for "not stated"); an entry's
  `id` defaults to its label, ids unique (a duplicate warned). An acting legend (an eye, a select, a menu or a header)
  is between `--msui-legend-min` (180) and `--msui-legend-max` (240) wide, its height bounded by its slot and
  scrolling past it; a plain legend keeps its own size and lets the pointer through but its title. A hidden entry's
  mark and label are in the muted ink. An entry without an eye is a plain key. A legend `_spec` is written.
- **C3. Timeline rows** (`TimelineRow`, `PlaybackBar`): a lane's name whole on hover (C1); the rate select never
  clipped (its list in the popover layer); positions through `format(position)` (the app's, default the number with
  its unit); an **empty state** with no clock (`labels.noClock`, one line in the row's place); `ViewRow`'s `content`
  and `PlaybackBar` within their box (the 4 px overflow fixed, a test reading the boxes).
- **C4. A grouped list** (`GroupedList`, `components/list/`): groups with a head (a label, a count, a fold chevron as
  `Expandable`'s), folding as the tree folds (tree › 3), rows that open in place (`detail(row)`: a body under the row,
  one open at a time by default, `openMany`; a body gets its row as a state and is kept while the row's key stays),
  the selection grammar (menus-and-selection M2), virtualized on `listWindow` taking each row's offset (heads, rows
  and bodies of their own heights; heads sticky while their group scrolls); keys as the tree's
  (↑ ↓ Home End, → opens a head or a row, ← closes). A list `_spec` is written.
- **C5. A tree row's focus within a frame**: profiled; the state writes the focus makes (the pane's focus and raise,
  the tooltip's keyboard show, the tree's `aria-activedescendant` and lit row) batched into one frame write
  (`dom` › 3's frame lane); the budget a row's focus to the frame drawn at most a plain button's plus 4 ms, measured in
  `test:browser` (`tree-focus.browser.ts`).
- **C6. Named fields** (`ParamsForm`): each typed field's control is named by its row's label (`aria-labelledby` the
  label's id; a slider and its text field both); a test asks every control of a form for its accessible name.
- **C7. `Button` passes `data-*`** (`ButtonProps` takes `` [key: `data-${string}`]: MaybeReactive<string | undefined> ``,
  written as attributes, reactive ones followed); the same for `OverlayButton` and `ActionToolbar` items.
- **C8. `Segmented` in a narrow container**: a labelled strip's label goes above it, never beside (a container query on
  the strip's own width: below its names' width the label wraps to its own line); below the width of its segments it
  falls back to a `Select` (`segmentedFits` reads the container, not only the names).
- **C9. jsdom's "Could not parse CSS stylesheet"**: not reproduced in the package's own lane (stage, legend); found
  first in a consumer's jsdom run, then fixed at its cause (a rule jsdom's parser refuses: likely nesting or
  `@container` in a generated module) by the generator writing it so jsdom parses it, or, where the rule must stay,
  by the package's test setup filtering that one message by text. Why first reproduce: filtering an unseen warning
  hides the next one.
- **C10. A kept part** (`Kept({ when, children })`, `dom/`): built the first time `when` holds, then shown and hidden
  (`display: contents` / `none`) and paused while hidden (`activity`), never rebuilt.
- **C11. A cascading eye** (`cascadeShown(rows, shown, keyOf, childrenOf)`, `components/tree/`): a parent row's eye
  shows "hidden" when any descendant is hidden, and a press shows all when any is hidden, else hides all, in one call
  to the app.
- **C12. Small parts**: `Breadcrumb` (menus-and-selection M5); `Meter` (a small horizontal bar with a value and its
  label, `role="meter"`); `Toolbar` holding a caption and a badge as one item; `StepCard`'s `textSize`.
- **C13. A changed view's mark** (`ShellModel.markChanged(ref)`, cleared when the view shows): a dot on its rail button
  and tab while something changed in it out of sight.
- **C14. The specs' own words**: `@molstar/ui`'s specs name one app's panels, presets, services and data in their
  examples (a "Scene" tree, "Snapshots", a structure archive's symmetry, a preset type); each is rewritten with a
  generic example, the rule kept. Why: a shared package's spec reads right for every app (manifest, §app-invariant).

## Defaults

- C1: the tooltip's look, after its group's delay (shell › 3.5).
- C2: no eye, no select, no menu: today's legend; with them, the eye at the entry's end (`rowState`), the selected
  entry bold in the accent, the ⋯ on hover.
- C3: the empty line in the muted text, the row's height.
- C4: groups open, heads 24 px in the label style with the count after a gap, rows 24 px, one row open.
- C8: the label above at narrow widths, the select at the narrowest.
- C12: `Meter` 4 px high, its track the sunken surface, its fill the accent.
- C13: a 6 px accent dot at the button's top right.

**Mock**: none: each is a story of its own component (`Components/Legend/Acting`, `Components/List/Grouped`,
`Components/Segmented/Narrow`, …) on the component itself, the stories being the contract (§stories-are-tests).
**Precedent**: as each item names.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `--msui-legend-min`, `--msui-legend-max` | 180, 240 px | a label and its mark at every width | any px |
| `GroupedList.openMany` | off | one open row keeps the list scannable | on |
| `TimelineRow.format` | number and unit | generic | the app's |

## Rejected alternatives

- **A native `title` for cut text**: shows always, ignores the tooltip group, and is not the package's look.
- **A legend that is a list component**: the legend stays a legend (a key to marks); the grouped list is for items.

## Consequences

- **Amends** styles › 10 (cut text, the list's keys), tree (the eye's cascade, C5), playback › 3 and › 4 (C3), params › 2
  (C6), the legend (a new `_spec`), `Segmented`'s rule (styles › 5, when a strip fits), dom (C10), shell › 3.2 (C13), and
  every spec C14 rewrites.
- **Struct\*'s viewer**: its legends gain nothing until it passes the new props; its `Choice` select under a pane
  switcher may use C8's fallback; its rows take C1 at once.
- **Edge cases**: a legend whose entries change under an open menu closes the menu; a grouped list filtered to nothing
  shows its empty line once; a kept part whose `when` turns false mid-build finishes then hides.
- **Performance**: C5's budget; the grouped list's scroll 0 B warm (`_test/grouped-list.quick.ts`).

## Tensions

- C14 changes text the authors wrote; the rules stay, only their examples change. Asked at the gate.

## Self-check

- Claim: each part is one pattern, generic, fixed once.
- Negated: an app needs a legend entry to do more — `menu` holds any row.
- Inverse: show for hide, close for open, Fewer for More; built.

## In the specs

| Decision | Where |
|---|---|
| C1 cut text | styles › 10. Shared patterns |
| C2 a legend that acts | legend › 1. Entries |
| C3 timeline rows | playback › 3. Views |
| C4 a grouped list | list › 1. The list |
| C5 a tree row's focus | tree › 1. The tree |
| C6 named fields | params › 2. A row's control |
| C7 `Button` passes `data-*` | design-only: an attribute pass-through, said in the props' comment |
| C8 `Segmented` narrow | styles › 5. Alignment |
| C9 jsdom's warning | design-only: a test-setup fix with no behaviour |
| C10 a kept part | dom › 1. Scopes |
| C11 a cascading eye | tree › 2. A row |
| C12 small parts | styles › 10. Shared patterns |
| C13 a changed view's mark | shell › 3.2 The rail |
| C14 the specs' own words | design-only: an edit of examples, no decision |
