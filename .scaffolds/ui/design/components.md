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
- **C15. Tabs** (`TabStrip`, `components/tabs/`): `tabs` (`{ id; label; icon?; hidden?: MaybeReactive<boolean>;
  disabled?: boolean | string }`), `value: State<string>` (the caller's), `iconOnly?` (each tab at its own width, its
  label in the tip), `overflow?: 'menu' | 'select'` (default `menu`: the tabs that do not fit behind "More tabs", their
  order kept, the selected never in it; `select`: the whole strip one select below the width of its tabs),
  `panel(id): Child` (one panel shown, `role="tabpanel"` labelled by its tab; panels of tabs seen before kept as
  `Kept`). One tab stop (`rovingFocus`); arrows, Home and End move; Enter or Space selects (manual activation). A
  hidden tab takes no place and moves no other. Distinct from the shell's group tabs (bound to views). Why not
  `Segmented`: a radio group's semantics (a value, not panels) hide the panels' relation (WAI-ARIA's Tabs pattern).
- **C16. A bounded table** (`Table`, `components/table/`): `rows: ReadonlyState<readonly R[]>`, `rowKey`, `columns`
  (`{ id; label; width?; minWidth?; align?; cell(row): Child; sort?: (a, b) => number }`), `sort?: State<{ id; dir:
  'asc' | 'desc' } | undefined>` (the caller's: the table sorts by a column's `sort`, else the caller sorts and the
  header shows it), `widths?: State<Record<id, number>>` (kept by the caller), `total?: ReadonlyState<number>` (rows the
  source holds: when more than `rows`, the header says "First N of M" by C21), `selection?` (the selection grammar,
  menus-and-selection M2), `menu?(row, anchor)`. Virtualised on `listWindow` (one row height); the header pinned;
  `role="grid"` with `aria-rowcount` the total; ↑ ↓ Home End PageUp PageDown move the row, ← → the cell. A header's
  press cycles the sort (ascending, descending, none); a drag on its edge sets a width (the keyboard: the header's
  menu Wider, Narrower, Fit). Why: a bounded window on a query's rows says when it shows the first of them (capped
  results' "first 1,000 of 24,512"); not on `GroupedList`, which moves by rows, a grid by cells. Empty, the caller's
  `empty` line is the grid's one row (a cell across the columns), ↓ from the header reaching it.
- **C17. A zoomable drawing** (`ZoomView`, `components/zoom/`; its math `zoomModel`, DOM-free): holds an SVG drawing in a
  box and owns its view box: a drag on the ground pans; the wheel and a two-finger pinch zoom about the pointer within
  `range` (default 0.1 to 8 times the fit); `fit(bounds)` frames the content's bounds at open, when `bounds` (a state)
  changes, on its Fit control and on a double-click on the ground; a press that moves under 4 px stays a click; an element with `data-msui-grab` keeps
  its own drag. The transform (its translation and scale) is a state the drawing reads, so a drawing redrawn every frame (a
  live simulation) draws under it without a view box write per frame; labels drawn at a fixed size where they fit; the
  range the caller's; the controls
  (zoom out, zoom in, Fit) in its lower right corner; keys + − 0 when focused. Why: every graph or map in a pane
  writes pan and zoom again (a map's, d3-zoom's).
- **C18. A timed row for several clocks** (`TimelineRow`): `marks?` (`{ at; label; glyph? }`, a state) drawn on the
  scrubber's track, each a button that seeks to its time with its words in the tip; `lanes?` under the row aligned with
  the scrubber's edges, each a row of spans (bars) and instants (ticks), grouped as a tree whose folded group is one
  lane of its children's marks with a count, names where they fit and the rest in the tip, one playhead across every
  lane; `format` may be a state (the readout follows it: the clock it shows); `columns?: 'own' | 'host'` (`host`: the
  row's parts laid on the host's grid columns, so lanes under it share the track's edges; a row one line of that grid,
  its play at the controls column's centre so every row's play is on one line); `lanesShown?` (a state, default shown)
  and a button after the speed that shows and hides the lanes (`aria-expanded`). Why the row's and not a second
  component: the lanes share the row's scrubber (a video editor's timeline).
- **C19. Rows moved between rows of a tree** (`Tree`'s `move?`: `{ can(rows, target, where: 'before' | 'after' |
  'into'): string | undefined; move(rows, target, where): void }`): a row (or the selection) dragged over another
  shows the drop mark (a line before or after, a box into), or the refusal's reason in the tooltip layer at the pointer
  with the mark struck; a folded row hovered for 600 ms opens; the edges scroll; the target is read from the row under
  the pointer each frame, never cached. The drop is one call to `move`. The keyboard: the row's menu has Move to… (the
  rows `can` accepts, `where` by its submenu; built when it opens: a menu item's `items` may be a function, called
  then), and Alt+↑ / Alt+↓ before and after a sibling; a keyboard move is said ("Moved Page 2 after Page 3",
  `labels.moved`), the focus on the moved row. Built on `reorderRows`'s
  marks, for nested and virtualised rows (a file explorer's).
- **C20. A toggle column painted by a drag** (`paintToggles(container, { cell; valueOf(key); set(keys, on); labels })`,
  `components/tree/`): a press on a toggle cell and a drag along the column sets every row crossed to the pressed row's
  new value, drawn as it goes, `set` called once at the release (one step); Escape during the drag puts them back; a
  press without a move is a press. The tree's and the legend's eyes take it, and a plain list of `ViewRow`s with eyes (layer eyes in drawing
  apps).
- **C28. A tree filtered** (`filterTree(roots, kidsOf, match)`, beside `flattenTree`): a match is kept with its
  ancestors (and, by an option, all under it); every kept parent says its kept and total counts, so a group reads
  "3 of 12". Why: a filtered tree keeps its places, and a group says how many it still holds.
- **C21. Counts in words** (`formatCount(n, options?)`, `@molstar/core`'s `util`): `{ style?: 'exact' | 'short'; of?:
  number; estimate?: boolean; locale?: string }`: exact with the locale's separators ("24,512"); short by
  `Intl.NumberFormat`'s compact notation ("24.5K"); `of` gives "1,000 of 24,512"; `estimate` prefixes "≈". `en-US` by
  default (the package's words are English); an app passes its own. The table's header, the legend's counts and the
  status line's counts take it. Why in core: packages below the UI format counts too.
- **C22. A tree row that can open and holds nothing** (`TreeRowView.expandable` answering `'empty'`): the chevron's slot
  kept and dimmed, so the label stays on its siblings' column; it opens and closes as any group (`aria-expanded`, Right
  and Left, `onToggle`) and holds nothing open, so a reader hears a group.
- **C23. Small parts**: `Meter`'s `mark?` (a tick on the track, its words in the tip and in `aria-valuetext`) and a value
  past `max` drawn past it (`data-over`, a notch; the same under `min`); `LegendItem.count?` (a muted figure on the
  entry's trailing column, C21's short form, the exact in the tip); `SwitchRow`'s `onChange` typed `(on: boolean) =>
  void`; a `clock` glyph in the icon set; `MeterList`, meters one under another on shared label, track and value
  columns (each a subgrid), so their tracks start and end on one line.
- **C24. A history step for a change already made** (`HistoryModel.record(label, origin, checkpoint, options?)`): a step
  whose checkpoint (the state before) the caller gives for an edit it made at once outside `run`, queued in order with
  the runs, so it never lands between a run's checkpoint and its work; undo restores that checkpoint through the port
  as a run's.
- **C25. A command's values as rows** (`CommandSpec.listValues?: string`, a param's name): the command menu lists one row
  per value of that select param ("Place · Beside · below"), each running the command with it; the command's own row
  stays.
- **C26. A form row that wraps** (`ParamsForm`'s rows): a control beside its label while both fit in the row's width,
  under it when not (a container query on the row), the label never cut before it wraps; a vector's fields each show
  their axis (x, y, z) inside the field, muted, as their names.
- **C27. Menus under a scaled root**: a menu or popover opened from a root scaled by a CSS transform is drawn on its
  anchor (a transformed ancestor sends its levels to a wrapper in the document's body, placed in viewport pixels) and
  at that root's scale: the wrapper takes the root's scale (its box's width over its layout width), the menu's own
  sizes and offsets in the root's pixels. Why: an app shown scaled to fit a frame had its menus on their anchors but
  at the page's size, larger than the app around them.

## Defaults

- C1: the tooltip's look, after its group's delay (shell › 3.5).
- C2: no eye, no select, no menu: today's legend; with them, the eye at the entry's end (`rowState`), the selected
  entry bold in the accent, the ⋯ on hover.
- C3: the empty line in the muted text, the row's height.
- C4: groups open, heads 24 px in the label style with the count after a gap, rows 24 px, one row open.
- C8: the label above at narrow widths, the select at the narrowest.
- C12: `Meter` 4 px high, its track the sunken surface, its fill the accent.
- C13: a 6 px accent dot at the button's top right.
- C15: tabs 28 px high, the selected one underlined in the accent; icon-only 28 × 28; the overflow "»" at the end, or
  one select at the strip's width.
- C16: rows 24 px, the header 28 px with a hairline, sort arrows after the label, "First 1,000 of 24,512" muted in the
  header's trailing cell; empty, the caller's `empty` line.
- C17: its controls 24 px in its lower right corner over a scrim; Fit at open.
- C18: marks as 6 px ticks on the track; lanes 16 px each, a folded group's count at its lane's end; the playhead a
  1 px line in the accent across every lane.
- C19, C22: the drop line 2 px in the accent; an empty row's chevron at the muted ink.
- C23: the meter's mark a 1 px tick through the track with a 1 px gap of the surface each side, over-range a notch; a legend's count muted, right-aligned,
  tabular.

**Mock**: none: each is a story of its own component (`Components/Legend/Acting`, `Components/List/Grouped`,
`Components/Segmented/Narrow`, …) on the component itself, the stories being the contract (§stories-are-tests).
**Precedent**: as each item names.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `--msui-legend-min`, `--msui-legend-max` | 180, 240 px | a label and its mark at every width | any px |
| `GroupedList.openMany` | off | one open row keeps the list scannable | on |
| `TimelineRow.format` | number and unit | generic | the app's |
| `TabStrip` activation | manual | a body may be heavy | automatic |
| `TabStrip.overflow` | `menu` | the tabs keep their order | `select` |
| `Table` row height | 24 px | the list's | a prop |
| `ZoomView.range` | 0.1 to 8 times the fit | | a prop |
| the click slop | 4 px | the pointer's | |
| tree move's open delay | 600 ms | spring-loaded folders | |
| `formatCount`'s locale | `en-US` | the package's words | the page's |

## Rejected alternatives

- **A native `title` for cut text**: shows always, ignores the tooltip group, and is not the package's look.
- **A legend that is a list component**: the legend stays a legend (a key to marks); the grouped list is for items.
- **Tabs by `Segmented`**, **a table on `GroupedList`**, **a second timeline component for lanes**: as C15, C16, C18
  say; **`formatCount` in `@molstar/ui`**: packages below it cannot depend on the UI.
- **Column reorder, grouping and editing in the table; tabs dragged between strips**: not asked.

## Consequences

- **Amends** styles › 10 (cut text, the list's keys), tree (the eye's cascade, C5), playback › 3 and › 4 (C3), params › 2
  (C6), the legend (a new `_spec`), `Segmented`'s rule (styles › 5, when a strip fits), dom (C10), shell › 3.2 (C13), and
  every spec C14 rewrites.
- **Struct\*'s viewer**: its legends gain nothing until it passes the new props; its `Choice` select under a pane
  switcher may use C8's fallback; its rows take C1 at once.
- **Edge cases**: a legend whose entries change under an open menu closes the menu; a grouped list filtered to nothing
  shows its empty line once; a kept part whose `when` turns false mid-build finishes then hides.
- **Performance**: C5's budget; the grouped list's scroll 0 B warm (`_test/grouped-list.quick.ts`); a table's scroll
  over 50,000 rows and a drawing's pan over 2,000 nodes 0 B warm.
- **C15–C26**: `_spec`s for tabs, table and zoom; tree › Move and Paint; the legend's, playback's, history's and
  commands' specs gain their rows; core gains `formatCount` (its `util` spec). The shell and stage views grow only by
  what they compose; tabs, table and the drawing measured as entries of their own.

## Tensions

- C14 changes text the authors wrote; the rules stay, only their examples change. Asked at the gate.
- A virtualised table or tree under a drag: auto-scroll moves rows under the pointer; the target is read each frame.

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
| C13 a changed view's mark | shell/views › 3.2 The rail |
| C14 the specs' own words | design-only: an edit of examples, no decision |
| C15 tabs | tabs › 1. Tabs |
| C16 a bounded table | table › 1. The table |
| C17 a zoomable drawing | zoom › 1. The drawing |
| C18 a timed row for several clocks | playback › 3. Views › Timeline rows' marks |
| C19 rows moved in a tree | tree › 5. Move |
| C20 a toggle column painted | tree › 6. Paint |
| C21 counts in words | design-only: `@molstar/core`'s `util` spec holds it, outside this package |
| C22 a row that holds nothing | tree › 2. A row › An empty row |
| C23 small parts | legend › 1. Entries › Counts |
| C24 a history step for a change made | history › Record |
| C25 a command's values as rows | commands › 5.6 Find › Values as rows |
| C26 a form row that wraps | params › 2. A row's control › A row that wraps |
| C28 a tree filtered | list › 1. The list › A tree filtered |
| C27 menus under a scaled root | styles › 10. Shared patterns › Menus under a scaled root |
