# Draft: tabs, a bounded table, a zoomable drawing, a timed row for several clocks, tree moves and paint, and smaller parts (amends components C15–C29)

Amends [components](../../../design/components.md): its Decision gains C15–C29. Needs U5, U8, U10–U13, U21, U26–U28,
U33, U36–U38, U40–U42 and `@molstar/core`'s C1 ([inventory](inventory.md)).

## Intent

The parts a dense view composes and every app otherwise writes again: tabs inside a view, a table of many rows that
says when it shows the first of them, a drawing a person pans and zooms, one track for the events of several clocks,
rows moved between parents of a tree and a column of eyes set in one gesture, a meter read against a target, a legend
that says how many each entry colours, a history step for an edit already made; and one way to write a count for a
person, so a tree, a table, a legend and the status line agree.

## Precedents

- WAI-ARIA's Tabs pattern and Chrome's tab overflow: taken, roving focus, manual activation, a tab's name in the tip
  when its words are dropped; the tabs that do not fit in a menu, or the whole strip one select where the row is short.
- AG Grid and the macOS Finder's list view: taken, a pinned header, a sort by a header's press (ascending, descending,
  none), column widths by a drag on the header's edge; not taken, column reorder, grouping, editing.
- GitHub's and Gmail's capped results ("first 1,000 of 24,512"): taken, the header says the cap.
- d3-zoom and a map's pan and zoom: taken, a drag on the ground pans, the wheel and a pinch zoom about the pointer within
  a range, Fit to the content's bounds; a press under a slop stays a click.
- A video editor's timeline (Premiere, DaVinci): taken, lanes of spans and instants under one playhead aligned with the
  scrubber, folded groups as one lane; marks on the track that seek.
- VS Code's explorer and Finder: taken, a row dragged before, after or into a row, the target refusing with a reason; a
  keyboard Move to… for the same act; a folder that opens and holds nothing keeps its chevron's place.
- Photoshop's and Figma's layer eyes: taken, a drag down the eye column sets each crossed row to the first's new value.
- Editors' undo of a direct edit (a text field's change recorded after it is made): taken, a step whose state before is
  given by the caller.
- `Intl.NumberFormat`'s compact notation: taken, "1.2 M" per locale.

## Decision

- **C15. Tabs** (`TabStrip`, `components/tabs/`): `tabs: Items<{ id; label; icon?; hidden?: MaybeReactive<boolean>;
  disabled?: boolean | string }>`, `value: State<string>` (the caller's), `iconOnly?` (each tab at its own width, its
  label in the tip), `overflow?: 'menu' | 'select'` (default `menu`: the tabs that do not fit behind "More tabs", their
  order kept, the selected never in it; `select`: the whole strip one select below the width of its tabs), `panel(id):
  Child` (one panel shown, `role="tabpanel"` labelled by its tab, panels of tabs seen before kept as `Kept`). One tab
  stop (`rovingFocus`); arrows, Home and End move; Enter or Space selects (manual activation). A hidden tab takes no
  place and moves no other. Distinct from the shell's group tabs (`shell/dock-tree.tsx`, bound to views).
- **C16. A bounded table** (`Table`, `components/table/`): `rows: ReadonlyState<readonly R[]>`, `rowKey`, `columns: {
  id; label; width?; minWidth?; align?; cell(row): Child; sort?: (a, b) => number }[]`, `sort?: State<{ id; dir:
  'asc' | 'desc' } | undefined>` (the caller's: the table sorts by a column's `sort`, else the caller sorts and the
  header shows it), `widths?: State<Record<id, number>>` (kept by the caller), `total?: ReadonlyState<number>` (rows
  the source holds; when more than `rows`, the header says "First N of M" by C21), `selection?` (the selection grammar,
  menus-and-selection M2), `menu?(row, anchor)`. Virtualised on `listWindow` (one row height); the header pinned;
  `role="grid"` with `aria-rowcount` the total; ↑ ↓ Home End PageUp PageDown move the row, ← → the cell. A header's
  press cycles the sort; a drag on its edge sets a width (the keyboard: the header's menu Wider, Narrower, Fit).
- **C17. A zoomable drawing** (`ZoomView`, `components/zoom/`; its math `zoomModel`, DOM-free): holds an SVG drawing in
  a box and owns its view box: a drag on the ground pans; the wheel and a two-finger pinch zoom about the pointer within
  `range` (default 0.1 to 8 times the fit); `fit(bounds)` frames the content's bounds at open and when `bounds` (a
  state) changes, and on its Fit control; a press that moves under 4 px stays a click; an element with
  `data-msui-grab` keeps its own drag. The scale is a state the drawing reads (labels drawn at a fixed size where they
  fit); the controls (zoom out, zoom in, Fit) in its lower right corner; keys + − 0 when focused.
- **C18. A timed row for several clocks** (`TimelineRow` grows): `marks?: ReadonlyState<readonly { at; label; glyph?
  }[]>` drawn on the scrubber's track, each a button that seeks to its time with its words in the tip; `lanes?:
  TimelineLanes` under the row aligned with the scrubber's left and right edges, each a row of spans (bars) and instants
  (ticks), grouped as a tree whose folded group is one lane of its children's marks with a count, names where they fit
  and the rest in the tip, one playhead across every lane; `format` may be a state (the readout follows it: the clock it
  shows); `columns?: 'own' | 'host'` (`host`: the row's parts are laid on the host's grid columns, the names column
  before the track and the readout and controls after it, so lanes under it share the track's edges).
- **C19. Rows moved between rows of a tree** (`Tree`'s `move?: TreeMove<R>`: `{ can(rows, target, where: 'before' |
  'after' | 'into'): string | undefined; move(rows, target, where): void }`): a row (or the selection) dragged over
  another shows the drop mark (a line before or after, a box into), or the refusal's reason in the tooltip layer at the
  pointer with the mark struck; a folded row hovered for 600 ms opens; the edges scroll. The drop is one call to `move`
  (the app's one command). The keyboard: the row's menu has Move to… (the rows `can` accepts, `where` by its submenu),
  and Alt+↑ / Alt+↓ before and after a sibling. Built on `reorderRows`'s marks, for nested and virtualised rows.
- **C20. A toggle column painted by a drag** (`paintToggles(container, { cell; valueOf(key); set(keys, on); labels
  })`, `components/tree/`): a press on a toggle cell and a drag along the column sets every row crossed to the pressed
  row's new value, drawn as it goes, `set` called once at the release (one step); Escape during the drag puts them
  back; a press without a move is a press. The tree's and the legend's eyes take it.
- **C21. Counts in words** (`formatCount(n, options?)`, `@molstar/core/util/number`): `{ style?: 'exact' | 'short';
  of?: number; estimate?: boolean; locale?: string }`: exact with the locale's separators ("24,512"); short by
  `Intl.NumberFormat`'s compact notation ("24.5 K", "1.2 M"); `of` gives "1,000 of 24,512"; `estimate` prefixes "≈".
  `en-US` by default (the package's words are English, as its labels' defaults); an app passes its own. The table's
  header, the legend's counts and the status line's counts take it.
- **C22. A tree row that can open and holds nothing** (`TreeRowView.expandable` answering `'empty'`): the chevron's
  slot kept, the chevron dimmed and inert (no `aria-expanded`), so the label stays on its siblings' column.
- **C23. Small parts**: `Meter`'s `mark?` (a tick on the track, its words in the tip and in `aria-valuetext`) and a value
  past `max` drawn past it (`data-over`, a notch; the same under `min`); `LegendItem.count?` (a muted figure on the
  entry's trailing column, C21's short form, the exact in the tip); `SwitchRow`'s `onChange` typed `(on: boolean) =>
  void` (the element's own `onChange` omitted from its props); a `clock` glyph in the icon set.
- **C24. A history step for a change already made** (`HistoryModel.record(label, origin, checkpoint, options?)`): a
  step whose checkpoint (the state before) the caller gives for an edit it made at once outside `run`, queued in order
  with the runs; undo restores that checkpoint through the port as a run's.
- **C25. A command's values as rows** (`CommandSpec.listValues?: string`, a param's name): the command menu lists one
  row per value of that select param ("Place · Beside · below"), each running the command with it; the command's own row
  stays.
- **C26. A form row that wraps** (`ParamsForm`'s rows): a control beside its label while both fit in the row's width,
  under it when not (a container query on the row), the label never cut before it wraps.

## Defaults

- Tabs 28 px high, the selected one underlined in the accent; icon-only 28 × 28; the overflow "»" at the end, or one
  select at the strip's width.
- Table rows 24 px, the header 28 px with a hairline, sort arrows after the label, "First 1,000 of 24,512" muted in
  the header's trailing cell; empty, the caller's `empty` line.
- Zoomable drawing: its controls 24 px in its lower right corner over a scrim; Fit at open.
- Timed row: marks as 6 px ticks on the track; lanes 16 px each, a folded group's count at its lane's end; the playhead
  a 1 px line in the accent across every lane.
- Tree: the drop line 2 px in the accent; an empty row's chevron at the muted ink.
- Meter's mark a 1 px tick through the track; over-range a notch. A legend's count muted, right-aligned, tabular.

**Mocks**: `Design/Mocks/Tabs in a view` (eight tabs at widths 200 to 600, two hidden, icon-only, both overflows),
`Design/Mocks/Bounded table` (50,000 fake rows capped at 1,000, three sortable columns), `Design/Mocks/Zoomable
drawing` (a fake graph of 200 nodes), `Design/Mocks/Timed row for clocks` (three clocks' marks, lanes in two groups,
the readout switched), `Design/Mocks/Tree move and paint` (a fake tree: a drag to move with a refused target, a drag
down the eyes, an empty group), played at GATE 1, each deleted by its lane's merge. The meter, the legend, the switch
row, the command rows and the form row join their stories. **Precedent**: as above.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `TabStrip` activation | manual | a body may be heavy | automatic |
| `TabStrip.overflow` | `menu` | the tabs keep their order | `select` |
| `Table` row height | 24 px | the list's | a prop |
| `ZoomView.range` | 0.1 to 8 times the fit | | a prop |
| the click slop | 4 px | the pointer's | |
| tree move's open delay | 600 ms | Finder's spring-loaded folders | |
| `formatCount`'s locale | `en-US` | the package's words | the page's |

## Rejected alternatives

- Tabs by `Segmented`: a radio group's semantics (a value, not panels) hide the panels' relation.
- A table on `GroupedList`: a list moves by rows; a grid by cells.
- `formatCount` in `@molstar/ui`: Seq\*'s core formats counts too and cannot depend on the UI.
- A second timeline component for lanes: the lanes share the row's scrubber, so they are the row's.

## Consequences

- `_spec`s for tabs, table and zoom (added to the scaffold's spec map); tree › Move and Paint; the legend's, playback's,
  history's and commands' specs gain their rows.
- Core gains `formatCount` (its `util` spec, a test a form); the status line and the legend take it.
- The shell and stage views grow only by what they compose (none of these unless an app uses them); each part measured
  by its own entry (the plan's Measurements).

## Tensions

- A virtualised table or tree under a drag: auto-scroll moves rows under the pointer; the target is read from the row
  under the pointer each frame, never cached.
- `record` beside `run`: both enter one queue, so a recorded step never lands between a run's checkpoint and its work.

## In the specs

| Decision | Where |
|---|---|
| C15 | tabs › 1 |
| C16 | table › 1 |
| C17 | zoom › 1 |
| C18 | playback › Timeline rows |
| C19, C20, C22 | tree › Move; tree › Paint; tree › Rows |
| C21 | design-only: `@molstar/core`'s `util` spec, outside this scaffold's map |
| C23 | legend › Entries; design-only for the meter, the switch row and the glyph (no `_spec`: their module headers) |
| C24 | history › Runs (the key `history` added to the spec map) |
| C25 | commands › 2 |
| C26 | params › Rows |
