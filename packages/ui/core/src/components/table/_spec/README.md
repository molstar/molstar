# Table: the specification

`@molstar/ui/components/table/table` (`packages/ui/core/src/components/table/`): a bounded table, a window on a query's
rows that says when it shows the first of them. Code comments cite its sections (`table §1`).

| File               | What                                                                                      |
| ------------------ | ----------------------------------------------------------------------------------------- |
| `table.tsx`        | `Table`, `TableProps`, `TableColumn`, `TableLabels`: the grid, its header, keys and menus |
| `table-model.ts`   | `tableModel`, `nextSort`, `sortRows`, `columnWidth`, `fitWidth`: the sort, widths, window |
| `table.module.css` | the pinned header, the columns' widths, rows, members, the trailing note                  |

## 1. The table

- **Rows in, the caller's and bounded.** `rows` (a state), `rowKey`, `columns`
  (`{ id; label; width?; minWidth?; align?; cell(row); sort? }`), `total?` (the rows the source holds). Why: a query's
  results are capped by whoever runs the query; the table draws what it is given and says how much more there is.
- **A window on `listWindow`**: rows of one height (24 px, `--msui-row`, measured as the virtual list's), the window's
  policy the virtual lists'. A cell is made once per row element (a new record under a key makes the row anew). Why:
  50,000 rows cost what a screenful does; one policy to tune.
- **The header pinned**: 28 px, a hairline under it, sticky over the rows in the one scroll (both axes: the columns may
  be wider than the view); its trailing cell fills the rest. Why one scroll: the header and the cells stay aligned with
  no scroll sync.
- **Roles**: `role="grid"`, `aria-rowcount` the total (else the rows) plus the header, `aria-colcount`; the header a
  `row` of `columnheader`s (`aria-rowindex` 1), each row a `row` of `gridcell`s with its `aria-rowindex` among the rows
  shown (from 2), each row from its own index (a row made in a later slice, or past a gap, says its own place); the
  sorted header `aria-sort`. Why: a screen reader says where a row is in the whole, not in the window.
- **Sort**: a header's press (or Enter, Space) cycles its column ascending, descending, none (`nextSort`); the sort is
  the caller's when it gives `sort` (a state), else the table's own. With the column's `sort` the table sorts: a stable
  sort of a copy, descending by the comparison reversed (equal rows keep their order either way), computed once a change
  of the rows or the sort, never a frame. Without it the caller sorts and the header shows the sort. A column is
  sortable when it has `sort` or the caller gives `sort`. The arrow after the label: up ascending, turned descending.
  Why stable: a second sort refines the first, as a spreadsheet's.
- **Widths**: each column's a custom property on the grid (`--msui-table-w<i>`), its header and cells read it: a change
  is one write. The widths are the caller's when it gives `widths` (a state by id), else the table's own; a column's
  `width`, else 120 px, until one is kept. A drag on a header's edge sets it, written at most once a frame (cancelled,
  the widths as they were: none kept stays none), never under the column's `minWidth` (40 px by default); the press's
  click sorts nothing. The header's menu (a right-click at the pointer, the menu key or Shift+F10 under the header)
  holds Wider and Narrower (16 px; Narrower greyed at the least) and Fit: the column at its content's width, measured
  once from the header (with room for its sort arrow) and the cells made (the property set to `max-content` for the
  read, put back). Why a menu: the keyboard's way to a width a drag sets.
- **Keys and focus**: one Tab stop, a cell (`tabindex` 0, every other -1): with the focus out, the last member shown,
  else the cursor, else the first row's cell (the header's when there are no rows); while that row is not made, the grid
  itself, which gives the focus on to it. ↑ ↓ move a row, Home and End to the ends, PageUp and PageDown a screen (under
  the header as measured); ↑ from the first row goes to the header, ↓ back; ← → move a cell (mirrored right to left).
  The row moved to is scrolled into view under the header and made before the focus moves, and across (right to left
  from the right edge: `scrollLeft` is negative there). A focused row scrolled away gives the focus to the grid; the
  next key moves from the cursor, and the row made again takes it back. A focused row filtered out leaves the grid the
  one stop while it holds the focus; ↓ goes to the row now in its place, ↑ to the one before. A reorder that moves the
  focused row (a sort, the rows reordered) gives its cell the focus back once the rows are placed: a moved node drops
  its focus. A key on a control in a cell is the control's.
- **Selection** (`selection`, a `SelectionPort`; selection §1): the table builds its `ListSelection` over the rows as
  shown (sorted); a press on a row is the grammar's (Shift ranges, Mod toggles) and focuses the cell pressed (a control
  keeps its focus); Shift+↑↓, Shift+PageUp and PageDown, Shift+Home and Shift+End range to the row moved to
  (`extendFrom`); Mod+A and Escape the grammar's; a Shift press selects no page text. Drawn as the lists': a member the
  selected fill (`aria-selected` on its row), members next to each other one block (`data-block`). The grammar's table
  runs against it, but for the disabled row: a table's rows are all selectable.
- **A row's menu** (`menu(row, anchor)`): a right-click on a row, or the menu key or Shift+F10 on its focused cell,
  calls it with the cell; the caller opens its menu there. Why the caller's: what a row offers is the app's.
- **The row under the pointer or the focus** (`onOver(row, el)`): the one either came to last, told once a row, with its
  element (the anchor of a card beside it, popover §1); `undefined` on none: the pointer left (the focused row again, if
  one is), the focus went to the header or out, the row is gone. A row whose record is another is told again, with its
  new element, never as gone. A touch tells nothing (it would come and go with the finger); the focus its tap gives
  does. A row that comes under a resting pointer is told once the pointer moves (input §1). Why told, not drawn: what is
  shown of a row, and where, is the app's.
- **"First N of M"**: when `total` is more than the rows, the header's trailing cell says so in the muted ink, by core's
  `formatCount` in the table's `locale` (short: "First 1K of 24.5K"), the exact in its tip ("First 1,000 of 24,512"),
  and the grid is described by it (`aria-describedby`, only while it says something). The words are `labels.first`'s,
  given both counts written (a language orders them its own way). Why: a capped result must say it is capped.
- **Empty**: no rows, the header kept and the caller's `empty` line under it (muted, a row high), the grid's one row
  (`aria-rowindex` 2, counted in `aria-rowcount`): one `gridcell` across the columns (`aria-colspan`); `''` (or no
  `empty`) draws none. ↓ from the header reaches it, ↑ goes back to the header at the cursor's column; the other arrows
  go nowhere. While it holds the focus it is the one Tab stop (Shift+Tab leaves the grid); out, the header's again. Rows
  coming while it holds the focus give the focus to the grid (its next key moves from the header). Why: a reader walking
  the grid hears why it holds nothing, not an empty grid.

## Configuration

| Item                 | Default                      | Why                                     | Alternatives       |
| -------------------- | ---------------------------- | --------------------------------------- | ------------------ |
| Row height           | 24 px (`--msui-row`)         | the list's                              | the host's token   |
| Header height        | 28 px                        | a unit over a row: reads as a head      | none               |
| A column's width     | its `width`, else 120 px     | a label and a short value               | the caller's       |
| A column's least     | its `minWidth`, else 40 px   | a cut label still shows a letter        | the caller's       |
| Wider, Narrower step | 16 px                        | four units: a step a person sees        | none               |
| `sort`, `widths`     | the table's own              | a table works with neither given        | the caller's state |
| `labels`             | English ("First …", "Wider") | the package's words                     | the app's          |
| The trailing count   | `formatCount`'s short form   | fits the header's end; exact in the tip | none               |
