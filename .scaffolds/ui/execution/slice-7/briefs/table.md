# Lane TABLE: a bounded table

**Model**: strong. Branch `ui7/table`. Beside you: TABS (`components/tabs/`), ZOOM (`components/zoom/`), SMALL (meter,
legend, `SwitchRow`, icons, history, commands, params, tree rows, context-menu's mount); you never edit their files.

**Why**: components design C16: a bounded window on a query's rows that says when it shows the first of them.

**Read first**: `.scaffolds/ui/design/components.md` C16, C21 and the Defaults; `menus-and-selection.md` M2 (the
selection grammar); the code: `components/virtual-list/` (`listWindow`, `VirtualList`), `selection/` (the grammar and
its list binding: how `GroupedList` or `VirtualList` take `selection`), `components/list/` (GroupedList: keys, menus),
`components/context-menu/`; `@molstar/core`'s `formatCount` in `util/number.ts` (merged before you started).

**You own**: `components/table/` (new: `table.tsx`, `table-model.ts` if the sort and widths want a DOM-free model, its
css, `_spec/README.md`, `_stories/`, `_test/`, `_test/table.quick.ts`).

**Items**:

1. **`Table`**: `rows`, `rowKey`, `columns` (`{ id; label; width?; minWidth?; align?; cell(row): Child; sort? }`),
   `sort?: State<{ id; dir } | undefined>`, `widths?: State<Record<string, number>>`, `total?`, `selection?`,
   `menu?(row, anchor)`, `empty?`, `labels?`. Virtualised on `listWindow` (24 px rows); the header pinned (28 px);
   `role="grid"`, `aria-rowcount` = the total (+1 for the header row), `aria-rowindex` per row, `aria-sort` on the
   sorted header.
2. **Sort**: a header's press cycles ascending, descending, none; with the column's `sort` the table sorts (a stable
   sort of a copy, computed once per change, not per frame), without it the caller sorts and the header shows it.
3. **Widths**: a drag on a header's edge sets a width (`minWidth` kept); the header's menu Wider, Narrower, Fit (Fit:
   measured once from the visible cells; jsdom tests feed widths).
4. **Keys**: ↑ ↓ Home End PageUp PageDown move the row, ← → the cell (focus within the grid, one tab stop); the
   selection grammar's keys and clicks as the list's (Shift, Ctrl/Cmd ranges and toggles); the menu key opens `menu`.
5. **"First N of M"**: when `total` > rows, the header's trailing cell says it by `formatCount` with `of` (C21), the
   exact in its tip.
6. **Quick case**: `table.quick.ts` (the package's `test:perf` tier, look at an existing `*.quick.ts` and
   `vitest.perf.config.ts`): 50,000 rows capped at 1,000, a scroll frame 0 B warm.
7. **Spec**: `components/table/_spec/README.md` with `## 1. The table` (rules, terse), `## Configuration`.
8. **Stories**: `Components/Table/Bounded` (50,000 fake rows capped at 1,000, three sortable columns, selection and a
   menu), `Components/Table/Empty`; axe clean.
9. **Size**: an entry `packages/ui/_measure/table.ts` and its figure in the report (do not edit `sizes.mjs`).

The orchestrator adds the export entries for `components/table/table.tsx` and `_test`: name them in the report.
