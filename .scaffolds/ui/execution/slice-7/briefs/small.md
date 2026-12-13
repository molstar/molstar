# Lane SMALL: the smaller parts, and menus under a scaled root

**Model**: fast (each item closed). Branch `ui7/small`. Beside you: TABS, TABLE, ZOOM (their own new folders); you
never edit their files.

**Why**: components design C22–C27.

**Read first**: `.scaffolds/ui/design/components.md` C21–C27; the specs each item names; root `AGENTS.md`.

**You own**: `components/meter/`, `components/legend/`, `shell/view-frame.tsx`'s `SwitchRow` only,
`scripts/icons.mjs` and the generated icon list (allowed for this lane: the clock glyph), `history/history-model.ts`
and its spec, `commands/` (the list of values), `components/command-menu/` (its rows), `components/params/` (the row),
`components/tree/row.tsx` and the tree spec's row section, `components/context-menu/context-menu.tsx`'s `mountFor` and
the popover's placing.

**Items**, a commit each (a test of what stands first where a part is extended):

1. **An empty-openable tree row** (`TreeRowView.expandable` may answer `'empty'`): the chevron's slot kept, the chevron
   dimmed and inert (no `aria-expanded`, no toggle on press or arrow key); tree spec § 2 bold lead "An empty row".
2. **`Meter`'s `mark?`** (`{ at; label }`: a 1 px tick, its words in the tip and `aria-valuetext`) and a value past
   `max` or under `min` drawn past the end (`data-over`/`data-under`, a notch), its share still clamped for the fill;
   the meter's module header comment says its rules (no `_spec`).
3. **`LegendItem.count?`** (a number: a muted figure, right-aligned, tabular, on the entry's trailing column,
   `formatCount`'s short form, the exact in the tip); legend spec § 1 bold lead "Counts".
4. **`SwitchRow`'s `onChange`** typed `(on: boolean) => void`, the element's own `onChange` omitted from its props;
   every caller in `packages/ui`, `packages/struct`, `apps/struct-viewer`, `packages/seq` that wrote `on === true` or
   similar simplified (a search; the callers' tests green).
5. **A `clock` glyph** in the curated icon list (`scripts/icons.mjs`, then its generator; see how the list is built and
   checked).
6. **`HistoryModel.record(label, origin, checkpoint, options?)`**: a step whose checkpoint the caller gives for an edit
   made at once, queued in order with runs (never between a run's checkpoint and its work: a test with a run in
   flight); undo restores it through the port as a run's; history spec bold lead "Record" (add it where `run` is
   specified). `history-model.ts` is over 800 lines: keep the addition small; if it must grow, say so.
7. **A command's values as rows** (`CommandSpec.listValues?: string`, a select param's name): the command menu's find
   lists one row per value ("<command> · <value>"), each running the command with it, the command's own row kept;
   commands spec § 5.6 bold lead "Values as rows"; budget: commands alone at most +0.5 kB (191.4 kB at the start).
8. **A form row that wraps** (`ParamsForm`'s rows): a control beside its label while both fit, under it when not, by a
   container query on the row (no JS measure); the label never cut before it wraps; params spec § 2 bold lead "A row
   that wraps"; stories at two widths.
9. **Menus under a scaled root**: a test that opens a context menu and a popover from inside a root with
   `transform: scale(0.5)`: the menu's wrapper (`mountFor`) takes the root's scale (`transform: scale(s)` with its
   origin so it stays on its anchor; s from the root's box width over its `offsetWidth`), the position math in the
   scaled frame; the popover too if it shares the mount (else the same rule). jsdom has no boxes: feed rects by stubbing
   `getBoundingClientRect` in the test. styles spec § 10 bold lead "Menus under a scaled root".
10. **Stories** for each: the meter's mark and over-range, the legend with counts, the empty tree row, the form row at
    two widths, a menu under a scaled root.
