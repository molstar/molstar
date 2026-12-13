# PARTS (strong): the carried components items

With `common.md`. Beside you: SHELL (`packages/ui/src/shell/`, `packages/ui/src/stage/`): touch none of those. You own
`components/tree`, `components/table`, `components/params`, the legend's and the command menu's stories, and
`status/_stories`. Model: strong.

1. **An empty group is a group** (`components.md` C22, as amended): a row whose `expandable` answers `'empty'` opens
   and closes as any group (`aria-expanded`, Right and Left, `onToggle`, its chevron turning) and holds nothing; its
   chevron dimmed. The tree spec (§2) updated; Struct\*'s and Seq\*'s trees that answer `'empty'` (search) keep working,
   their tests green. A jsdom test: Right on it sets `aria-expanded="true"` and calls `onToggle`; the next ↓ goes to the
   next row.
2. **A keyboard move is said** (C19, as amended): after Alt+↑/↓ and a Move to… pick, `announce` says
   `labels.moved(rows, target, where)` ("Moved Page 2 after Page 3"; several: "Moved 3 rows before Notes") once the
   move lands; a refusal's reason as now. Tree spec §5. A jsdom test reads the announcer's region
   (`flushAnnouncements`).
3. **The table's empty line reachable** (C16, as amended): empty, the caller's `empty` line is the grid's one row (a
   `row` with one `gridcell` spanning the columns, `aria-rowindex` 2), ↓ from the header reaching it, ↑ back; Table spec
   updated; a jsdom test with `document.activeElement`.
4. **A vector's fields show their axis** (C26, as amended): each field of a vector control in `ParamsForm` shows its
   axis (x, y, z; the param's own names when it has them) inside the field, muted, at its start; the accessible name
   as now; the tip that covered the next row gone if it only repeated the axis. Params spec; a jsdom test; the
   RowThatWraps story.
5. **Stories**: the legend story's State segment changes the rows to the states' (its question and its rows agree); the
   command menu's ValuesAsRows sample values read as real ones (no "Archive Archive", no "Archivee"); in
   Status/Selection bar/Summary, the narrow cut reported as "40,000 ite." checked at narrow widths in a jsdom test of
   `cutMiddle` with that label (a real cut ends in "…"; fix if not), and the story's width control labelled.

Look (the fold-back's B1): name the stories you changed; the orchestrator looks before the merge.
