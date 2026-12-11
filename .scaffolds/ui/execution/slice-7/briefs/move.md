# Lane MOVE: rows moved in a tree, a toggle column painted

**Model**: strong. Branch `ui7/move`. Beside you: TIMELINE (`components/playback/`); you never edit its files.

**Why**: components design C19, C20: a thing dragged onto a row of a tree, a column of eyes set in one gesture.

**Read first**: `.scaffolds/ui/design/components.md` C11, C19, C20; `components/tree/_spec/README.md`; the code:
`components/tree/` (tree, row, cascade, fold), `components/reorder/` (`reorderRows`, its marks and keyboard path),
`components/legend/` (its eye), the tooltip layer, `components/context-menu/` (a row's menu), who composes `Tree` and
the legend's eye (search Struct\*, Seq\*, extensions).

**You own**: `components/tree/` (except `row.tsx`'s empty-row rule, landed), `components/reorder/` if its marks are
shared, the legend's eye wiring, their specs, tests and stories.

**Items**, a commit each:

1. **`Tree`'s `move?: TreeMove<R>`** (`can(rows, target, where)`: a reason or undefined; `move(rows, target, where)`):
   a row (or the selection) dragged over another shows the drop mark (a 2 px line before or after, a box into) or the
   refusal's reason in the tooltip layer at the pointer with the mark struck; a folded row hovered 600 ms opens; the
   edges scroll; the target read from the row under the pointer each frame (virtualised rows); the drop one call to
   `move`; Escape cancels. Pointer events in jsdom (marks, refusal, one call, Escape).
2. **The keyboard**: the row's menu has Move to… (rows `can` accepts, `where` by its submenu), Alt+↑ / Alt+↓ before and
   after a sibling; focus after a move stays on the moved row (`activeElement` tested).
3. **`paintToggles(container, { cell; valueOf(key); set(keys, on); labels })`**: a press on a toggle cell and a drag
   along the column sets each crossed row to the pressed row's new value, drawn as it goes, `set` once at release;
   Escape puts them back; a press without a move is a press. The tree's eyes and the legend's eyes take it.
4. **`filterTree(roots, kidsOf, match, options?)`** beside `flattenTree` (`components/virtual-list/`): a match kept with
   its ancestors (by an option, all under it too); every kept parent its kept and total counts; a pure function with a
   property test (every kept row's ancestors kept; counts add up); list spec § 1 bold lead "A tree filtered".
5. **Plain row lists**: `paintToggles` over a list of `ViewRow`s with eyes, as over the tree and the legend (a test).
6. **Spec**: tree spec bold leads "Move" and "Paint" (at § 1 or new sections: a heading `## 5. Move` and `## 6. Paint`
   is fine, then the pointers read `tree › Move`, `tree › Paint`).
7. **Stories**: `Components/Tree/Move and paint` (a fake tree: a drag to move with a refused target, a drag down the
   eyes, an empty group), the legend's paint. The browser tier for auto-scroll named in the report (not run).
