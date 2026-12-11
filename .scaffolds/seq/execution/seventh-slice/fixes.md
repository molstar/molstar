# Fixes: seventh-slice's small findings

## Open

- **`under` onto core's `isUnder`** (the author, by the coordinating session, 2026-12-10). Seq\*'s private `under`
  (`packages/seq/core/src/lang/check-changes.ts`) moves onto `isUnder`, public in `@molstar/core`'s `repr/tree` on core
  slice-4's branch; not copied in meanwhile. Waits on core's branch merged into the shared base. Done when: `under`
  gone, `check-changes`' tests green unchanged. **Fixed** after the shared base's merge (`03b508108`): `isUnder`
  imported from `@molstar/core/repr/tree`, the lang tests green unchanged.
- **The legend row shifts the host's list** (the orchestrator, 2026-12-10, Features › Host link: a look). The viewer's
  legend row appears on the first hover and pushes what the story puts below it down. Done when: the story reserves its
  room, or the legend's row is there from the start. **Not a bug** (the orchestrator, 2026-12-10): seen in a hidden
  pane, where no frame runs until an input event; in a visible pane the canvas is at its content height (88 px) and the
  legend full before any hover. A hidden pane is never evidence (the loop's look).
- **A small ring's box is its diameter plus 36 px** (the orchestrator, 2026-12-10, `rings-small.test.ts`: a look and an
  API). A rings section's `height` is the rings' diameter; the layout adds a margin and the window's rim each side
  (`RingMetrics.margin + rim`, 18 px) even with no labels and no window to draw, so an application giving a ring a 72 px
  box asks for 36. Done when: the rim's room is reserved only when a window can show (a follower), and the test says
  the section's height is the diameter there. **Fixed** (the author: "Fix them here"): the rim reserved only where a
  window can show (`PlaceContext.windowless`); a ring of 72 alone is 80 px (its 4 px margin), a followed one keeps its
  rim; `rings-small.test.ts`, failing on the parent.
- **`genome()` drops `height` and `labels`** (the orchestrator, 2026-12-10: an API gap). The genome builder passes only
  `layout` and `center` to its section, so a small genome ring cannot be written through it. Done when: `GenomeOptions`
  takes `height` and `labels`, with a builder test. **Fixed**: `GenomeOptions.height`, `labels`; `rings-small.test.ts`
  writes its ring through `genome()`, failing on the parent.
- **An open section among folded lines has no name** (the novice pass, 2026-12-10, Features › Folded sections: a missing
  design). An open section draws no header line (`section.header: auto`: none without a state or a slot), so two open
  sections read "Domains", "Domains", and folding one back is only the track menu's Fold. Recommended: a section a
  reader can fold (a view with a folded section, or its own `folded` set) draws its header line, ▾ and its name, the
  line's chevron folding it. The author's word at the fold-back. **Fixed** (the author, 2026-12-10: "As recommended";
  FOLD-2, `4331d5de4`).
- **The header cursor names a section by its id** (the novice pass, 2026-12-10, Folded sections: a look). On a folded
  line the cursor's tooltip says "alpha" where the line says "Alpha" (the header facts' label is the section's id, the
  line's name its sequence's). Done when: both say one name, with a test. **Fixed** (FOLD-2, `4331d5de4`).
- **Enter at a section's header is not in the keys panel** (the novice pass, 2026-12-10: a look). **Fixed**:
  `cursor.focus`'s title names it ("open a folded clade or section; on a header, its actions").

