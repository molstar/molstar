# Fixes: seventh-slice's small findings

## Open

- **`under` onto core's `isUnder`** (the author, by the coordinating session, 2026-12-10). Seq\*'s private `under`
  (`packages/seq/core/src/lang/check-changes.ts`) moves onto `isUnder`, public in `@molstar/core`'s `repr/tree` on core
  slice-4's branch; not copied in meanwhile. Waits on core's branch merged into the shared base. Done when: `under`
  gone, `check-changes`' tests green unchanged. **Fixed** after the shared base's merge (`03b508108`): `isUnder`
  imported from `@molstar/core/repr/tree`, the lang tests green unchanged.
- **The legend row shifts the host's list** (the orchestrator, 2026-12-10, Features › Host link: a look). The viewer's
  legend row appears on the first hover and pushes what the story puts below it down. Done when: the story reserves its
  room, or the legend's row is there from the start.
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
