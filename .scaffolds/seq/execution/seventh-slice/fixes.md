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
