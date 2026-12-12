# Draft: the page store's first members paced

For [page-store](../../../design/page-store.md); folded into it when agreed.

## P1: a yield between members

The store's update makes its new members in turn (`target/paged.ts:735–756`, `getMember` → `createTargetMember`,
`target/common.ts:1482–1525`). It yields to the update's runtime between them (`ctx.runtime.shouldUpdate`, then
`ctx.runtime.update`), so an update of many new targets is several tasks, each one member's, not one task of all.
Why: a frame waits on the longest synchronous span, not on the update's total.

## P2: the first renderable's parts measured

The first merged renderable (`gl/renderable/merged.ts:2837`, `MergedRenderable`: `merged.sync()`, the paged culler made,
the render item made) costs 70–120 ms after an open of 2 M particles. Its spans are measured first (`UserTiming`), and
the fix chosen from them at GATE 1b: the culler's buffers made on the first draw rather than on add, the sync of records
spread across frames, or the program compiled ahead (`PrecompileRecorder`).

## Tests

- Quick: a stub runtime counts updates during a first update of 12 targets (at least 11).
- Heavy: `itWithin` the longest member span and, after P3, the first renderable's.
