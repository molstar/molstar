# Lane REVIEW-LADDER-RETIRE: a fresh review of the ladder's retirement as committed

**Model**: strong. **Base**: `git diff 53b72b054 11448e3bb` (the copies' halvings `b2e0e0cf4`, the map's removal
`11448e3bb`). Read only. The thread's close asks one review by an agent that did not write it. Bugs and blocking risks
first; nits in one closing line.

**Read**: [threads/ladder.md](../threads/ladder.md) (what was done and why); `packages/graphics/_spec/levels-of-detail.md`
§6 and `packages/graphics/_spec/particle-store.md` §2 (the member rows); the diff.

**Items**:

1. **A copy's coarse level at its own distance** (`getSpacingHalvings` and `spacingHalvings`, `lod-pixels.ts`; the
   cull's `copyLevel`, `copyAllowance` and `isNear`; the CPU's `getCopyBuckets`): the CPU and WGSL agree, the split's
   near side where the first coarse level starts, the budget's bias, orthographic views, the base under which a copy is
   whole.
2. **The map's removal** (`paged-stages.ts`, `paged-stage-rows.ts`, `paged-cull.ts`, `paged-cull.wgsl.ts`): every
   member by its stages' near ends; the member and stage row layouts and their one source; orthographic views
   (`getRangeNear`); a member of more levels than the regions' stages; the stage ranges predicted (`setStageRanges`)
   against what the cull picks; nothing still reading a removed word, flag or uniform.
3. **One coarse base a share** (`merged-paged-culler.ts`): the key that decides whether a view is culled again, a
   share of objects of other pixel sizes, a single object's view.
4. **The tests changed or removed**: each changed expectation justified (the templates scene's figures, the split
   test's scale, the stage tests by ranges), coverage the removed tests had that nothing keeps.
5. **Leftovers**: names, comments or docs that still speak of a ladder, a map or boundaries where the code no longer
   has them.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 500 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
