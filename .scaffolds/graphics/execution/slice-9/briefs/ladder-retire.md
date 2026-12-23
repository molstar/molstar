# Lane LADDER-RETIRE: the ladder retired, every stage at its own distance

**Written at the thread's close** ([threads/ladder.md](../threads/ladder.md)). No lane: built with the author in the
orchestrator's session, committed as `b2e0e0cf4` and `11448e3bb`.

**Why**: the author, on the ladder's snapping: "an odd thing to do whit obvious unwanted effects", and on what levels
share: "we should have a shared/comparable quality".

**Items**:

1. **A copy's coarse level at its own distance**: level `l` where the template's spacing times `2^l` is 4 px
   (`getSpacingHalvings`, `spacingHalvings` in WGSL), not the next ladder boundary past it; a split copy's near side
   where the first coarse level starts; the CPU and WGSL equal to the float at each start (a Dawn test).
2. **The store's level map removed**: every member by its stages' near ends; the cull's map branch, its uniforms and
   the ladder's boundary chains gone; `lod-ladder.ts` becomes `lod-pixels.ts`.
3. **One coarse base a share**: an object's own base re-ran the store's one cull at each object's dispatch.
4. **The specs and the design**: the levels spec's §6 "each stage at its own distance", the store spec's member rows,
   the design's §1, §2, §5 and Defaults.

**Not done**: `PagedCoarsePixels` tuned (4 px: 30 % fewer spheres, the templates scene's popping sum 11.5 → 14.0; 2.5 px
keeps the worst frame at the ladder's); the copies' spread widened (the popping sum moves with how switches happen, not
where).
