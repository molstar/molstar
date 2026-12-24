# Thread LADDER-RETIRE: the ladder retired, every stage at its own distance

**Started from**: the author, on the ladder's snapping: "snapping to the next ladder boundary is an odd thing to do whit
obvious unwanted effects", and on what levels share: "we should have a shared/comparable quality". **Base**:
`53b72b054`. **Status**: closed. **Lane id**: LADDER-RETIRE.

## Question

What the ladder is still for, now that a level means comparable quality (a stage starts where its own error over the Å a
pixel covers reaches its tolerance), not a shared band of distances.

## Steps

1. **Survey of the ladder's uses at the base**: spheres start at their own distance (SPHERE-STEP); meshes, tubes and
   surfaces always went by their own ranges; `getLadderRanges` and `getLadderStart` are called by tests alone. Left:
   (a) the page store's member map (`getMemberMap`, the map branch of the stage rows, `ladderLevel` and `uLadderBase` in
   the paged cull): a member takes it only where every level boundary is on the ladder, which no kind's are now, so
   every member goes by its ranges already (GATE 2: ranges 1.71 ms against the map's 1.80 ms on 3 M particles);
   (b) a template copy's coarse level (`getLadderHalvings`, `ladderHalvings` in WGSL, the copy buckets): level `l` from
   the first boundary past its spacing times `2^l`, the snapping spheres had (a finer level up to a band, ×2.35,
   longer: more spheres, not wrong sizes); (c) the f32 boundary chains, which keep the CPU's and WGSL's boundaries equal
   for the map. Course: retire the ladder. None.
2. **A copy's coarse level at its own distance** (`getSpacingHalvings`, `spacingHalvings` in WGSL): level `l` where its
   spacing times `2^l` is 4 px of the Å a pixel covers, none under the pixel size's first `y`; the split's near side by
   the first coarse level's spacing (twice the template's), which the ladder had matched by snapping both to one
   boundary (two paged-cull tests failed without it). Templates scene: 792,512 spheres against the ladder's 1,136,128
   (−30 %), popping 14.0 against 11.5, its switches a band nearer (frames 3–5 against 6–8). At 3 px 919,296 and 14.1;
   at 2.5 px 1,001,280 and 13.8 (its worst frame 6.2 against the ladder's 6.6): fewer pixels move the switches out but
   not the sum, which counts one switch a halving where the ladder made two at once. Kept at 4 px: a tolerance for later
   (the author: "know that we can and that there is no hidden cost"); the scene's figures updated. Commit `b2e0e0cf4`.
3. **The store's level map removed** (the author: "remove the level map here"): every member by its stages' near ends
   (its row's two map words unused, its stage row's stride word the near end always); the cull's map branch, its
   uniforms (`uLadderScale`, `uLadderOrthoY`, `uMapLast`) and the ladder's chains gone; `lod-ladder.ts` now
   `lod-pixels.ts` (the pixel presets, the nominal radius, a copy's halvings; `uLadderBase` the cull's `uCoarseBase`).
   Asked first whether anything else needed a map: nothing (speed: rows measured faster; memory: a word a member;
   orthographic: one stage by ranges too; switching together: the snapping retired). The timing test's scenarios now
   ranges of kinds against the view's. A break on the way: each object of a store brought its own coarse base, so the
   share's one cull ran again at every object's dispatch (`webgpu-particle-slots`: 16 culls for 16 asked); fixed by
   one base a share, as the ladder's had been. The Dawn files it reaches pass; ISG draws in the viewer. Working tree.

## Handed to lanes

None.

## Decisions

- **The ladder retired** (the author: "open the thread, retire the ladder"): what stays is `y`, the Å a CSS pixel
  covers at a distance, every stage of every kind starting where its own error over `y` reaches its tolerance, and the
  pixel-size presets with `LodNominalRadius`. The page store by ranges alone; the copies' halvings at their own
  distance; the hand-offs between kinds (Stage 4) at their own distances.

## Measures

- **The templates scene** (`webgpu-ladder.test.ts`, 256 copies of a 512-site template, 14 frames away): spheres and
  the popping sum by the copies' tolerance: the ladder 1,136,128, 11.5 (worst 6.6); 4 px 792,512, 14.0 (8.9); 3 px
  919,296, 14.1; 2.5 px 1,001,280, 13.8 (6.2). 128 px images: not judged by eye.
- **The cull's timing** (heavy, `webgpu-paged-stages-time`): passes by ranges for every scenario.

## Close

1. The tests reached: the 15 Dawn files importing the changed modules, one by one (all pass after the share's base
   fix); quick 2,526; the cull timing (heavy); lint and tsc.
2. Review ([briefs/review-ladder-retire.md](../briefs/review-ladder-retire.md)): no bugs; three comments still naming
   the map, fixed; four risks not new to this work (orthographic ranges, an empty level's zero-width range, one base a
   share, a copy's division in doubles against f32), to followups.
3. Records: [briefs/ladder-retire.md](../briefs/ladder-retire.md), the findings row, the design's §1, §2, §5 and
   Defaults, the levels spec's §6 and the store spec's §2.
4. Checks: links, rule-budget, defaults-designed, designs-in-specs, no-design-citations, features-planned.
