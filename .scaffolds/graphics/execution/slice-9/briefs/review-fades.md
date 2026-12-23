# Lane REVIEW-FADES: a fresh review of the FADES thread as committed

**Model**: strong. **Base**: `git diff 5483a467f 00b94119c` (the thread's commits and the OFFSTORE-FADES lane's merge).
Read only. The thread's close asks one review by an agent that did not write it. Bugs and blocking risks first; nits in
one closing line.

**Read**: [threads/fades.md](../threads/fades.md) (what was done and why, its decisions); `packages/graphics/_spec/
levels-of-detail.md`'s band bullets; the diff.

**Items**:

1. **The page store's band** (`paged-stages.ts`, `paged-stage-rows.ts`, `paged-cull.wgsl.ts`' `pickStage`,
   `level-dither.wgsl.ts`): a stage row's share, mode and `fadeBy` bits and their one source; the two sides' fade values
   complements by every mode; the band clamped before the previous boundary; `t` in the raster's bits; by part (the
   band's packed code, its end over the spread, its exactness in f32), the copy's extent tested at both boundaries.
2. **The draws**: spheres (impostors, the raster, its shading), meshes and tubes read the fade alike; `dLevelBand`
   only where a band by part is drawn (the page store's culler, the merged culler, the CPU path, unmerged), and never
   left stale when the levels change; the raster's chunk word (a count in 7 bits: what overflows).
3. **Off the store**: an object's own range (`uLodRange`, `fadeLod`, `fade_lod`) complements at its two ends, also with
   levels; a level draw's share against Å (`levelOverlap`, `lodAt`); fade modes and `fadeBy` by `uLodFade`; the CPU
   cull and the cell cull keeping a by-part instance at every level it reaches; WGSL and GLSL agreeing.
4. **Params and keys**: `lodFade`, `lodFadeBy` reaching levels for every target kind and structure surface, a change
   remaking what it must; the merge key and `conformLodLevels`; the Automatic Detail preset's new ranges.
5. **The tests**: each proves what its name says (fails without its change), no open-ended loop, nothing slow put in
   the quick lane.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
