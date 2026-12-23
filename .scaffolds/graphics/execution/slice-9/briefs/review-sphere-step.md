# Lane REVIEW-SPHERE-STEP: a fresh review of SPHERE-STEP as committed

**Model**: strong. **Base**: `git diff e9e8ad17f 78ca1af2f` (the work `84e68febb`, the sheet test's fix `78ca1af2f`). Read
only. The thread's close asks one review by an agent that did not write it. Bugs and blocking risks first; nits in one
closing line.

**Read**: [sphere-step.md](sphere-step.md) (what was done and why); the SPHERE-STEP row in
[../findings.md](../findings.md); [design/levels-of-detail.md](../../../design/levels-of-detail.md) §2 (comparable
quality) and Defaults; `packages/graphics/_spec/levels-of-detail.md` §6–7; the diff.

**Items**:

1. **Levels at their own distance** (`getLodPixelRanges`, `lod-levels.ts`): a start never before a finer one's, the
   size factor and the dimension in it, coarse reads (`base`), the last level's open end; what still reads the ladder
   for spheres and should not.
2. **A merged member's own ranges**: `writeSegmentLod` (`merged.ts`), `Merged.cullLevels` (the union), the merge key
   (`merge-lod-key.ts`), `uLodView`, the WGSL `memberLodRange` and the GLSL counterpart, `CulledData`'s fourth vec4 and
   the sphere raster's read: the same range in the vertex stage, the raster and the cull, both backends, orthographic
   too; members without levels; the version bumps that re-upload.
3. **The chain's options and defaults** (`lodStrideStep`, `lodOvercover`, `LodChainDefaults`): nesting at any step,
   the value's equality when defaults are given, what an update compares; the page store's members.
4. **The tests changed**: each changed expectation justified (a design-table test pinned to step 10, a default test
   moved to 7), none weakened to pass; the popping metric's new scores (`level-change.ts`) correct.
5. **Leftovers of the removed progressive code**: nothing of it remains in shaders, schemas or params.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 500 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
