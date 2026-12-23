# Lane REVIEW-RESIDENT: a fresh review of the RESIDENT thread's last part as committed

**Model**: strong. **Base**: `git diff c0199d20a 7f68f4bdb` (surfaces in batches, the size estimates, octahedra in
batches, copies by poses, the cull's index regions; the steps before had reviews of their own). Read only. The thread's
close asks one review by an agent that did not write it. Bugs and blocking risks first; nits in one closing line.

**Read**: [threads/resident.md](../threads/resident.md) ("Design (step 1)", "Design (surfaces in batches)", the
decisions); `packages/graphics/_spec/particle-store.md`'s bullets on them; the diff.

**Items**:

1. **The cull's index regions** (`merged-culler.ts`, `cell-cull.wgsl.ts`, `culled.ts`, `merged.ts`): no copy ever left
   out, also in the first frame, the second phase, the ghost, with classes, with a level's class changed
   (`levelsRegions`), and while a region grows; no write past a region; the read back that grows them never of another
   layout; the identity region past the buffer's end, and an order's own buffer bound for the CPU lists and only them
   (marked copies, cuts, recorded bundles).
2. **Batches** (`target-batches.ts`, `surface-levels.ts`, the extraction of many surfaces): a batch failing, a list
   updated or destroyed while one runs, a target without room; nothing made and then leaked.
3. **Copies by poses** (`texture-mesh.ts`, its color smoothing, `common.ts`): every reader of the matrices before.
4. **The estimates**: too small (truncated surfaces) or over the device's buffers.
5. **The tests**: each proves what its name says (fails without its change), no open-ended loop, nothing slow put in
   the quick lane, no limit changed and left so when a test fails.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then what
is sound.
