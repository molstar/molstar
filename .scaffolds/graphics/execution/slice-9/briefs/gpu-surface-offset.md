# Lane GPU-SURFACE-OFFSET: surfaces made on the GPU keep their apparent volume

**Model**: strong. **Base**: `lane/slice-9-correct` at its last commit (`git checkout -B lane/slice-9-gpu-offset
lane/slice-9-correct`, then `git log --oneline -1`); rebased on CORRECT's merge. The lighter loop applies
([loop.md](../loop.md)). Beside you: CORRECT finishing its fix round on its own branch (do not touch it).

**Why**: CORRECT offsets coarser surface levels made on the CPU along their normals to the finest's volume. Surfaces
made on the GPU (the arena's marching cubes) and structures' surface levels are not corrected: a coarse level looks
smaller or larger than the finest. The author: "Start on gpu Surf Offset" (`followups.md`).

**Read**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3's size corrections; CORRECT's offset
(`git diff 6b6efbc90 lane/slice-9-correct -- '*surface-levels*'`); `gl/webgpu/shader/marching-cubes-arena.wgsl.ts`,
`gl/webgpu/shader/chunks/iso-vertex.wgsl.ts`, `gl/extend/marching-cubes-wgsl.ts` and their callers.

**Items**, a commit each with a test that fails without it:

1. **The offset in the extraction**: `position += normal · offset` where a vertex is emitted, the offset a per-level
   input from the callers, 0 for the finest; bounds grown by it. Both the arena's path and any other GPU extraction
   of surface levels.
2. **The offset's value**: the finest level is not at hand when a coarser one is made. Pick and measure: the finest's
   volume and area when it exists (read back or computed on the GPU), else an estimate by grid (`α · grid`, measured
   per shape: −0.10 to −0.16 at 2–4 Å, shape-dependent at 8 Å), at most half a grid, closed surfaces only. Say what
   you chose and why.
3. **Structures' surface levels** (molecular, gaussian, blob off the store and in it): the same offset.
4. **The measurement**: a far coarse level's covered pixels within 5 % of the finest's on Dawn; `webgpu-ladder`'s
   surface and assembly scenes, popping and triangles, against the base; images tinted and not.
5. **The spec**: `levels-of-detail.md`, a line.

**Where**: a worktree on `lane/slice-9-gpu-offset`. Headers: `@author Alexander Rose <alexander.rose@weirdbyte.de>`
if missing, year 2026. Never stage `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`,
`.scaffolds/`. No network.

**Checks**: only the test files your change reaches, by path; never a whole lane.

**Stop only** for a copy missing at a distance, a public API, a loosened check, or a refused step.

**Report** (under 500 words): commits; proofs and failures without; test files run with exit codes; figures before
and after; images' folder; trade-offs with a recommendation.

## Second round (the author: "Send both back")

The offset moves to the vertex stage, one method for surfaces made on the CPU and on the GPU.

0. **Base**: rebase on `lane/slice-9-extras` first (both touch the levels spec and the store's stage rows); resolve the
   spec's conflict keeping both texts.
1. **Applied at draw**: a vertex moved along its normal by its level's offset, in both backends' mesh vertex stages;
   off the store a value an object's level (a uniform), in the store a value a stage (a free word of the stage row,
   else a small table by stage). Bounds and the stage's reach grown by it (CORRECT's corrected reach).
2. **No offset baked**: the marching cubes' offset (`emitVertex`, the segment word, the atlas input) and CORRECT's CPU
   offset of the mesh's positions removed; meshes are made as extracted.
3. **One value function**: measured from the finest where it exists (CPU: volume and area, as CORRECT), else the fit by
   grid (molecular as now; gaussian and blob: measure and fit, or none with the reason), at most half a cell, closed
   surfaces only; shared by both paths.
4. **The checks kept**: CORRECT's coverage after the offset computed with the value applied; the far-target and
   surface-level tests passing as before (no weaker check), the covered pixels within 5 % as before.
5. **Report**: figures before and after (pixels against the finest per grid, the ladder's surface and assembly scenes),
   what the vertex stage costs (frame time on Dawn, GPU), trade-offs.
