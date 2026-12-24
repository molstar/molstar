# Lane SPREAD-FIX: the review's fix round for the boundary spread

**Model**: strong (the cull in both backends). **Base**: `claude/great-swartz-0a87de` at `321925043` or later
(`git reset --hard claude/great-swartz-0a87de` first, then `git log --oneline -1`; stop otherwise). Branch
`lane/slice-9-spread-fix`. Beside you: STRIDES (in `geo/geometry/lod-levels.ts`, `repr/particles/`, never the cull):
don't touch those files.

**Why**: the fresh review of SPREAD (findings.md, REVIEW-AHEAD) found three bugs and several risks. One fix round, each
bug fixed with a test that fails on the fix's parent. The design: [design/levels-of-detail.md](../../../design/levels-of-detail.md)
§2 (the spread: every pass that tests an instance sees the same factor).

**Read first**: the design §2 and §6; `packages/graphics/_spec/levels-of-detail.md` §1; `git show 0afaab6bd` (the
spread); `gl/renderable.ts` (`setInstanceSpreads`, `getInstanceSpreads`, `cullSegment`'s one-by-one path, `LodView`),
`gl/renderable/merged.ts` (`getCutSpreads`), `gl/webgpu/shader/paged-cull.wgsl.ts` (`isNear`, the raster's size test
near :549), `cell-cull.wgsl.ts` (:273), `chunks/lod.wgsl.ts`, `webgl/shader/chunks/common-vert-params.glsl.ts`,
`gl/instance-expansion.ts`, `plugin/headless/src/_test/level-change.ts`.

**Items**, a commit at each:

1. **The CPU hashes what the GPU reads**: the factor from the `Math.fround` of the exact rows the vertex stage reads
   (as `writeAffineRows` writes them for posed instances); where the rows are composed on the GPU (instance storage,
   `precompile.ts`' storage path when not GPU culled), no per-instance factors: `undefined`, the widened whole-cell
   path. Proof: a quick test of a posed instance whose double translation and f32 row straddle a 1/8 Å line, failing
   at the parent (the CPU's factor against the shader's, via `getLevelSpread` on the f32 value).
2. **WebGL2's draws not fragmented**: the one-by-one path only for a cell small enough, else the cell emitted whole at
   every widened level it reaches (the vertex stage decides); or a cap on entries a cell with that fallback. Proof: a
   quick test counting draw entries (not instances) on a deep view, against the parent's count, bounded.
3. **A split copy's leaves and sample agree**: `isNear`'s factor keyed so a far leaf is never drawn by neither entry
   (by the copy, `copyT`, or a cell at least one sample spacing wide: choose, say why). Proof: a Dawn case of a split
   copy whose leaves straddle a boundary under the spread (the existing split test keeps its pages apart: a new case
   beside it), every leaf drawn once, failing at the parent.
4. **The raster's size test by the spread**: the clamp to a level's minimum distance times the least factor
   (`cell-cull.wgsl.ts`), and in the store the instance's own distance (`paged-cull.wgsl.ts`). Proof: a test that a
   sphere nearer than the unspread minimum is sent to the path its own size asks, failing at the parent.
5. **Nits**: the factor by multiplication with `1/16777216` in WGSL and GLSL (exact), the CPU alike; `LodView()`'s
   `spread` default `false` (the renderer sets it from the capability); the store's surface levels carry their
   `level` (`paged-surface-levels.ts`), so the tint shows the drawn stage; the budget test of the paged cull
   (`settle(2000)`) pinned at the deterministic value its comment names, or a bound that fails the old way.
6. **Template copies expanded on the CPU spread** (`instance-expansion.ts`' coarse buckets) by the copy's placement, as
   the store's `copyLevel`. Proof: a quick test of two copies at one distance with different factors in different
   buckets, failing at the parent.
7. **The popping metric with the raster**: `freezeLevels` freezes the raster's split plane too, so `getLevelChange`
   runs with the raster on. Proof: the metric's tests with the raster on; the floor and control 0.

Out of scope: a moving instance's factor (re-rolled every 1/8 Å): a question for the author at GATE 1.

**How**: minimal code; no growth of `merged.ts` past need (it is past its size baseline: say how many lines you add);
each fix tested with its fix reverted, the failure recorded.

**Where**: a worktree on `lane/slice-9-spread-fix`. Touches the files above and their tests. Headers: every modified
file gets `@author Alexander Rose <alexander.rose@weirdbyte.de>` if missing and its copyright year to 2026. Hot files
never staged: `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. Never
touch the network.

**Checks**, each its own command:

- `npx tsc -b --force` once at the start, then `npx tsc -b`;
- `pnpm test:unit packages/graphics packages/plugin/headless`;
- `pnpm test:native -- medium packages/graphics/src/gl/_test`;
- `pnpm test:native -- webgpu` on your Dawn cases and `packages/plugin/headless/src/_test/` `webgpu-paged-cull`,
  `webgpu-gpu-culling`, `webgpu-sphere-raster`, `webgpu-sphere-resolve`, `webgpu-level-change`,
  `webgpu-particle-target-levels`, `webgpu-surface-levels`, `webgpu-two-phase-culling` (a timeout of 120 s or more;
  read the exit code);
- `pnpm lint`, `pnpm format:check` on the files you changed.

**Commit as you go**; no Co-Authored-By trailer.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 900 words): commits; each item with its proof and its failure at the parent; each check with its
exit code and test count; changed expectations and why; lines added to `merged.ts`; drift and followups.
