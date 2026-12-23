# Lane REVIEW-AHEAD: a fresh review of the lanes built before Gate 0

**Model**: strong (a review of the cull's shaders, both backends). **Base**: `claude/great-swartz-0a87de` at `321925043`
or later (`git log --oneline -1`; stop otherwise). Read only: no worktree, no branch, no commit. Beside you: REPRO's
settling lane, in its own worktree.

**Why**: Stage 1's REPRO colour half, METRIC and SPREAD were built in the orchestrator's session before Gate 0 (the
loop's Before anything). Each lane is reviewed by a fresh strong agent before its tick, given the diff and the design,
not the lane's conclusions.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §2 (the spread) and §6;
`packages/graphics/_spec/levels-of-detail.md` §1; the diffs, not their commit messages' reasoning:

- REPRO colour: `git show a76786fa1`;
- METRIC: `git show cd1db76d2`;
- SPREAD and the levels' tint: `git show 0afaab6bd`, and `git show 3da7f19d6` (comments only).

**Items**:

1. **Correctness**: every pass that tests an instance's level sees the same factor (the page store's cull, its splits
   and coarse levels, the merged cull, the vertex stages in WGSL and GLSL, the sphere raster and its resolve, the CPU
   cull); no instance drawn by neither level or by both at full strength; WebGL1 neither spreads nor is culled as if.
   The hash's three copies (WGSL, GLSL, `getLevelSpread`) agree bit for bit. Proof: file:line per pass.
2. **The CPU cull**: the widened `lodMin`/`lodMax` against the exact `levelMin`/`levelMax`; the one-by-one path's
   cost (when it runs, how many instances); the spreads' cache keys (`getInstanceSpreads`, `getCutSpreads`) and their
   order against the spheres'. Proof: file:line, a case where a stale cache or a reorder would draw the wrong level.
3. **The tests**: each new or changed expectation (the paged-cull, target-levels and cull-segment tests) justified by
   the change, not loosened past it; each new test fails without its fix (say how you checked, or that you did not).
4. **The tint and the metric**: the uniforms' layouts, `uLodIndex` for merged and surface levels, the raster's level;
   `freezeLevels` per camera, the metric's floor and control.
5. **What the design says and the code does not** (or the reverse).

**Where**: read the repository; run tests only if you need one to prove a finding (`pnpm test:unit <path>`, or
`pnpm test:native -- webgpu <file>` with a timeout of 120 s or more). Never touch the network. Never edit files.

**Report** (under 900 words): findings most severe first, each: severity (bug / risk / nit), file:line, the failure
(inputs → wrong output), a suggested fix; then what you checked and found sound.
