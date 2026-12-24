# Lane REVIEW-STRIDES: a fresh review of STRIDES

**Model**: strong. **Base**: the branch `lane/slice-9-strides` at `408de865f` or later, against its parent
`321925043` (`git diff 321925043 lane/slice-9-strides`). Read only: no worktree, no branch, no commit, no edit.
Beside you: SPREAD-FIX in its own worktree (the cull; not your concern).

**Why**: every lane is reviewed by a fresh strong agent before it merges, given the diff and the design, not the
lane's conclusions.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3 (strides by dimension: the formula,
the table, the scale the stage's, level 0 always whole) and Defaults; `packages/graphics/_spec/levels-of-detail.md` as
the branch changes it (`git show lane/slice-9-strides:packages/graphics/_spec/levels-of-detail.md`); the diff.

**Items**:

1. **The formula**: strides and scales against the design's table and rule; level 0 stride 1 at every size factor and
   dimension; `d = 3` at size factor 1 today's chain exactly; nesting; the counts and ranges; a member capped by its
   count; bases between chain strides; non-integer `d`.
2. **The estimate**: its sampling, radii and fit on real layouts (a curved membrane, a fiber bundle, a sparse or
   clustered target, a target of a few thousand particles, coarse sites estimated on themselves); its time at load for
   many targets; the hook (`getLayoutDimension`, `getSitesDimension`): a given value wins; the WeakMap's key and when it
   is stale (sites changed in place).
3. **The path into the store**: where a member's dimension enters (`SphereSites.dimension`, the `Spheres` cell, the
   builder); every other caller of the changed functions keeps its behaviour (search them); merge keys and objects
   (two members of different `d` in one store: one object, or a split the design does not want); the sphere-mesh path's
   `stride^(1/d)`; structure targets unchanged.
4. **The tests**: each new test fails at the parent (say how you checked, or that you did not); the changed
   expectations (`spheres.test.ts`, `lod-levels.test.ts`) justified, not loosened past the change; the coverage test's
   measure (a projected footprint) able to fail; the Dawn case's claims.
5. **Item order**: a level keeps every stride-th item in the items' order; a lattice whose rows are a multiple of the
   stride draws lines. How likely in real packs (the particle pack writer's order, `cli/particle-pack`), and what a fix
   would be (a hashed or spatially stratified pick): severity and cost.
6. **What the design says and the code does not**, or the reverse; the spec's section numbering against the design.

**Where**: read the repository; run tests only to prove a finding (`pnpm test:unit <path>` in a checkout of the branch
is not available to you: use `git show` and reason, or say a test is needed). Never touch the network. Never edit.

**Report** (under 900 words): findings most severe first, each: severity (bug / risk / nit), file:line on the branch,
the failure (inputs → wrong output), a suggested fix; then what you checked and found sound.
