# Lane CORRECT: size corrections by stage

**Model**: strong. **Base**: `claude/great-swartz-0a87de` at `6b6efbc90` or later (`git reset --hard
claude/great-swartz-0a87de`, then `git log --oneline -1`). Branch `lane/slice-9-correct`. The lighter loop applies
([loop.md](../loop.md)): pick and measure numbers yourself, report trade-offs instead of stopping.

**Why**: a coarse stage must keep its apparent size: a sheet's spheres, a surface's volume, a tube's width.

**Read**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3 (a level's factor, size corrections,
the corrected reach) and §5 (the stage row's scale, reach, largest sphere); Gate 0's question 12 in
[plan.md](../plan.md).

**Items**, a commit each with a test that fails without it:

1. **Sphere scale by stage, a level's factor smooth**: the scale is the stage's; a level's own factor a multiplier
   interpolated in log distance between levels' midpoints, so a size steps only where the stage changes. Both
   backends, the store and the merged objects.
2. **Surfaces**: a coarse level offset along its normals, `(V_finest − V_i) / A_i` measured when made, `α · grid`
   where not; its kernel widened with the grid. Quick test: a coarse surface's projected area within 5 % of the
   finest.
3. **Tubes**: the width scale `1 / cos(π / n)`.
4. **The corrected reach**: the stage row's reach and largest sphere at the factor's largest over the stage; the
   frustum, the clips (`clipSphereClass`) and the raster's size test read it (the Hi-Z test is EXTRAS').
5. **The measurement**: popping, primitives and frame time on the six `webgpu-ladder` scenes against the base (Dawn
   runs on the GPU now: real timings), images tinted and not; a scene with a surface far.
6. **The spec**: `levels-of-detail.md`, rules and reasons.

**Where**: a worktree on `lane/slice-9-correct`; the sphere vertex stages and raster, the cull's reach, surface and
tube level makers, their tests. Meshes', tubes' and surfaces' boundaries stay their own. Headers: `@author Alexander
Rose <alexander.rose@weirdbyte.de>` if missing, year 2026. Never stage `pnpm-lock.yaml`, `packages/*/package.json`,
`.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. No network. A file over its size: split it first, a move-only
commit.

**Checks**: only what your changes reach (`tsc -b`, the quick lane of touched packages, the Dawn and GL suites they
exercise, lint and format on your files).

**Stop only** for a copy missing at a distance, a public API, a loosened check, or a refused step.

**Report** (under 500 words): commits; each item's proof and its failure without; checks with exit codes; figures
before and after; the images' folder; trade-offs with a recommendation.
