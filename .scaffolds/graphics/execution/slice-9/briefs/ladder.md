# Lane LADDER: the levels by one rule, in both cullers

**Model**: strong (the cull in both backends, every kind's levels). **Base**: `claude/great-swartz-0a87de` at
`d3c34281f` or later (`git reset --hard claude/great-swartz-0a87de` first, then `git log --oneline -1`; stop
otherwise). Branch `lane/slice-9-ladder`. Nothing beside you: MAP follows you.

**Why**: Stage 2 (G36, G37). A level means "good at distance y" for any data: its boundaries come from two constants,
not a table a kind keeps. The author at Gate 0: "Accept all, 4 lanes" (questions 10, 11 and 14 as recommended: the
sphere defaults move to the ladder; meshes', tubes' and surfaces' levels made at the ladder's errors; off the store the
ladder's ranges, at most four).

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §1, §2 (the ladder: units, bands,
constants, a level picked once a copy from the invariant reach), §3's "The map by error" (a stage starts at the first
boundary past its error), §7 (off the store), Defaults; [survey.md](../survey.md) (where levels are decided today);
`packages/graphics/_spec/levels-of-detail.md`; the plan's Done-when for LADDER and its Measurements rows (the popping
metric, frame time, primitives).

**Items**, a commit at each:

1. **The baseline**: the popping metric (`getLevelChange`), frame time and primitives by kind on a camera path at the
   parent, on three scenes: a field of compact copies, the sheet beside compact targets (`webgpu-sheet-strides`), and
   a cartoon or surface target with levels. Recorded in the report and as a Dawn case's expected bounds. Proof: the
   figures.
2. **The ladder**: `y₀ = 2 r₀ / D`, `q = √5.505`, `L = 8`, `j = 0` under `y₀`, else `min(L − 1, 1 + floor(log_q(y /
   y₀)))`; one function on the CPU and its WGSL and GLSL twins, the same value at every boundary (a quick test over
   boundaries ± one ulp, all three agreeing; spread applied as now). Proof: the tests.
3. **Spheres on the ladder**: the sphere chain's levels start at the ladder's boundaries (`LodPixelChain` replaced: a
   stride starts at the first boundary past its error, `ε_i = 2 r₀ s_{i−1}`); still four levels and the store's member
   rows as now (MAP widens them). Both cullers (`paged-cull.wgsl.ts`, `cell-cull.wgsl.ts`), `copyLevel`, the CPU cull
   (`gl/renderable.ts`), the vertex stages. Proof: a quick test of each sphere level's start against the ladder;
   the changed expectations listed with why.
4. **Meshes, tubes, surfaces on the ladder** (question 14): their levels made at the ladder's errors (a simplifier's
   target `T · y_j`, surface grids `q` apart) so each starts on its boundary; no grid that a band skips. Proof: a quick
   test that each kind's level starts on a boundary; a test that no made level is never drawn.
5. **Off the store** (question 10): `LodView.getRange` from `y_j`, at most four ranges, a member's map clamped to its
   fourth stage, the last open; the ranges in the merge key. Proof: a quick test of the ranges and of two members of
   other maps in two objects.
6. **The measurement**: item 1's figures after; LADDER is done when the popping metric, frame time and primitives by
   kind are not above the parent's on each path. The images at the default pixel size with and without the levels'
   tint (`debugLevels`), near, mid and whole, before and after, saved to a folder named in the report. Proof: the Dawn
   case and the figures.
7. **The spec**: `packages/graphics/_spec/levels-of-detail.md`, the ladder (rules and reasons, no figures); the
   section numbers renumbered by the design's order (strides by dimension after the ladder), code citations updated.

**How**: minimal code; one source for the constants. Files within the module size: `merged.ts` (past its baseline),
`common.ts` (past its), `paged.ts` and `representation.ts` (over 1500) are red at the base: a lane that must grow one
splits it first, by what changes together, in a commit of its own that moves code only.

**Where**: a worktree on `lane/slice-9-ladder`. Touches `geo/geometry/lod-levels.ts`, the cullers' shaders and their
TS, `gl/renderable.ts`, `renderable/merged*.ts`, the vertex stages' level chunks, the meshes', tubes' and surfaces'
level makers, their tests, the spec. Out of scope: the member's row and stage table, more than four levels drawn (MAP),
size corrections (CORRECT), apps. Headers: every modified file gets `@author Alexander Rose
<alexander.rose@weirdbyte.de>` if missing and its copyright year to 2026. Hot files never staged: `pnpm-lock.yaml`,
`packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. Never touch the network.

**Checks**, each its own command:

- `npx tsc -b --force` once at the start, then `npx tsc -b`;
- `pnpm test:unit packages/graphics packages/plugin/headless packages/model`;
- `pnpm test:native -- medium packages/graphics/src/gl/_test`;
- `pnpm test:native -- webgpu` on your Dawn case and `packages/plugin/headless/src/_test/` `webgpu-paged-cull`,
  `webgpu-gpu-culling`, `webgpu-sphere-raster`, `webgpu-sphere-resolve`, `webgpu-level-change`,
  `webgpu-particle-target-levels`, `webgpu-surface-levels`, `webgpu-two-phase-culling`, `webgpu-sheet-strides`,
  `webgpu-particle-nested-far`, and every test whose file names `lod` or `levels` (a timeout of 120 s or more; read the
  exit code);
- `pnpm lint`, `pnpm format:check` on the files you changed;
- `node scripts/workspace/assets.mjs` then `pnpm check:workspace`;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/graphics` (four red at the base: none may grow).

**Commit as you go**; no Co-Authored-By trailer.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it), or the measurement is above the parent's on a path and a change within the
design does not bring it back (report the figures; don't tune the constants).

**Report** (under 900 words): commits; each item with its proof and its failure at the parent; each check with its
exit code and count; the figures before and after on each path; the images' folder; changed expectations and why; the
files split; drift and followups.

## After the author's answers

- The field path's 6 % (level 1 ending at 7.98/D): accepted; that bound no longer stops the lane.
- Fine bands under `y₀`: the ladder starts `F` (4) bands finer, the same `q`; levels counted from that start, sphere
  level `j` is ladder level `F + j`, spheres map the fine bands to stride 1. `F` and `L` constants given to the shaders,
  never written into a layout (design §2).
- Item 4 now: meshes', tubes' and surfaces' levels made at the ladder's errors, fine bands included, surface grids `q`
  apart; off the store an object stores its (at most four) ranges from the ladder, never a map (§7).
- A fourth scene: a non-managed structure (cartoon and surface of one large synthetic assembly, no page store): its
  popping, frame time and triangles against the parent, as the other three.
- The member row's two-word map is MAP's, not this lane's (§5).

## Fix round, after REVIEW-LADDER

The review's findings (`findings.md`, REVIEW-LADDER) and the author's answers ("3 % margin, near copies whole, run the
fix round"), a commit each, a test that fails without it:

1. **The map's margin** (design §3): a sphere level starts on the first boundary within 3 % past its error
   (`ε ≤ T · y_j (1 + 0.03)`), one constant. A Dawn scene at `d` 2.7 (and its quick twin of the ranges at `d` 2.2–2.9,
   2 and 1): at the parent's figures or better, a fiber still a boundary later.
2. **A budget's bias from level 1** (design §6): a copy at level 0 stays whole, splits and wants its leaves under any
   bias. A Dawn case: a copy filling the view under a tight budget drawn whole; far copies coarsened.
3. **Template copies measured**: a scene of template copies in the Dawn case (`countPrimitives` counts their coarse
   levels); against the parent. Their halvings at a fixed 4 px stay MAP's: say so in the spec.
4. **One ladder**: `y₀` from `LodNominalRadius` alone, an object's radius only in its errors; the store's `uLadderBase`
   then one value.
5. **The GLSL twin**: compiled in a native GL test against the CPU at every boundary, or the spec says WGSL only; the
   spec's "correctly rounded on every backend" true or gone.
6. **The frame-time bound**: the best of runs in `itWithin` (heavy), the medium case without the wall clock.
7. **The spec**: meshes', tubes' and surfaces' levels their own for now, set aside (not "would start at `y₀`").

The four scenes' figures again after; the checks as above.
