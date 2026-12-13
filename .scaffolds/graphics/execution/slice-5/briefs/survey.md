# Lane SURVEY: marking's edges as they stand

**Model**: strong (a pass's shaders read against images). **Base**: this slice's branch after slice-2's merge. Branch
`graphics/slice-5-survey`. Nothing beside you on the marking pass.

**Why**: slice-5, stage 0; the plan's Gate 0 question 1. A survey of what already works (loop, Design lanes).

**Read first**: [marking](../../../design/marking.md); `canvas3d/passes/marking.ts` whole (the depth-tested pass at
`:549`, the overlay's uniforms at `:313–332`), its WebGL and WGSL shaders, `packages/graphics/_spec/effects.md` section 1;
a Dawn case for the setup (`packages/plugin/headless/src/_test/webgpu-overlay.test.ts`).

**Items**, a commit at each:

1. **The cases drawn on Dawn**, as the pass stands: (a) a row of 5 touching spheres' objects (or instances of one), all
   marked; (b) one marked object behind two unmarked; (c) case (b) at `ghostEdgeStrength` 0, 0.3, 1; (d) case (a) with
   dimming. Proof: a medium test writing the images to its temporary folder (not asserted yet), the images attached to
   the report.
2. **The code behind each edge**: for each case, which pass and which test of the shader draws each visible edge (an
   edge between marked neighbours; the outline through neighbours at strength 0). Proof: the report's table, a line a
   case with file:line.

**Where**: a worktree on `graphics/slice-5-survey`. Touches a new test only. Hot files never staged. Never touch the
network.

**Checks**: the new test runs on Dawn (say whether it ran); lint and format.

**Stop when** both items are done, or Dawn is missing (report it), or a step is refused.

**Report** (under 500 words): the images; the table of edges and their code; what a design must decide.
