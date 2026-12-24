# Lane STRIDES: sphere strides by a target's dimension, on the four levels

**Model**: strong (the levels' core). **Base**: `claude/great-swartz-0a87de` at `321925043` or later (`git reset --hard
claude/great-swartz-0a87de` first, then `git log --oneline -1`; stop otherwise). Branch `lane/slice-9-strides`.
Beside you: REVIEW-AHEAD (read only) and REPRO-SETTLE (a test beside the Hi-Z tests, maybe a fix in the cull or the
occluder): never edit the cull's shaders (`paged-cull.wgsl.ts`, `cell-cull.wgsl.ts`) or the CPU cull in
`gl/renderable.ts`; if you need to, stop and report.

**Why**: Stage 1 (G36). A sheet and compact targets in one store draw at different strides at one distance, so a
sheet needs no second store: today one chain (strides 1, 10, 100, 1000) overcovers a compact target and leaves holes
in a sheet. The author at Gate 0: the dimension given by the data first, estimated where not; and (after Gate 0)
"Start on the estimate": this lane builds the estimate and the hook a given value plugs into; the data's field is
later work in `@molstar/model`.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3 (strides by dimension, the table,
the radius scale the stage's) and Defaults; [survey.md](../survey.md) §2 (the `base` path, `getLodLevelsValue`,
`LodPixelChain`, templates' `8^L` with an area scale); `packages/graphics/_spec/levels-of-detail.md`;
`geo/geometry/lod-levels.ts`; `repr/particles/representation/target/` (where a target's levels and coarse sites are
made); the plan's Done-when for STRIDES and its Measurements row.

**Items**, a commit at each:

1. **The strides and scales by dimension**: `k_i = round(σ_i^d / sizeFactor^d)`, `σ_i = 10^(i/3)`, nested
   (`getNestedStrides`' order), `s_i = o_i · k_i^(1/d)` with `o_i` 1, 1, 1.19, 2.02; on the four levels and the shared
   ranges (no ladder yet). Proof: quick tests: compact `d = 3` gives today's chain exactly at size factor 1 (strides
   and scales against `getLodLevelsValue` now); the design's table for `d` = 2.5, 2, 1; `s^d / k = o^d` as a unit test
   of the formula alone; non-integer `d`.
2. **A target's dimension, estimated**: once a target, from a sample of its particles (neighbour counts by radius, the
   slope of log count against log radius over the radii a target's spacing spans), clamped to [1, 3]; a function taking
   an optional given `d` that wins over the estimate (the hook; nothing gives one yet). Proof: quick tests on a lattice
   line, sheet and cube, a disordered sheet (jittered), a thin shell (a sphere's surface: 2), a small target (too few
   particles: 3), each within ±0.2.
3. **A member's own strides on the store's shared ranges**: the `base` path coarse sites take carries a member's
   stride, scale and count by its `d`; a sheet and a compact target in one store at one distance draw different
   strides. Proof: a test (quick where it can; one Dawn case at most) naming each member's stride at levels 1–3.
4. **Coverage**: the share of a sheet's level-0 projected footprint covered by its spheres' projected discs at levels
   1–3, at least 99 %, on a lattice sheet and a disordered one (a CPU grid, quick); the same test at the old chain
   (`d = 3` on a sheet) below 99 %, so it fails without the change. Proof: the test, its figures in the report.
5. **The images and the measurement**: a scene of a large sheet beside compact targets, whole and near, with the
   levels' tint (`debugLevels`) and without; the popping metric on a dolly (`getLevelChange`) before and after; frame
   time and primitives by kind before and after. Write the scene and its command (a Dawn case or a script under the
   repository, no file outside it). Find where a host builds a second store for sheets: name it in the report (file,
   how), don't change it; its removal is the host's followup.
6. **The spec**: `packages/graphics/_spec/levels-of-detail.md`, a section "Strides by dimension" (rules and reasons
   only, no figures, no history): the formula, the estimate and its hook, the scale the stage's.

**How**: minimal code, reuse `getNestedStrides`, `getLodLevelsValue`'s helpers and `@molstar/core` (`math/`,
`data/util/`) before writing new ones; the estimate on a fixed sample size (a budgeted path at load: its time in the
report for a target of a million particles). Files within the module size: `common.ts`, `paged.ts` and
`representation.ts` are already over: a new module for the dimension estimate; don't grow those three.

**Where**: a worktree on `lane/slice-9-strides`. Touches `geo/geometry/lod-levels.ts`, `repr/particles/` (target levels
and sites), new modules beside them, their tests, the spec section. Out of scope: the ladder, stages, the cull's
shaders, templates' coarse levels (LADDER and MAP), apps. Headers: every modified file gets `@author Alexander Rose
<alexander.rose@weirdbyte.de>` if missing and its copyright year to 2026. Hot files never staged: `pnpm-lock.yaml`,
`packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. Never touch the network.

**Checks**, each its own command:

- `npx tsc -b --force` once at the start, then `npx tsc -b`;
- `pnpm test:unit packages/graphics packages/plugin/headless`;
- `pnpm test:native -- webgpu` on your Dawn case and `packages/plugin/headless/src/_test/webgpu-particle-target-levels.test.ts`,
  `webgpu-paged-cull.test.ts`, `webgpu-level-change.test.ts` (a timeout of 120 s or more; read the exit code);
- `pnpm test:native -- medium packages/graphics/src/gl/_test`;
- `pnpm lint`, `pnpm format:check` on the files you changed;
- `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/graphics` (already red at the base for four
  files: none of yours may join them).

**Commit as you go**; no Co-Authored-By trailer.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 900 words): commits; each item with its proof; each check with its exit code and test count; the
figures (coverage, the estimate's time, frame time, primitives, the metric); changed expectations and why; the host's
second store; drift and followups; what to look at.
