# Lane TEXT: text sized in screen pixels

**Model**: strong (two shaders and their bounds). **Base**: this slice's branch at the orchestrator's head. Branch
`graphics/slice-3-text`. TARGETS runs beside you; no file is shared.

**Why**: slice-3, stage 1; [drafts/text-screen-size.md](../drafts/text-screen-size.md) X1–X3, Gate 0's questions 3–4.

**Read first**: the draft; [text](../../../design/text.md); `geo/geometry/text/text.ts` (params, values, update),
`gl/webgl/shader/text.vert.ts`, `gl/webgpu/shader/text.wgsl.ts`, `gl/renderable/text.ts`, `geo/geometry/mesh/mesh.ts`
(`screenSize`), the mesh's `uScreenSize` in `gl/webgl/shader/chunks/assign-position.glsl.ts` and
`gl/webgpu/shader/mesh.wgsl.ts`, `canvas3d/helper/overlay-helper.ts`; a Dawn case
(`packages/plugin/headless/src/_test/webgpu-overlay.test.ts`) and the native GL suite (`pnpm test:native`).

**Items**, a commit at each:

1. **X1**: the param, its value, its update. Proof: a quick values test; fails on the parent.
2. **X2**: both shaders. Proof: the shader tests compile both; a quick test of the scale formula against the mesh's (a
   shared helper if the mesh's is in TypeScript).
3. **X3**: bounds as Gate 0 answered. Proof: a quick test of the sphere at the near distance.
4. **The drawing cases**: `webgpu-text-screen-size.test.ts` (Dawn, medium) and its native GL twin: the label's height in
   pixels at d and 2d. Proof: both, the images attached to the report.
5. **The spec**: `packages/graphics/_spec/text.md` › Sizes. Proof: the section.

**How**: **two consumers**: the mesh and the text share the scale's formula where it is code; **the narrowest token**:
no default changes.

**Where**: a worktree on `graphics/slice-3-text`. Touches the text geometry, renderable and shaders, the overlay helper
where X3 needs it, the tests, the spec. Hot files never staged (the plan's list). Never touch the network.

**Checks**: `pnpm test:unit packages/graphics`; `pnpm test:medium packages/plugin/headless/src/_test/webgpu-text-screen-size.test.ts`
(say whether Dawn ran); `pnpm test:native -- medium` for the GL case; the type check, lint, format, workspace, size and
instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; items with proofs; checks; the images; the changelog text; drift, gaps,
followups.
