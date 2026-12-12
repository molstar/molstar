# Lane ZOOM: the trackball zooms about the pointer

**Model**: fast (one control, a formula). **Base**: this slice's branch at the orchestrator's head. Branch
`graphics/slice-4-zoom`. Others may run beside you; no file is shared.

**Why**: slice-4, stage 1; [drafts/options.md](../drafts/options.md) O3, Gate 0's question 4.

**Read first**: O3; [trackball](../../../design/trackball.md); `canvas3d/controls/trackball.ts` (`zoomCamera`,
`onWheel`, `onPinch`, `getMouseOnScreen`, the distance clamps); `canvas3d/camera.ts` (`getRay`).

**Items**, a commit at each:

1. **O3**: `zoomAbout` and the target's move. Proof: `trackball-zoom-pointer.test.ts` (quick): the world point under the
   pointer projects to the same pixel (±0.5) after a wheel tick, perspective and orthographic; `'target'` unchanged
   (the eye's direction and target the same as the parent's); fails on the parent.
2. **The pinch**: the same about the pinch's centre. Proof: a case in the same test.
3. **The spec**: `packages/graphics/_spec/controls.md` › Zoom. Proof: the section.

**Where**: a worktree on `graphics/slice-4-zoom`. Touches `trackball.ts`, its test, the spec. Hot files never staged.
Never touch the network.

**Checks**: `pnpm test:unit packages/graphics/src/canvas3d`; the type check, lint, format, workspace and instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 300 words): commits; items with proofs; checks; the changelog text; drift, gaps, followups.
