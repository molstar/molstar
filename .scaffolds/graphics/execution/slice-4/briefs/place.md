# Lane PLACE: a page store placed by the representation's transform

**Model**: strong (poses, the paged cull, bounds). **Base**: this slice's branch after slice-3's merge. Branch
`graphics/slice-4-place`. ZOOM and a canvas lane may run beside you; no file is shared.

**Why**: slice-4, stage 1; [drafts/options.md](../drafts/options.md) O1, Gate 0's question 1.

**Read first**: O1; [page-store](../../../design/page-store.md) › State; `target/representation.ts` (`setState`,
`applyState`), `target/paged.ts` (`setObjectBounds`, `applyState`), `repr/visual.ts` (`setTransform`,
`setPreviewTransform`), `gl/renderable/merged-paged-culler.ts` and how the paged cull reads poses; the sphere raster's
transforms (`gl/compute/sphere-raster.ts`).

**Items**, a commit at each:

1. **Where the transform goes**: every reader of the store's poses listed in the report (cull, sphere raster, bounds,
   picking's positions), and which composes `matrix`. No code.
2. **O1**: the store's object placed by the transform; its bounds transformed. Proof: `target-paged-transform.test.ts`
   (quick): bounds 2.69 r 7.8 → 26.9 r 78 under a scale of 10; a pick's slot unchanged; fails on the parent.
3. **The drawing case**: `webgpu-paged-transform.test.ts` (Dawn): the image of a store under a scale of 10 equals that
   of the same list with positions scaled (a pixel tolerance stated). Proof: the test, the images.
4. **The spec**: `particle-store.md` › State. Proof: the section.

**Where**: a worktree on `graphics/slice-4-place`. Touches `target/representation.ts`, `target/paged.ts`, the readers
item 1 names, the tests, the spec. Hot files never staged. Never touch the network.

**Checks**: `pnpm test:unit packages/graphics`; the Dawn case (say whether it ran); the type check, lint, format,
workspace, size and instance checks.

**Commit as you go.** **Stop when** green, or after item 1 if a reader cannot take the transform (report it), or the
same check failed twice, or a step is refused.

**Report** (under 400 words): commits; items with proofs; the readers; checks; the changelog text; drift, gaps,
followups.
