# Lane CANVAS: the canvas and its images as their settings say

**Model**: strong (the frame's passes). **Base**: the integration branch. Nothing else in `packages/graphics` beside
you; not the particle page store (`repr/particles/`), another work's.

**Read first**: this work's plan; the sources' rows G12–G17; `packages/graphics/_spec/README.md`, `effects.md`;
`packages/plugin/headless/src/screenshot.ts`.

**Items**, a commit each:

1. **The design's draft**: `drafts/canvas-images.md` in this work folder (the one file of it you write): the image pass,
   the overlay, the scale line as they stand, with these rules; under a page.
2. **G16**: `addCylinder` and its siblings of equal points add nothing. Proof: no vertex, no warning.
3. **G15**: `unit` on `ScaleLineParams`, `'auto'` by default. Proof: `formatLength` a case a unit; params migration and
   every caller that builds the props found.
4. **G12**: the overlay enabled by what it draws. Where its scene's visibility is synced against where the pass plan
   reads it, traced first. Proof: a pass plan with no more passes than without the object; a gizmo shown draws in its
   first frame.
5. **G14**: an opaque image by a field its geometry says; every maker of an `Image` found, each kept transparent unless
   its texels are known opaque. Proof: the renderable state a case each; drawing order with a transparent object behind
   on Dawn, if one existing case extends to it.
6. **G13**: the fixed clip copied to the image pass's camera, cleared when the canvas's is. Proof: one Dawn or headless
   case.
7. **G17**: the headless camera said; the marking passed. Proof: a marked structure's image differs from the unmarked.
8. **The spec**: the rules in `packages/graphics/_spec/`.

A Dawn case runs with `NODE_PATH` to the native cache the launch names; whether it ran is in the report.

**How**: read the plan's Gate 0 answers (its last lines) before the first item; reuse `@molstar/core`'s helpers before
writing one; files within §module-size; every new test fails on the item's parent; no host of the package named in code,
comments, tests, specs or commit messages, and no scaffold path or `§` id in code; a spec line is a rule and its reason.

**Where**: the worktree the launch names, on its branch; write nowhere else but your own temporary space. Headers: the
Mol\* header with 2026 and `@author David Sehnal <david.sehnal@gmail.com>` after the existing ones. Hot files never
staged: the lockfile, manifests (one needed is named in the report), `.v6/changelogs/`, `TODO.md`, the work folders. Never touch the network.

**Checks**, each through the lock the launch names, its exit code read: the touched folders' tests (`vitest run
<folders>`), the consumers' tests, `npx tsc -b` once at the end, `pnpm lint`, `pnpm format:check`. Not the whole quick
lane.

**Stop when** the checks are green, or one failed twice after a fix, or a step is refused.

**Report** (under 500 words): commits; each item with its proof and its failure on the parent; checks with exit codes and
counts; consumers whose behaviour changed; changed expectations with why; what you left out; drift and followups; the
changelog bullets.
