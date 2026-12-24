# Lane REPRO-SETTLE: a view settles to one picture

**Model**: strong (a cause in the cull, the occluder or the budget, unknown). **Base**: `claude/great-swartz-0a87de` at
`321925043` or later (`git reset --hard claude/great-swartz-0a87de` first, then `git log --oneline -1`; stop
otherwise). Branch `lane/slice-9-repro-settle`. Beside you: REVIEW-AHEAD, read only.

**Why**: REPRO's second half (G42). Seen in use: a large membrane drawn on about half the opens of one view, missing on
the others; the previous frame's occlusion suspected. Not reproduced in a viewer by hand (four opens alike). The design
(§6): settled is every wanted stage made; the budget may delay a stage, never decide what a settled view shows.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §6 (Settled, the anchor);
`packages/graphics/_spec/levels-of-detail.md` §1 and §5, `particle-store.md` (the cull, occlusion, the budget),
`sphere-raster.md`; the Hi-Z and two-phase tests (`plugin/headless/src/_test/webgpu-hi-z.test.ts`,
`webgpu-two-phase-culling.test.ts`) for their setups.

**Items**, a commit at each:

1. **A failing test**: one view reached twice by different camera paths (from far and from near; after a turn; with
   the occlusion on), or opened twice, settles to different images. A synthetic scene, no file outside the repository:
   a large sheet of copies (the page store, a slot list with pages) around compact targets, the sheet partly behind
   them. Vary what a hand test could not: the memory budget near its limit, pages arriving over frames, the order of
   wants. Proof: the Dawn test, failing at the base, its images' difference named.
2. **The cause**, from the failing test: file:line and why. If it is small and in the levels, the cull or the occluder:
   the fix, the test passing, and failing with the fix reverted. Else a drift note in the report (the cause, the parts
   it touches, a proposed fix) and stop at the test.
3. **If no path reproduces it** after the variations above: stop; report each variation tried and its result, so the
   author can say what the in-use case had that these lack. A test that passes at the base is not committed.

**How**: minimal code; the test in `plugin/headless/src/_test/` beside the Hi-Z tests, its lane by the repository's
rule (a Dawn test of several images is medium, its file keeping a quick representative if it has one).

**Where**: a worktree on `lane/slice-9-repro-settle`. Touches the test file and, for a fix, the code it names; out of
scope: the ladder, stages, strides. Headers: every modified file gets `@author Alexander Rose
<alexander.rose@weirdbyte.de>` if missing and its copyright year to 2026. Hot files never staged: `pnpm-lock.yaml`,
`packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`, `.scaffolds/`. Never touch the network.

**Checks**, each its own command:

- `npx tsc -b --force` once at the start, then `npx tsc -b`;
- `pnpm test:unit packages/graphics packages/plugin/headless`;
- `pnpm test:native -- webgpu <your test file> packages/plugin/headless/src/_test/webgpu-hi-z.test.ts
  packages/plugin/headless/src/_test/webgpu-two-phase-culling.test.ts packages/plugin/headless/src/_test/webgpu-paged-cull.test.ts`
  (a timeout of 120 s or more; read the exit code);
- `pnpm lint`, `pnpm format:check` on the files you changed.

Already red at the base: the file-size check (`merged.ts`, `common.ts`, `paged.ts`, `representation.ts`): don't grow
them; a fix that must, say so.

**Commit as you go**; no Co-Authored-By trailer.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof; each check with its exit code and test count; changed
expectations and why; the variations tried; drift and followups; what to look at.
