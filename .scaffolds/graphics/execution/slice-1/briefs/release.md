# Lane RELEASE: a page store disposes the object it drops

**Model**: strong (the page store and a GPU pass's lifetime). **Base**: this slice's branch at the orchestrator's head
(`git reset --hard <slice branch>` first, then `git log --oneline -1` shows the scaffold's commit or later; stop
otherwise). Branch `graphics/slice-1-release`. Nothing beside you.

**Why**: slice-1, stage 1; [drafts/dispose-on-drop.md](../drafts/dispose-on-drop.md) D1 and D2 as Gate 0 answered them.

**Read first**: the draft whole (it is the rule; this brief does not restate it); the designs
[page-store](../../../design/page-store.md) › Decision and [sphere-raster](../../../design/sphere-raster.md) › Decision;
`repr/particles/representation/target/paged.ts` (`reset`, `createPool`, `update`), `particles/visual.ts` (`destroy`),
`gl/compute/sphere-raster-pass.ts` (`prepare`, `destroy`), `gl/compute/sphere-raster.ts` (`release`, `destroyKernels`);
`packages/plugin/headless/src/_test/webgpu-paged-cull.test.ts` and `webgpu-module.ts` (how a Dawn case is set up); the
manifest's §graphics-counted-resources and its drawing line.

**Items**, a commit at each:

1. **D1**: `reset()` and `createPool` mark the object they drop disposed. Proof: `target-paged-dispose.test.ts` (quick):
   a changed target of a known id resets and the previous object is disposed; a page added does not dispose it; both
   fail on the parent where they should.
2. **The count on Dawn**: `webgpu-paged-reset.test.ts` (medium, `describe.skipIf(!WebGPU.module)`): spy the device's
   `createBuffer` and the buffers' `destroy`; two slot lists drawn in turn on one canvas, three cycles; storage buffers
   alive after cycle 3 equal those after cycle 1. Proof: the test, failing on the parent by 4 a cycle (name the labels
   left in the failure message).
3. **D2**: as Gate 0 answered (recommended: the debug-mode log only). Proof: a quick test of the log with a stub
   renderable, or the item cut by the gate.
4. **The specs**: `packages/graphics/_spec/particle-store.md` (Resets: the rule) and `sphere-raster.md` (Kernels), each
   a rule and its reason, linked from `_spec/README.md`'s table; a code comment at `reset` cites `particle-store.md`,
   its section. Proof: the files; `designs-in-specs` with the two designs out of `pending` (the orchestrator edits the
   JSON).

**How**:
- **minimal code**: the flag at the two drops; no new lifetime API.
- **its performance representative**: none (no frame path changes).

**Where**: a worktree on `graphics/slice-1-release`. Touches `target/paged.ts`, the new tests, the two spec files,
`_spec/README.md`. Headers: the root rule. Hot files never staged: the lockfile, manifests, `.v6/changelogs/`, the TODO,
the work folder. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command:

- `pnpm test:unit packages/graphics/src/repr/particles` and `pnpm test:unit packages/plugin/headless` (quick).
- `pnpm test:medium packages/plugin/headless/src/_test/webgpu-paged-reset.test.ts` with Dawn (skips
  without it: say whether it ran).
- `npx tsc -b --force` once, then `npx tsc -b`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`.
- The instance's checks (`../../../AGENTS.md`, Checks).

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof; each check with its exit code and test count; the
Dawn case's counts before and after; whether Dawn ran; the changelog text (an entry file for `.v6/changelogs/`, the
orchestrator adds it); drift, gaps and followups.
