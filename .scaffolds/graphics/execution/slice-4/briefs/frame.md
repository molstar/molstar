# Lane FRAME: a value written in frameStarted drawn that frame

**Model**: strong (the canvas's frame loop). **Base**: this slice's branch after PICKS's merge. Branch
`graphics/slice-4-frame`. Nothing else on `canvas3d.ts` beside you.

**Why**: slice-4, stage 1; [drafts/options.md](../drafts/options.md) O4, Gate 0's question 5.

**Read first**: O4; `canvas3d/canvas3d.ts`: the frame loop (`tick`, `draw`, `frameStarted`'s emission, `commit`,
`commitScene`, `update`, `busy`, `forceDrawAfterAllCommited`); its tests of frames under a fake clock.

**Items**, a commit at each:

1. **The trace**: a quick test that writes a value by `update` in `frameStarted` each frame for 5 frames, then stops,
   and counts the draws after the last write (3 on the parent, as measured); the frame's order in the report. Proof:
   the test, red on the parent by its count.
2. **O4**: the rule as Gate 0 answered. Proof: the same test green (0 draws forced after the last write; the value
   drawn in its frame: the draw's values read in the test).
3. **The spec**: `packages/graphics/_spec/README.md` or a new canvas section, the rule and its reason. Proof: the
   section.

**How**: `canvas3d.ts` is at its size baseline (3056 lines): what is added moves code out first.

**Where**: a worktree on `graphics/slice-4-frame`. Touches `canvas3d.ts` and what it moves out, the test, the spec. Hot
files never staged. Never touch the network.

**Checks**: `pnpm test:unit packages/graphics`; `pnpm test:medium packages/graphics/src/canvas3d` (whole sessions);
the type check, lint, format, workspace, size and instance checks.

**Commit as you go.** **Stop when** green, or after item 1 if the frames go elsewhere than the draft says (report it), or
the same check failed twice, or a step is refused.

**Report** (under 400 words): commits; items with proofs; the trace; checks; the changelog text; drift, gaps, followups.
