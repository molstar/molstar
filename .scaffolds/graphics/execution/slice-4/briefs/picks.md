# Lane PICKS: the canvas's interaction picks optional

**Model**: fast (a param and two events). **Base**: this slice's branch at the orchestrator's head. Branch
`graphics/slice-4-picks`. FRAME runs after you (both may touch `canvas3d.ts`).

**Why**: slice-4, stage 1; [drafts/options.md](../drafts/options.md) O2, Gate 0's questions 2–3.

**Read first**: O2; [interaction-picks](../../../design/interaction-picks.md); `canvas3d/helper/interaction-events.ts`
whole; where `canvas3d.ts` makes the helper and passes its props; every subscriber of the hover and click events in the
workspace (search `interaction.hover`, `interaction.click`).

**Items**, a commit at each:

1. **The switch**: `picking: 'off'`: no identify on a move or a click, the events with `EmptyLoci`. Proof:
   `interaction-picks.test.ts` (quick): a spy on the identify functions, 0 calls off, as today on; fails on the parent.
2. **The id**: `pickingId` on hover and click where a pick made the loci. Proof: a case in the same test.
3. **The spec**: `packages/graphics/_spec/interaction.md` › Picks. Proof: the section.

**How**: `canvas3d.ts` is at its size baseline (3056 lines): no growth.

**Where**: a worktree on `graphics/slice-4-picks`. Touches `interaction-events.ts`, `canvas3d.ts` if the param needs
passing, the test, the spec. Hot files never staged. Never touch the network.

**Checks**: `pnpm test:unit packages/graphics/src/canvas3d`; the type check, lint, format, workspace, size and instance
checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 300 words): commits; items with proofs; checks; the events' subscribers and whether they change; the
changelog text; drift, gaps, followups.
