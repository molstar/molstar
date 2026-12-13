# Lane SPHERE: a Ritter mode of the boundary helper

**Model**: fast (one function, property-tested). **Base**: this slice's branch at the orchestrator's head. Branch
`core/slice-5-sphere`. BYTES and INPUT run beside you; no file is shared.

**Why**: slice-5, stage 1; [drafts/outside-repr.md](../drafts/outside-repr.md) B1, Gate 0's question 1.

**Read first**: B1; `math/geometry/primitives/sphere3d.ts`, `boundary-helper.ts`, `boundary.ts`, `common.ts`
(`PositionData`); `math/geometry/_test/boundary.test.ts`.

**Items**, a commit at each:

1. **B1**: the `'ritter'` mode of `BoundaryHelper`. Proof: `boundary-helper-ritter.test.ts` (quick): containment over seeded clouds (box, slab, ball,
   one point, collinear, duplicates, with and without radii); the radius within 20 % of `BoundaryHelper('98')`'s.
2. **The rate**: `itWithin` at 100 k positions under 2 ms (heavy). Proof: the bound and its figure.

**Where**: a worktree on `core/slice-5-sphere`. Touches `boundary-helper.ts`, the test. Hot files never staged. Never touch the
network.

**Checks**: `pnpm test:unit packages/core/src/math`; `pnpm test:heavy packages/core/src/math/geometry`; the type check,
lint, format, workspace and instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice, or a step is refused.

**Report** (under 300 words): commits; items with proofs; the figures; the changelog text; followups.
