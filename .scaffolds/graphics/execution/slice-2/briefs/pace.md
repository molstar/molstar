# Lane PACE: the page store's first members and renderable paced

**Model**: strong (the store's update and the merged renderable). **Base**: this slice's branch after MARK's merge.
Branch `graphics/slice-2-pace`. Nothing beside you.

**Why**: slice-2, stage 1; [drafts/paced-members.md](../drafts/paced-members.md) P1–P2, Gate 0's question 3; P3 as GATE
1b agrees it (written here then).

**Read first**: the draft; [page-store](../../../design/page-store.md) › Members and the pool; `target/paged.ts`
(`update`, `getMember`, `createPool`), `target/common.ts` (`createTargetMember`), `gl/renderable/merged.ts`
(`MergedRenderable`), `gl/renderable/merged-paged-culler.ts`; how other visuals yield (`ctx.runtime.shouldUpdate`).

**Items**, a commit at each:

1. **P1**: a yield between new members. Proof: `paged-first-update.test.ts` (quick): a stub runtime counts at least 11
   updates in a first update of 12 targets; fails on the parent.
2. **P2**: the first renderable's spans measured on a synthetic 2 M-particle list (heavy lane, `UserTiming` spans), the
   numbers in the report; no code change past the spans.
3. **P3**: (written at GATE 1b.)

**How**: `gl/renderable/merged.ts` is at its size baseline: what P3 adds moves code out first.

**Where**: a worktree on `graphics/slice-2-pace`. Touches `target/paged.ts`, `target/common.ts`, at P3 the renderable's
files; the tests. Hot files never staged (the plan's list). Never touch the network.

**Checks**: `pnpm test:unit packages/graphics`; `pnpm test:heavy packages/graphics/src/repr/particles`; the type check,
lint, format, workspace, size and instance checks.

**Commit as you go.** **Stop when** green, after P2 (for GATE 1b), or the same check failed twice, or a step is refused.

**Report** (under 400 words): commits; items with proofs; the profile's spans; the changelog text; drift, gaps,
followups.
