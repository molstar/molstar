# Lane TARGETS: a target's geometry replaced in place

**Model**: strong (the page store's update and the slot list's diff). **Base**: this slice's branch after slice-2's
merge. Branch `graphics/slice-3-targets`. TEXT runs beside you; no file is shared.

**Why**: slice-3, stage 1; [drafts/targets-in-place.md](../drafts/targets-in-place.md) T1–T2, Gate 0's questions 1–2.

**Read first**: the draft; [page-store](../../../design/page-store.md) › Decision; `packages/model/_spec/README.md`;
`model/particles/particle-slots.ts` (`create`, `getChanges`), `particle-list.ts` (`withTargets`, `withPoses`,
`isSamePoses`, `getMove`); `target/paged.ts` (`isSameTargets`, `update`, `getMember`, `placementOf`, `reaches`),
`gl/renderable/merged.ts` (`replaceGeometry`); every consumer of `ParticlePagesChange` (search the workspace).

**Items**, a commit at each:

1. **T1** (`@molstar/model`): `retargeted` in `ParticlePagesChange`, set by `create`. Proof: `particle-slots.test.ts`
   cases (withTargets retargeted, withPoses posed, new added/removed); fails on the parent. Every consumer of the type
   found and named in the report (each must ignore or take `retargeted`).
2. **T2** (`@molstar/graphics`): the store replaces changed members in place. Proof: `target-paged-retarget.test.ts`
   (quick): pages written 0, resets 0, `replaceGeometry` once, the object the same, the member's values the new
   target's; a target turned to another geometry resets; fails on the parent.
3. **The specs**: `packages/model/_spec/` (the slot list's changes: retargeted) and `particle-store.md` › Resets (what
   replaces in place). Proof: the sections.

**How**: **minimal code**: the slot-given-another-target path reused, not a second; **its performance representative**:
the counts (quick) and `itWithin` on a 2 M-particle synthetic store (heavy).

**Where**: a worktree on `graphics/slice-3-targets`. Touches `packages/model/src/model/particles/particle-slots.ts`,
`target/paged.ts`, the tests, the specs. Hot files never staged (the plan's list). Never touch the network.

**Checks**: `pnpm test:unit packages/model packages/graphics`; `pnpm test:heavy packages/graphics/src/repr/particles`;
the type check (`--force` once), lint, format, workspace, size and instance checks.

**Commit as you go.** **Stop when** green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; items with proofs; checks; the consumers of `ParticlePagesChange` and what
changes there; the changelog text; drift, gaps, followups.
