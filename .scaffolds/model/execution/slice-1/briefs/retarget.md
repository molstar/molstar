# Lane RETARGET: a page given other targets is retargeted

**Model**: strong (a version's change, read by the page store). **Base**: the integration branch at the orchestrator's
head. Run in place by the orchestrator (`loop.md`). Nothing beside it in `packages/model`.

**Why**: slice-1, stage 1; [drafts/retargeted-pages.md](../drafts/retargeted-pages.md) R1–R3, Gate 0's questions 1–2.

**Read first**: the draft whole; [slot-lists](../../../design/slot-lists.md); `packages/model/_spec/model.md` §5;
`model/particles/particle-slots.ts` (`create`, `getChanges`, `ParticlePagesChange`), `particle-list.ts` (`withTargets`,
`withPoses`, `isSamePoses`, `getMove`); its consumer `graphics/.../target/paged.ts` (`update`).

**Items**, a commit at each:

1. **R1**: `retargeted` set by `create`, each row of the draft's table a case. Proof: `particle-slots.test.ts`; the
   `withTargets` case fails on the parent.
2. **R2**: the consumer reads it (no page written for a retargeted page). Proof: the graphics particle tests green; a
   case in `target-paged-dispose.test.ts`' file or its own showing a retargeted page writes no page.
3. **R3**: the spec's classes. Proof: the section; the design's row resolves.

**Checks**: `pnpm test:unit packages/model packages/graphics`; the whole quick lane at the gate; tsc, lint, format,
workspace; the instance's checks.

**Report** (under 300 words): commits; items with proofs; the consumers; the changelog text.
