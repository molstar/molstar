# Loop: slice-1

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md),
the first of this scaffold; only what differs or must not be missed is here. Read this file and [state.md](state.md)
before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the drafts or designs the plan names, `repr`'s spec;
  `git log --oneline -20` on the integration branch.
- **The integration branch** is `core/scaffold`, made from `master` after Gate 0; a lane's branch is `core/<lane>` in
  `.claude/worktrees/core-<lane>`, made and installed by the orchestrator (`git worktree add -b core/<lane>
  .claude/worktrees/core-<lane> core/scaffold`, then `pnpm -C .claude/worktrees/core-<lane> install --prefer-offline
  --frozen-lockfile`).

## Lanes at once

Two where they do not overlap, never two in one file (the plan's Order and parallelism says which). A change the
orchestrator makes on the scaffold mid-lane reaches the lane by a follow-up branch after its merge, never by a merge
into it.

## Rules for this slice

- **A lane commits as it goes**, its own paths only (`git commit -- <paths>`); its first commit compiles its draft's
  types.
- **Every lane is reviewed** by a second strong agent before its merge, with the code, not the lane's conclusions;
  the confirmed findings and the unverified ones go back together, the latter as "check and fix if real", each with a
  test that fails on the fix's parent.
- **Identity is pinned**: the pinned hash test is never edited; a lane that needs a stored hash to move stops and
  asks.
- **Suites gain cases**: a value or op a lane adds is a conformance case in the same commit as its code; a codec or
  op passes the whole suite before its merge.
- **Composers in the lane**: a lane that changes what Seq\*, Struct\*'s plugin, `@molstar/io` or `cli/seq-render`
  read lists their sites (a search) in its report and moves them; their tests at every merge.
- **The spec in the lane**: the sections its design's `## In the specs` names; the changelog entry added by the
  orchestrator at the merge.
- **Measured before changed**: a lane on a path in the plan's Measurements measures the parent first and reports both.
- **No look, no mock, no novice pass**: nothing is drawn.
- **No network**: tests never reach it; the CBOR tag block is checked in the registry by the orchestrator, not a lane.

## Checks

At each lane's end and each merge, from the repository root (`npx tsc -b --force` once at a lane's start):

```sh
pnpm test:unit packages/core packages/seq packages/struct packages/io cli/seq-render
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node scripts/workspace/check.mjs
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core
```

`pnpm test:heavy` (after `npx tsc -b`) where a lane touches a Measurements row, one wide run at a time.

## Stop and ask the authors

- a stored hash or revision name that would move, beyond what Gate 0 agreed;
- an API the design does not name, or one it names that the code cannot hold;
- a composer's behaviour that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-1/` gets the record only; slice-2's plan is drafted from the
definitions draft, `status.md`'s Next and the authors' word.
