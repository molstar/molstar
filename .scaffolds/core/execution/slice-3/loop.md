# Loop: slice-3

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md)
and slice-2's as it stands (slice-1's fold-back B1–B8 and slice-2's eight); only what differs or must not be missed is here. Read this file and
[state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the designs the plan names, `repr`'s spec;
  `git log --oneline -20` on the integration branch.
- **The integration branch** is `claude/core-repr-needs-2-694a35`; a lane's branch is `core/<lane>` in `.claude/worktrees/core-<lane>`,
  made and installed by the orchestrator (`git worktree add -b core/<lane> .claude/worktrees/core-<lane>
  claude/core-repr-needs-2-694a35`, then `pnpm -C .claude/worktrees/core-<lane> install --prefer-offline --frozen-lockfile`).

## Lanes at once

Two where they do not overlap, never two in one file, never two in one section of a hot file (B7). A change the
orchestrator makes on the scaffold mid-lane reaches the lane by a merge of `claude/core-repr-needs-2-694a35` into its branch before its
fix round.

## Rules for this slice

- **A lane commits as it goes**, its own paths only (`git commit -- <paths>`); its first commit compiles its design's
  types.
- **Every lane is reviewed** by a second strong agent before its merge, with the code, not the lane's conclusions;
  the findings go back to the lane, each fixed with a test that fails on the fix's parent.
- **A proof is shown against its regression** (B2): a bound or a property test fails when what it guards is put in on
  purpose (a second copy for a copy count, a fix reverted for a sweep, a known-bad input for an oracle). The lane's
  report names the mutation and its failure; the review runs one.
- **A property test has a medium sweep** (B3): a quick representative and, in the same file, a medium sweep of at least
  100× its quick seeds. The review raises the seeds before signing off.
- **An oracle is independent of the code** (B4): a test's expected values come from another rule (exact arithmetic, a
  walk of both roots, raw bytes no encoder under test wrote). The review asks where each expectation comes from.
- **Identity is pinned**: the pinned hash test is never edited; a lane that needs a stored hash to move stops and
  asks.
- **Suites gain cases**: a value or op a lane adds is a conformance case in the same commit as its code.
- **Composers in the lane**: a lane that changes what a dependent package reads finds its sites by a search and moves
  them; the merge's checks run every dependent (B1).
- **The spec in the lane, rules and reasons only** (B5): the sections its design's `## In the specs` names, a rule and
  its reason; figures go in the test, history in the commit message, no composer's or language's name; a design's
  Configuration rows go into the spec's Configuration table in the same lane. The spec's Tests section is the
  orchestrator's (B7): the lane names its tests in its report.
- **Logs are the lane's own** (B8): a lane writes logs to files named for it, never a shared name in the scratchpad.
- **Measured before changed**: a lane on a path in the plan's Measurements measures the parent first and reports both.
- **No look, no mock, no novice pass**: nothing is drawn.
- **No network**: tests never reach it.

## Hot files (the orchestrator's only)

`packages/core/package.json` (exports), `scripts/workspace/inventory.json`, `pnpm-lock.yaml`, `.v6/changelogs/`, the
spec's Tests section, the conformance suites' case lists when two lanes add to one at once, this work folder.

## Checks

At each lane's end, each merge and each gate, from the repository root (`npx tsc -b --force` once at a lane's start):

```sh
pnpm test:unit                     # the whole workspace: everything depends on @molstar/core (B1)
pnpm test:medium
npx tsc -b
node scripts/workspace/assets.mjs  # before the workspace check, after a tsc-only build
pnpm lint
pnpm format:check
pnpm check:workspace
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core
```

A lane's edit loop runs `pnpm test:unit packages/core`. `pnpm test:heavy` (after `npx tsc -b`) where a lane touches a
Measurements row, one wide run at a time, nothing else running.

## Gates

Each stage gate: the checks above; the lanes' reviews closed; the spec read against the designs its lanes built, by a
fresh agent (B6), its stale design lines fixed by the orchestrator; the measurements of the stage's rows.

## Stop and ask the authors

- a stored hash or revision name that would move, beyond what Gate 0 agreed;
- an API the design does not name, or one it names that the code cannot hold;
- a dependent's behaviour that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-3/` gets the record only.
