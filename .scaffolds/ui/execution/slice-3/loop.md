# Loop: slice-3

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md)
with slice-1's and slice-2's fold-backs in it; only what differs or must not be missed is here. Read this file and
[state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the menus and selection design
  (`../../design/menus-and-selection.md`) and the keys design (`../../design/keys.md`); `git log --oneline -20
  ui/scaffold`.
- **The integration branch** is `ui/scaffold`; a lane's branch is `ui/<lane>` in `.claude/worktrees/ui-<lane>`, made
  and installed by the orchestrator (`git worktree add -b ui/<lane> .claude/worktrees/ui-<lane> ui/scaffold`, then
  `pnpm -C .claude/worktrees/ui-<lane> install --prefer-offline --frozen-lockfile`).

## Lanes at once

Three where they do not overlap, never two in one file (the plan's Order and parallelism says which). A change the
orchestrator makes on the scaffold mid-lane reaches the lane by a follow-up branch after its merge, never by a merge
into it.

## Rules for this slice

- **A lane commits as it goes**, its own paths only (`git commit -- <paths>`).
- **Every behaviour lane is reviewed** by a second agent before its merge; the confirmed findings and the unverified
  ones go back together, the latter as "check and fix if real", each with a test.
- **Struct\* keeps its behaviour across a move**: STRUCT's first commit is its before-tests, passing on the parent.
- **Struct\* and Seq\* move in the lane** that changes what they compose; their tests at every merge.
- **The specs in the lane**: the sections the designs' `## In the specs` name; the changelog entry added by the
  orchestrator at the merge.
- **The mocks are references**: lanes read `mocks/keys/` and `mocks/selection/` and their twins as the behaviour to
  match, never import from them; KEYS deletes the keys mock, BAR the selection mock, each after its twins are ported.
- **The look uses the controls**, in Storybook and inside Struct\*'s viewer, at 1440 and 800, light and dark; a story's
  controls through the real keymap. The orchestrator plays the parts inside the viewer before each gate's sheet.
- **A look correction takes the narrowest token**; a shared token changes only with its uses listed.
- **A lane that stops without a report**: the orchestrator reads its worktree before resending.
- **Nothing app-shaped in the package**.

## Checks

At each lane's end and each merge, from the repository root (`npx tsc -b --force` once at a lane's start):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
```

`pnpm -C packages/ui test:perf` and `size` when a lane adds a perf case or grows a bundle, alone; every row past its
baseline named in the report.

## Stop and ask the authors

- an API the design does not name, or one it names that the code cannot hold;
- a Struct\* or Seq\* behaviour or look that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-3/` gets the record only; the next plan is slice-4's
(components).
