# Loop: slice-2

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md)
with slice-1's fold-back in it (B1–B6); only what differs or must not be missed is here. Read this file and
[state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the shell design (`../../design/shell.md`, D1, D3,
  D4, D6, D8–D10) and docking's band target; `git log --oneline -20 ui/scaffold`.
- **The integration branch** is `ui/scaffold`; a lane's branch is `ui/<lane>` in `.claude/worktrees/ui-<lane>`, made
  and installed by the orchestrator (`git worktree add -b ui/<lane> .claude/worktrees/ui-<lane> ui/scaffold`, then
  `pnpm -C .claude/worktrees/ui-<lane> install --prefer-offline --frozen-lockfile`).

## Lanes at once

Three where they do not overlap, never two in one file (the plan's Order and parallelism says which pairs).

## Rules for this slice

- **A lane commits as it goes**, its own paths only (`git commit -- <paths>`); a conflicting merge is aborted and the
  lane merges `ui/scaffold` in.
- **Every behaviour lane is reviewed** by a second agent before its merge (B1); a short lane is read by the
  orchestrator.
- **Struct\* and Seq\* move in the lane** that changes what they compose; their tests at every merge.
- **The specs in the lane**: shell › 2, 2.1 and stage › 2, 3.2 as the design's `## In the specs` names; the changelog
  entry added by the orchestrator at the merge.
- **The mocks are references**: lanes read `mocks/shell/` and `mocks/bands/` and their twins as the behaviour to match,
  never import from them; BANDS deletes the bands mock, CARRIED the shell mock, each after its twins are ported.
- **The look uses the controls**: each look item names its gestures, played in Storybook and the struct-viewer app, at
  1440 and 800, light and dark; a story's controls through the real keymap (B6).
- **A lane that stops without a report**: the orchestrator reads its worktree before resending.
- **Nothing app-shaped in the package**.

## Checks

At each lane's end and each merge, from the repository root (`npx tsc -b --force` once at a lane's start, B3):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
```

`pnpm -C packages/ui test:perf` and `size` when a lane touches the drag, the stage or grows the shell, alone.

## Stop and ask the authors

- an API the design does not name, or one it names that the code cannot hold;
- a Struct\* or Seq\* look that changes where no design says;
- a check loosened, a test deleted without its equivalent;
- the default docking (GATE 2).

## Finalize

As the method's: the work folder stays; `records/slice-2/` gets the record only; the next plan is slice-3's (menus,
selection, keys).
