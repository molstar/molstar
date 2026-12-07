# Loop: slice-1

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md),
the first slice of this scaffold; only what differs or must not be missed is here. Read this file and
[state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the two designs (`../../design/docking.md`,
  `../../design/shell.md`); `git log --oneline -20 ui/scaffold`.
- **The integration branch** is `ui/scaffold`; a lane's branch is `ui/<lane>` in `.claude/worktrees/ui-<lane>`, made
  and installed by the orchestrator (`git worktree add -b ui/<lane> .claude/worktrees/ui-<lane> ui/scaffold`, then
  `pnpm -C .claude/worktrees/ui-<lane> install --prefer-offline --frozen-lockfile`).

## Lanes at once

**Three lanes at once where they do not overlap** (the authors, 2026-12-05: "you can run all 3 if they don't oveerlap"), never two in one file (a file two lanes touch: one moves code out, the other adds; the brief says which); SPLIT, BUGS and LAYOUT ran alone.

## Rules for this slice

- **A lane commits as it goes**, its own paths only (`git commit -- <paths>`); a conflicting merge is aborted and the
  lane merges `ui/scaffold` in.
- **Struct\* and Seq\* move in the lane** that changes what they compose; their tests at every merge.
- **The specs in the lane**: the shell's `_spec` sections a lane's design rows name are written by that lane; the
  changelog entry is one file of the lane's in `.v6/changelogs/`, added by the orchestrator at the merge.
- **The mocks are references**: a lane reads the docking mock (`Design/Mocks/Docking`) and its twins as the behaviour
  to match, never imports from it; MOVE-TO deletes it after its twin cases are ported.
- **The look uses the controls**: each look item names its gestures, played in a fresh tab of `packages/ui`'s
  Storybook and of the struct-viewer app, at 1440 and 800, light and dark; reading the tests never proves one.
- **One agent in the browser pane at a time**, each lane in its own tab.
- **Nothing app-shaped in the package**: a review finding when a name, default or word reads as one app's.

## Checks

At each lane's end and each merge, from the repository root:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm check:workspace
```

and the instance's checks (`../../AGENTS.md`, Checks; stage first). `pnpm -C packages/ui test:perf` and `size` when a
lane touches the drag or grows the shell, alone, on a quiet machine (`uptime` under 3).

## Stop and ask the authors

- an API the design does not name, or one it names that the code cannot hold;
- a Struct\* or Seq\* look that changes where no design says;
- a check loosened, a test deleted without its equivalent;
- anything the designs leave Provisional (the header's end: GATE 2).

## Finalize

As the method's: the work folder stays; `records/slice-1/` gets the record only; the next plan is slice-2's (the main
area and the stage).
