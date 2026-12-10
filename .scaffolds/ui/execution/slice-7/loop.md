# Loop: slice-7

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md)
with slice-1's to slice-6's fold-backs in it; only what differs or must not be missed is here. Read this file and
[state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the designs the plan names; `git log --oneline -20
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
- **What stands is tested first**: a lane extending a part already built commits a test of what stands first, passing
  on the parent.
- **The re-review names the calls**: the orchestrator's calls sent with a review's findings are listed one by one in
  the re-review's prompt, each met or not with file:line.
- **A check proves it can see**: a lane that adds or changes a shared test check plants its canary in the real
  composition the check guards.
- **An app keeps its behaviour through a shared part's change**: the lane lists every app composing the part (a
  search) and what changes there; an app's test drives the real part. Struct\* and Seq\* move in the lane that changes
  what they compose; their tests at every merge.
- **A removal says where the focus goes** (dom § 7): read as `activeElement` after a keyboard press.
- **The specs in the lane**: the sections the designs' `## In the specs` name; the changelog entry added by the
  orchestrator at the merge.
- **No mock**: each item's stories on its own component are the contract (the design's Mock line).
- **The look uses the controls**, in Storybook and inside Struct\*'s and Seq\*'s viewers, at 1440 and 800, light and dark; a story's
  controls through the real keymap. The orchestrator plays the parts inside the viewer before each gate's sheet.
- **A look correction takes the narrowest token**; a shared token changes only with its uses listed.
- **A lane that stops without a report**: the orchestrator reads its worktree before resending.
- **Nothing app-shaped in the package**.
- **No network**: a lane never starts Storybook or a dev server (Storybook's update check reached the network in LIST);
  a look a lane needs is asked of the orchestrator, who plays it in the preview.

## Checks

At each lane's end and each merge, from the repository root (`npx tsc -b --force` once at a lane's start):

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq packages/extensions
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

Every perf and size row past its baseline named in the report; `pnpm -C packages/struct/plugin size` where a lane
touches Struct\*'s plugin (its `engine, default` row fails on the base: named, not the lane's); `test:browser` by hand
where a brief names its case.

## Stop and ask the authors

- an API the design does not name, or one it names that the code cannot hold;
- a Struct\* or Seq\* behaviour or look that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-7/` gets the record only; the next plan is drafted from
`status.md`'s Next and the authors' word.
