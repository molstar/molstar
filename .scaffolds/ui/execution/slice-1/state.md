# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `c04369ea4`

## Where it stands

Every lane is merged (SPLIT `084d8ceb5`, BUGS `1128babe4`, LAYOUT `b25916bc2`, RESETS `69c8a06d7`, FOLDS `3e48e224f`,
DRAG `c7ba9defa`, MOVE-TO `c04369ea4`), each reviewed by a second agent and its findings fixed. The docking mock is
deleted. GATE 2 agreed (question 3 by the authors' words: views the person cannot remove). REMOVABLE runs; FIXES after it.

## In progress

- 2026-12-05: REMOVABLE, fast (Sonnet), worktree `.claude/worktrees/ui-removable`, branch `ui/removable`.

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.
- the three bugs: BUGS (Sonnet), `.claude/worktrees/ui-bugs`, last commit `f5a864b59`.
- the layout: LAYOUT (Opus), `.claude/worktrees/ui-layout`, last commit `7f2db1692`.

## Next

1. REMOVABLE's report; a review; merge.
2. FIXES (`briefs/fixes.md`: one header end, Put back's rail button); review; merge.
3. The novice pass; the measurements; FINALIZE; slice-2's plan.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
