# State: slice-1   (updated 2026-12-06, by the orchestrator)

Branch: `ui/scaffold`   Head: `abbf28fb1`

## Where it stands

Every lane is merged (SPLIT `084d8ceb5`, BUGS `1128babe4`, LAYOUT `b25916bc2`, RESETS `69c8a06d7`, FOLDS `3e48e224f`,
DRAG `c7ba9defa`, MOVE-TO `c04369ea4`), each reviewed by a second agent and its findings fixed. The docking mock is
deleted. GATE 2 agreed (question 3 by the authors' words: views the person cannot remove). REMOVABLE, FIXES and FIXES-2 merged (`cded8fa53`); the novice pass placed; the fold-back merged (B1–B6 in `_method/`). LAZY-DRAG merged (`e1a90ebf0`): the shell view 229.9 kB loaded first under 252 kB. FINALIZE done.

## In progress

- none

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.
- the three bugs: BUGS (Sonnet), `.claude/worktrees/ui-bugs`, last commit `f5a864b59`.
- the layout: LAYOUT (Opus), `.claude/worktrees/ui-layout`, last commit `7f2db1692`.

## Next

slice-2 (`../slice-2/`): its Gate 0.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.

Closed 2026-12-06: records/slice-1/2026-12-06-the-layout.md
