# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `c04369ea4`

## Where it stands

Every lane is merged (SPLIT `084d8ceb5`, BUGS `1128babe4`, LAYOUT `b25916bc2`, RESETS `69c8a06d7`, FOLDS `3e48e224f`,
DRAG `c7ba9defa`, MOVE-TO `c04369ea4`), each reviewed by a second agent and its findings fixed. The docking mock is
deleted. The work waits at **GATE 2** (`gate-2.md`: the look, six questions).

## In progress

Nothing: waiting for the authors at GATE 2.

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.
- the three bugs: BUGS (Sonnet), `.claude/worktrees/ui-bugs`, last commit `f5a864b59`.
- the layout: LAYOUT (Opus), `.claude/worktrees/ui-layout`, last commit `7f2db1692`.

## Next

1. GATE 2: the authors play and answer `gate-2.md`.
2. `fixes.md` from their answers and finds; FIXES; the novice pass; the measurements; FINALIZE; slice-2's plan.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
