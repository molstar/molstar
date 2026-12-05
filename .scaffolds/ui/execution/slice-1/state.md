# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `b25916bc2`

## Where it stands

Planned: [plan.md](plan.md) and [checklist.md](checklist.md), from the designs agreed at `foundations`' gate 0b. Gate 0
agreed as recommended. SPLIT merged (`084d8ceb5`): the shell's files under the bound. BUGS merged (`1128babe4`). LAYOUT merged (`b25916bc2`), its review's six bugs fixed in the lane. GATE 1 agreed as recommended. FOLDS, DRAG and RESETS run together (`briefs/folds.md`, `briefs/drag.md`, `briefs/resets.md`).

## In progress

- 2026-12-05: FOLDS, strong (Opus), worktree `.claude/worktrees/ui-folds`, branch `ui/folds`.
- 2026-12-05: DRAG, strong (Opus), worktree `.claude/worktrees/ui-drag`, branch `ui/drag`.
- 2026-12-05: RESETS, fast (Sonnet), worktree `.claude/worktrees/ui-resets`, branch `ui/resets`.

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.
- the three bugs: BUGS (Sonnet), `.claude/worktrees/ui-bugs`, last commit `f5a864b59`.
- the layout: LAYOUT (Opus), `.claude/worktrees/ui-layout`, last commit `7f2db1692`.

## Next

1. FOLDS' and DRAG's reports; a review each; merge (FOLDS first: DRAG may need the frame's attributes and `unfold`).
2. RESETS' report; merge.
3. `briefs/move-to.md`; MOVE-TO after FOLDS and DRAG.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
