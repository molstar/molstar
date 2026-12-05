# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `1128babe4`

## Where it stands

Planned: [plan.md](plan.md) and [checklist.md](checklist.md), from the designs agreed at `foundations`' gate 0b. Gate 0
agreed as recommended. SPLIT merged (`084d8ceb5`): the shell's files under the bound. BUGS merged (`1128babe4`). LAYOUT runs (`briefs/layout.md`).

## In progress

- 2026-12-05: LAYOUT, strong (Opus), worktree `.claude/worktrees/ui-layout`, branch `ui/layout`.

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.
- the three bugs: BUGS (Sonnet), `.claude/worktrees/ui-bugs`, last commit `f5a864b59`.

## Next

1. LAYOUT's report; a review; the checks; merge.
2. GATE 1: a sheet of the model's API for the authors.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
