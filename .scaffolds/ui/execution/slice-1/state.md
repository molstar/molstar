# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `091fc936d`

## Where it stands

Planned: [plan.md](plan.md) and [checklist.md](checklist.md), from the designs agreed at `foundations`' gate 0b. Gate 0
agreed as recommended. SPLIT merged (`084d8ceb5`): the shell's files under the bound. BUGS runs (`briefs/bugs.md`).

## In progress

- 2026-12-05: BUGS, fast (Sonnet), worktree `.claude/worktrees/ui-bugs`, branch `ui/bugs`.

## Owners

- the shell's split: SPLIT (Sonnet), `.claude/worktrees/ui-split`, last commit `35bd63a50`.

## Next

1. BUGS' report; the checks; merge.
2. `briefs/layout.md`; LAYOUT alone (strong). Then GATE 1.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
