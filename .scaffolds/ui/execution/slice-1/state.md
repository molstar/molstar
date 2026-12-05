# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: `23f20db28`

## Where it stands

Planned: [plan.md](plan.md) and [checklist.md](checklist.md), from the designs agreed at `foundations`' gate 0b. Gate 0
agreed as recommended. SPLIT runs (`briefs/split.md`).

## In progress

- 2026-12-05: SPLIT, fast (Sonnet), worktree `.claude/worktrees/ui-split`, branch `ui/split`.

## Owners

None yet.

## Next

1. SPLIT's report; a strong review; the checks on the lane; merge.
2. `briefs/bugs.md`; BUGS alone. Then LAYOUT.

## Blockers and open questions

- The file-size check fails on `shell-view.tsx` (2285 lines, baseline 2263) until SPLIT merges.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
