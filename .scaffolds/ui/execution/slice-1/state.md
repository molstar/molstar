# State: slice-1   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold`   Head: the gate 0b close

## Where it stands

Planned: [plan.md](plan.md) and [checklist.md](checklist.md), from the designs agreed at `foundations`' gate 0b. Nothing
built. The plan waits at its **Gate 0**: six questions, each with a recommendation.

## In progress

Nothing.

## Owners

None yet.

## Next

1. Gate 0: the authors answer the plan's six questions.
2. Write `briefs/split.md`; make the worktree; SPLIT alone (fast, a strong review).
3. BUGS, then LAYOUT, each with its brief written after the one before merges.

## Blockers and open questions

- The file-size check fails on `shell-view.tsx` (2285 lines, baseline 2263) until SPLIT merges.
- The header's end (shell D2, Provisional): decided at GATE 2.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
