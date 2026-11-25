# State: slice-0   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `060fea531`

## Where it stands

Set up: [plan.md](plan.md), [checklist.md](checklist.md), [loop.md](loop.md), [findings.md](findings.md) and the five
briefs in `briefs/`. Nothing started; nothing merged.

## In progress

- UI-NOW (`struct/ui-now`, strong): building; told the author's names (`CommandRunOptions`, `group` and `describe`).
- CORE-POLICY (`struct/core-policy`, fast): its review's fix round (`utf8ByteCount` reused, nits).

Done: SPIKE (report in `measurements.md`, timings to re-run alone before GATE 1; `struct/spike` kept), NAMES round 1
(`names.md`, answered as recommended), QUERIES (merged `5aeebb554`).

## Next

1. Gate 0: the plan's seven questions asked of the author as one sheet ([plan.md](plan.md), Gate 0); the answers as
   dated lines of `plan.md`.
2. Wave 1, three lanes at once: SPIKE (`briefs/spike.md`, strong), UI-NOW (`briefs/ui-now.md`, strong), NAMES
   (`briefs/names.md`, strong, the sheet).
3. Wave 2 as seats open: CORE-POLICY (`briefs/core-policy.md`, fast), QUERIES (`briefs/queries.md`, fast); NAMES's round
   2 after UI-NOW merges and the author answers the names sheet.

## Blockers and open questions

- Gate 0's seven questions, each with its recommendation ([plan.md](plan.md), Gate 0).

## Followups

- None yet (the manifest: they live here until `packages/struct/TODO.md` exists).

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`; green 2026-11-25 at set-up.
