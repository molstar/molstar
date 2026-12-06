# State: slice-3   (updated 2026-12-06, by the orchestrator)

Branch: `ui/scaffold`

## Where it stands

slice-2 closed 2026-12-06; its carried items are in `fixes.md`. Gate 0 agreed (2026-12-06, as recommended).

## In progress

- MENUS, LISTS and BAR (`briefs/menus.md`, `briefs/lists.md`, `briefs/bar.md`), side by side; GATE 1 agreed.

## Next

1. Review and merge the three; then STRUCT and CARRIED.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
