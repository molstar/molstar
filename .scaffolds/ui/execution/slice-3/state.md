# State: slice-3   (updated 2026-12-06, by the orchestrator)

Branch: `ui/scaffold`

## Where it stands

slice-2 closed 2026-12-06; its carried items are in `fixes.md`. Gate 0 agreed (2026-12-06, as recommended).

## In progress

- LISTS' review fixes; MENUS and BAR merged.

## Next

1. LISTS merged; the selection mock deleted (a follow-up from the scaffold); STRUCT's and CARRIED's briefs.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
