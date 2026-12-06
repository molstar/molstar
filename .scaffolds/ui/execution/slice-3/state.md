# State: slice-3   (updated 2026-12-06, by the orchestrator)

Branch: `ui/scaffold`

## Where it stands

slice-2 closed 2026-12-06; its carried items are in `fixes.md`. Gate 0 agreed (2026-12-06, as recommended).

## In progress

- FIXES-2 merged (FIXES-2-UI `f048eb3aa`, FIXES-2-STRUCT `62ce83d66`, FIXES-2-ESCAPE `58bbf3c1c`).

## Next

1. The measurements (the shell view and commands alone, a selection's extend, a keydown with contexts); FINALIZE.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
