# State: foundations   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`

## Where it stands

Gate 0 is passed (the author, 2026-11-25: "ok, go as recommended and we amend as needed once this actually runs. when
in doubt, generally go with "configurable" route."). The 24 drafts were amended with the answers (`briefs/gate-0-amend.md`)
and with what the code mocks found (`briefs/code-mocks.md`), then copied into `design/`; the drafts here stay as the
record. The code mocks (the public API as types, every draft's example compiled) are in the storybook package.

## In progress

- None.

## Next

1. The slicing plan drafted and agreed.
2. Finalize: reconcile, `foldback.md` with the author's decision, the record, this file's closing line.

## Blockers and open questions

- Names the code mocks had to invent are in the designs as they stand (`TargetInput`, `CommandManagerRun`,
  `PlaceContext`, `SceneComponent`, `ManualClock`, …): the author's to rename.
- Not mocked before the gate: the other extensions, the "Extension places" mock, and the task, touch and keyboard-only
  mocks (views.md: timed on the built viewer at the novice pass instead).

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`.

Closed 2026-11-25: `records/foundations/2026-11-25-foundations.md`
