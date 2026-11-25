# State: foundations   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`

## Where it stands

The 24 drafts (review 1's A1–A5 applied) and the mocks are done: every view's mock under `Struct*/Viewer/Design/Mocks`
(two batches, reviewed against the patterns), the patterns under `…/Design/Patterns` with their checklist (10 steps)
and the alignment sweep, the first two extension mocks (Model Archive, Command language) under `Struct*/Extensions`.
The `@molstar/ui` round the mocks asked for is in (tree, status actions, color tile and picker, row sizes and content,
docked rhythm). The author's words through the mock reviews are in `sources/author`. The author asked to start the
promotion (2026-11-25: "Start promotion").

## In progress

- Gate 0's decision sheet, `gate-0.md`: every open question with its recommendation, the answers the author's mock
  reviews already give, the `@molstar/ui` additions, the drafts' gaps and drift.

## Next

1. The author answers `gate-0.md` ("as recommended, except …").
2. The code mocks (the author, 2026-11-25: "should probably do the code mocks on the designs too?"): the public API
   as types and every draft's `### Code mocks` compiled against them in the storybook package (`design/code/`), so a
   disagreement between drafts fails the build before the designs are agreed.
3. The drafts reconciled with the answers, the mocks and the code mocks, then promoted into `design/` from the method's template, a
   lane per group of drafts.
4. The slicing plan drafted as the next work.

## Blockers and open questions

- Not done before the gate, by the author's call to promote after two extension mocks: the other extensions' mocks and
  the "Extension places" mock. Gate 0 asks whether they move into the slices.

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`.
