# State: slice-9   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates-2026-12-14`   Head: `80a1d5b69` and the state's commits

## Where it stands

Gate 0 answered as recommended; Stage 1 under way, nothing merged.

## In progress

- 2026-12-14: PARTS ended, nine commits on `shared/parts`; its review by a fresh agent found the bottom row
  (N39) and the select's `below` (N36) not done in ordinary layouts; its one fix round is under way. Nothing of it is
  merged. Its report: quick tests, type check, lint and format pass; the dark theme and the stories were not looked at.
  To judge at the gate: the bottom row's chips at 800 px beside a docked column (about 16 px).

- 2026-12-14: N46 added to PARTS (the author: "Yes, add it"): a status message's own time as an option of `post`, scaled
  by the person's setting; no longer default for messages with actions, as Struct\*'s changes carry Undo.

- 2026-12-14: N47 added to PARTS (the author: "support both in the base lib"): `NumberField`'s `onClear`; left out, the
  old value comes back.
- 2026-12-14: GATE 2 answered; `briefs/stage.md` written. It starts once stage 1 is merged and the draft reviewed.

## Owners

None yet.

## Next

1. PARTS' report: its checks run here, its look, its review, the merge.
2. Stage 2: the draft's review and the author's answers (GATE 2), then its brief.

## Blockers and open questions

None of the author's. Not driven in the mocks, so the build drives them: Space's pan, Escape in mid drag, the strip's
scroll past its ends, the linked panes.

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
