# State: slice-9   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates`   Head: `80a1d5b69` and the state's commits

## Where it stands

Gate 0 answered as recommended; Stage 1 under way, nothing merged.

## In progress

- 2026-12-14: PARTS ended, nine commits on `shared/parts`; its review by a fresh agent found the bottom row
  (N39) and the select's `below` (N36) not done in ordinary layouts; its one fix round is under way. Nothing of it is
  merged. Its report: quick tests, type check, lint and format pass; the dark theme and the stories were not looked at.
  To judge at the gate: the bottom row's chips at 800 px beside a docked column (about 16 px).

## Owners

None yet.

## Next

1. PARTS' report: its checks run here, its look, its review, the merge.
2. Stage 2: the draft's review and the author's answers (GATE 2), then its brief.

## Blockers and open questions

For the author: N46, a time of its own for a status message, in this work or later. Recommended: in this work, with the
status line's other items, as an option of `post`, never a longer default for every message with an action: Struct\*'s
changes carry Undo (`struct/viewer/src/status.ts:194`), and each would stay 20 s. The person's setting (`fadeMs`) still
scales it.

For the author: a number field emptied shows its default, then takes its old value back on blur; should emptying it
return it to the default?

GATE 2 is open: `drafts/stage.md`'s four questions and its mocks (`Design/Mocks/Stage`), for the author to play. The
mocks were looked at in light and dark, and narrow; Space's pan, Escape in mid drag, the strip's scroll past its ends
and the linked panes were not driven.

## Verify

`pnpm test:unit packages/ui`; the instance's checks (`../../AGENTS.md`, Checks).
