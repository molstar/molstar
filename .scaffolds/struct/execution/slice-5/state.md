# State: slice-5

Branch: `struct-viewer` Head: slice-5's plan.

## Where it stands

The author's walk is done (2026-11-30: "i think this is everything for now") and sorted into `feedback.md` › Categories.
`plan.md` and `checklist.md` are written; Gate 0 was given by the author's words; stage 1 (TX, MOCKS) is briefed. The
transaction design (`design-transactions.md`) is revised so the optimistic value is the whole UI's source of truth; its
six questions are answered, and its three new ones (§10) start on the plan's recommendations, confirmed at Gate 1.

## In progress

- Stage 2 merged: STATE `1eac12630`, SEQUENCE `cc25da52b`/`6b01a033d`, PATTERNS `501fa978f`, LAYOUT-CHECK `53bf12bed`,
  COMMANDS `c6a937d87`, SHELL `03d38dde9`, SELECTION `b62db2dcb` (merge checks green at each: last 6,572 tests, layout
  915 pages 0).
- Closed: the review (`review.md`) carried whole to slice-6; the measurements at the close; FINALIZE done (the debug
  script removed, the shots purged, the fold-back drafted, slice-6's plan).

## Owners

The transaction design's agent drafted `design-transactions.md` (warm, 2026-11-30): TX goes to a fresh agent briefed
from the design. Slice-4's agents are cold.

## Next

1. Their reviews and the looks; the merges.
2. Gate 1: the author reviews TX in the app and the mocks; schedules stage 2.

## Blockers and open questions

- Gate 1's questions (`plan.md` › Gate 1): 2–5 answered (2026-11-30: the mocks approved; "Yes, as recommended"); 1 too
  (2026-11-30: TX "seems to work now, worst case we do one more iteration later"). Gate 1 closed.
- TX's public API amendments approved (the author, 2026-11-30: "Yes, keep them"): ui commands' `awaitsEdits`,
  `HistoryModel.beginGroup`'s end `{ discard }`, core `StateTransform.State.hiddenParts` (saved as an array),
  `FieldBinding.gesture`; each goes into `.v6/plans/breaking-v6-changes.md` if it breaks, and the changelog, at the
  merge.

## Verify

Slice-4's last merge checks: 8,121 tests, medium 103, layout 835 pages 0, `test:perf hover` 6 passed; budgets as
tripwires (the start 4,960,000 B, the single file 8,710,000 B).

- A hidden residue's outline: configurable (the author, 2026-12-01: "let's make this configurable?"):
  `marking.markInvisible`, on by default (v5), Settings › Marking.

Closed 2026-12-01: records/slice-5/2026-12-01-slice-5.md
