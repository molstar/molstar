# State: slice-5

Branch: `struct-viewer`   Head: slice-5's plan.

## Where it stands

The author's walk is done (2026-11-30: "i think this is everything for now") and sorted into `feedback.md` ›
Categories. `plan.md` and `checklist.md` are written; Gate 0 was given by the author's words; stage 1 (TX, MOCKS) is
briefed. The transaction design (`design-transactions.md`) is revised so the optimistic value is the whole UI's source
of truth; its six questions are answered, and its three new ones (§10) start on the plan's recommendations, confirmed
at Gate 1.

## In progress

- STATE: merged (`60e3a53ba`; merge checks green: 6,448 tests, layout 915 pages 0).
- PATTERNS: merged (`440c2c0f4`; merge checks green after two orchestrator fixes: 6,476 tests, layout 915 pages 0).
- COMMANDS: merged (`e4ba4a573`; merge checks green: 6,504 tests, layout 915 pages 0).
- SELECTION, SHELL (`briefs/`): their fix rounds running; item 8 (a hidden residue's outline, an engine change) waits on
  the author. Earlier: (SHELL split in two: COMMANDS the command menu). SELECTION's first
  agent (PATTERNS') ran out of context after items 1, 2, 4, 6 (`d94b408cc`); a fresh agent continues 3, 5, 7, 8 on the
  same branch (Move's closest component needs a component kind on `move.set`'s decorator: stop before an engine change).
- LAYOUT-CHECK: merged (`f766eb3e9`): reloads about 1,000 → 624 a run; a page fails only after 120 s without progress.
- SEQUENCE: merged (`9609a05a6`, one numbering `d15f2d555`; merge checks green: 6,452 + Seq* 8,943 tests, layout 915
  pages 0).

- TX: merged (`77599a6f4`; merge checks green: 6,425 tests, layout 915 pages 0).
- MOCKS: merged (`18589a784`); its questions wait for Gate 1.

TX's look (the orchestrator, 2026-11-30, 1TQN at `43f06ef75`): Density's opacity scrubbed by a real drag (the same
slider element, no scroll jump, ends at 0.95), one History step, one Undo back to 0.30; a level drag followed by
Scene's channel row at each move (1.60, 2.20, 3.10 σ; frames throttled in the pane, so waits of 2.5 s); hiding the
heme's entity removes no row and leaves nothing pending. Found for the fix round: (a) the hidden Ligand's
representation reads "3D Representation" until shown again (its name lost while empty); (b) a row reads "Loading…"
for a moment on each hide and show; (c) the hide's History step reads "Set contents visibility@<ref>/entities/2" (a
raw ref in the step's words). The fresh strong review (2026-11-30): 4 bugs (a drag continuing after its tx ends, one step per frame; a second press's stale base; Density's stale eye; a cleared cell passing `isOk` without an object), 3 latent reads of the overlay, 7 nits; all sent to TX's fix round with the look's three.

## Owners

The transaction design's agent drafted `design-transactions.md` (warm, 2026-11-30): TX goes to a fresh agent briefed
from the design. Slice-4's agents are cold.

## Next

1. Their reviews and the looks; the merges.
2. Gate 1: the author reviews TX in the app and the mocks; schedules stage 2.

## Blockers and open questions

- Gate 1's questions (`plan.md` › Gate 1): 2–5 answered (2026-11-30: the mocks approved; "Yes, as recommended"); 1 too (2026-11-30: TX "seems to work now, worst case we do one more iteration later"). Gate 1 closed.
- TX's public API amendments approved (the author, 2026-11-30: "Yes, keep them"): ui commands' `awaitsEdits`,
  `HistoryModel.beginGroup`'s end `{ discard }`, core `StateTransform.State.hiddenParts` (saved as an array),
  `FieldBinding.gesture`; each goes into `.v6/plans/breaking-v6-changes.md` if it breaks, and the changelog, at the
  merge.

## Verify

Slice-4's last merge checks: 8,121 tests, medium 103, layout 835 pages 0, `test:perf hover` 6 passed; budgets as
tripwires (the start 4,960,000 B, the single file 8,710,000 B).
