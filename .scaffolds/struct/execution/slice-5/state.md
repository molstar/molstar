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
- PATTERNS (`briefs/patterns.md`): its second round done; merging STATE's merge, then its final checks. Docking (its
  item 6) moved to SHELL with PATTERNS' diagnosis; the layout check's popup pass reloads a page it changed (the Help
  flake).
- SEQUENCE (`briefs/sequence.md`): started beside them (2026-11-30, "Yes, start SEQUENCE"); worktree
  `.claude/worktrees/sequence`, branch `struct/sequence` at `373880a1d`; its fix round running (the review, and the
  author's Text mode: wrapped, centred, a compact density; the ×N collapse per chain's copies).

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
