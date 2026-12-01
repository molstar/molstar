# Review: slice-5's second round

The author's review of the merged slice (the author, 2026-12-01: "collecting review feedback again, there will be more
stuff. maybe collect in a "review.md" file for this slice and then we categorize the fixes and decide if to fix them
here or in the next slice?"). Collected first; once the review is done, every entry gets a category and a decision:
**here** (slice-5, a fix lane) or **next** (slice-6's input).

Entries as `feedback.md` › How to add an entry:
`- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — decision: <here | next | open>`

## Entries

### Scene

- Scene › Extras, a row's eye (Density, Unit cell) — saw: the eye sits where ⋯ would be on a row without a ⋯ menu, not
  in the eye's column of the other rows (Cartoon's eye) — expected: the eye always in the same column, whether or not
  the row has ⋯ — minor — shots/review-scene-extras-eye.png — decision: open
- Scene › Extras › Unit cell — saw: no properties (the inspector has nothing to set) — expected: v5's properties:
  Opacity, Quality, Ref (Model), Attachment (Corner), Advanced Options — major — shots/review-unit-cell-v5-params.png —
  decision: open
- Scene, the tree's section — saw: the last row (Unit cell) flush against the divider above the inspector — expected:
  padding at the bottom of the tree — polish — shots/review-scene-extras-eye.png — decision: open

### Selection

- Selection › Measure, the kind icons (distance, angle, dihedral, label, orientation, plane) — saw: small glyphs in
  their buttons — expected: larger icons, the size of Clipping's Cut shapes (the author: "maybe same size as in
  clipping?"; one shared icon-strip size) — shots/review-clipping-cut-icons.png as the reference — minor —
  shots/review-measure-icons.png — decision: open

### The status toast

- The status toast ("Loaded 1TQN", "Polymer shown as Molecular Surface", with Undo) — saw: the countdown bar under the
  message runs right up to the Undo button, with no gap; it reads as an underline, out of step with the button —
  expected: a better-styled section (the author: "wonder if there is a way to style this section better?") — minor,
  question — shots/review-toast-bar-loaded.png, shots/review-toast-bar-shown-as.png — decision: open. Options to weigh:
  (a) message and Undo as one pill, the bar along the pill's bottom edge, under both; (b) no bar, the countdown as a
  thin ring or fill on the Undo button; (c) no countdown shown, the toast fading at its end. A shared `@molstar/ui`
  toast pattern, mocked before it is built.

### PyMOL / VMD console

- Console, `set transparency, 1.0, sele` and `set cartoon_transparency, 1, sele` (1TQN) — saw: "Made 164 atoms 0%
  transparent" (0.5 gives 50 %) — expected: 1 is fully transparent (PyMOL's scale), "100% transparent" — major —
  decision: open (found at the item-8 look, 2026-12-01)

### Marking

- (done) A hidden residue's outline — configurable: `marking.markInvisible` (`b816a70b6`), Settings › Marking.

## Categories

(After the review: entries grouped by the lane that would fix them, each with here / next.)
