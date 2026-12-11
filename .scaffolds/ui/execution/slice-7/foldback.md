# Fold-back: what slice-7 taught (draft, for the authors)

slice-7 built what a dense app composes: the toolbar line by item priority, placements (an over card, a kept replace, a
grid, marks, sizes by side, a view's handle and home), band caps and headers, tabs, a bounded table, a zoomable
drawing, timeline marks and lanes, a tree's move and paint, and the small parts; eleven lanes and a FIXES lane, each
reviewed before its merge. It ran a re-plan mid-slice (2026-12-11) and the authors looked at the stories after GATE 2.

Codes: **P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file (and
`_method/`).

## A. What each gate, lane and use found, by kind

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| the reviews before each merge (12 lanes) | each lane's (`findings.md`), each fixed in one round | 4 (the press's focus: D6; `viewMenuBelow`: D3; over and in place opt-in: docking L2; a home that follows a move: D4) | 3 (a header's tone over a dark stage, the meter's notch token, a folded band's resize bar) | undo of a return from over or in place: documented, not fixable |
| the orchestrator (merges, checks) | 5 (a DOM global in a headless model; two storybook type errors; the tests over a submenu's function form; a merge resolution) | | | the stage view's bound raised once (225 → 236 kB) |
| the measurements | 1 (the band cap's bookkeeping +536 B a splitter frame) | | | the stage view 236.2 → 199.4 kB: a barrel import (core's colors) |
| the authors' look after GATE 2 | 2 (a middle cut cutting a text that fit; a row on a host's grid split in two by sparse placement) | 1 (the lanes' button) | 5 (an empty stretched block, a block in a block, the words' size, play not aligned, meters not aligned) | |
| the novice pass (two groups) | 0 in the package past the look's | 1 (a stage's slot insets as a shell state: carried) | 2 (a control drawn as words; a mark lost on the fill) | 4 story bugs (a dead ⋯, a stage under docked parts, a group opening onto nothing, a drawing narrower than its frame); 3 not reproduced (instant drags) |
| GATE 0, GATE 2 | | | | 11 and 9 questions as recommended |

## B. What this slice taught

1. **A drawn part is looked at as an app composes it, before its merge.** (L)
   - Proposed: for each lane that draws, the orchestrator plays its stories in a visible pane at 800 and 1440, light
     and dark, before the merge, and at least one story composes the part as an app would (several on one grid, in a
     docked layout, stacked); a layout rule a story cannot show is a browser-tier case.
   - Why: every look bug of this slice passed its review and its jsdom tests and was found by the authors or the
     novice after GATE 2: rows split by a grid's sparse placement, an options block stretched empty, stacked meters'
     tracks unaligned, a stage's chrome under the docked parts. Each lane was reviewed by reading code; jsdom lays
     nothing out.
   - Where: `_method/loop.md`, Each step (look); the instance's AGENTS (the look).
2. **A size raise reads the entry's contributors first.** (L, C)
   - Proposed: before a bound is raised, the entry's largest contributors are read and anything the entry does not
     need (a barrel import, a module loaded for one constant) is named; the raise is asked only for what remains.
   - Why: the stage view's bound was raised by 11 kB for the line's new parts; 36.8 kB of it was core's color barrel,
     imported for one function since an earlier slice, found only at the end.
   - Where: `_method/plan.md`, Measurements; `sizes.mjs`'s report (the contributors listed under a failing row).
3. **Lanes at once are bounded by memory, not only by files.** (L)
   - Proposed: a lane runs its own folders' tests with at most two workers; the orchestrator runs the full lanes at a
     merge, one command at a time, never beside a lane's run.
   - Why: three lanes each running the full unit lane nearly exhausted the machine's memory; the runs were stopped by
     hand.
   - Where: `_method/loop.md`, Lanes at once; the instance's `briefs/common.md` pattern.
4. **The novice's drags are checked by the orchestrator.** (L)
   - Proposed: the novice's brief names its tools' limits (an instant drag sees no target, no wheel, the preset
     viewport for clicks), and a drag finding is reproduced by the orchestrator with a stepped pointer path or a
     browser-tier case before it is placed.
   - Why: three of the novice's drag findings could not be reproduced, and one click finding came from a resized
     viewport's scaled coordinates.
   - Where: `_method/loop.md`, the novice pass.

## C. The earlier fold-backs' rules, checked against this work

- slice-6 B1 (a merge's result read first): held; every merge's exit and `git status` read before its checks.
- slice-6 B2 (a brief on a measured path estimates its size): partly; the briefs named budgets, not estimates, and the
  stage view's raise was asked after the line's lane (B2 above).
- slice-6 B3 (a flake reproduced by a seeded shuffle): no flake this slice.
- slice-5 B3 (the re-review names the calls): held in each review prompt; no re-review was needed past one round.

## Self-check, on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 moves the look before the merge, where the code is still the lane's; B2 makes a raise
   honest; B3 keeps the machine usable; B4 keeps the novice's findings real.
2. **What it rests on, negated.** The look bugs were a one-off of a slice heavy in layout.
3. **The negated world.** Refused: most slices draw, and jsdom lays nothing out: a layout rule is seen in a browser
   only, whatever the slice.
4. **Both held.** A look per drawn lane costs minutes in a pane already open; the authors' look stays the net for
   what no story composes.

## Questions for the authors left by this close

1. B1–B4 as proposed? (Recommended: merged.)
2. The carried items in `fixes.md` (Carried), among them a shell state for a stage's slot insets and an empty group's
   `aria-expanded`: into the next plan? (Recommended: yes, the insets first: every stage under `over` needs it.)

## Decided by the authors

Decided by the author, 2026-12-11: merged: "the foldback ok"

Applied:

- B1: `_method/loop.md`, Each step (look: before the merge, at 800 and 1440, one story composed as an app would); the
  instance's AGENTS (Checks).
- B2: `_method/plan.md`, Measurements (a raise reads the entry's contributors first); the instance's AGENTS (Checks).
- B3: `_method/loop.md`, Lanes at once (memory bounds them); the instance's AGENTS (Checks).
- B4: `_method/loop.md`, the novice pass (its tools' limits named, a drag finding reproduced by a stepped path).
- The carried items: run in this slice by the author's word ("group these into 2 lanes and do them here"), the lanes
  SHELL and PARTS.
