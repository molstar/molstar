# Fold-back: what slice-15 taught

Less memory for a list's layers: poses, values, cells, members and marks held once, on the page store and off it. In the
orchestrator's session under the instance's lighter loop, no lanes; 15 rounds of review for the first step that shared,
one each for the nine after it. The code: **P** principles.

## What found the failures

From the drafts (`drafts/shared-poses.md`, "Reviews", and each step's "Review").

| Source | Found | Of them |
|---|---|---|
| the design's reviews, before code | 24 | what the first design rested on was wrong: dropped |
| the 13 rounds on the shared poses as built | about 80 | about half of the last rounds' were made by the round before's fixes, the rest older than the work |
| one review a step, the nine steps after | about 17 | none seen in the app; three at a device's limits |
| the pictures and the timings | 3 | copies missing with smaller first rooms; a build that seemed slower and was not, twice |
| the author's question | 1 | "Is there a complexity issue?": there was |
| the last gate | 0 | |

- **The rounds did not end by finding less.** About a dozen places each decided whether what they keep still holds for a
  view. One number for a view in their place (`drafts/one-stamp.md`) ended them: 280 lines fewer, one review.

## Proposals

1. **A fix round is reviewed once, for what it broke.** (P) An older fault it finds goes to the package's TODO, unfixed.
   Where it still finds faults the fixes made, the work stops there: the area is too complex, and a simplification is
   proposed before anything else. Changes: "A lighter loop", in place of "one of each fix round …, till a round finds
   nothing that holds". Why: that clause (`slice-12`'s) let 13 rounds go on; older faults, each fixed, gave the next
   round its findings. Costs: known faults stay longer, on the TODO.
2. **How a build is timed and measured.** (P) An even number of runs, so each build is as often first as second (the
   script swaps them now); the longest frame looked at beside the mean (it prints both now), and the card before and
   after; no time limit is wrapped around a browser's run; what appears after a jump is timed without waiting for the
   levels; memory is read by `scripts/memory-use.mjs`, at rest, at its peak while loading, and after a tour. Changes:
   clauses of "A frame's time comes from the kept script". Why: the second page a browser opens is 5 to 15 % slower,
   which read as a loss of 6 %; another program's work tripled a build's times; a time limit killed the browser, which
   read as a crash; the tour alone showed what a cell keeps. Costs: twice the runs of a comparison.
3. **A missing copy is looked for on a new page.** (P) A change to what is culled, or to the room of its lists, has its
   first frames after a jump compared on a freshly loaded page with later ones of the same view. Changes: a clause of
   "A fix is seen where its defect was seen". Why: smaller lists passed, since the script had shown every view once
   and the room that made is kept; on a new page 3,577 pixels were missing. Costs: a page load a view.

Nothing is proposed for the shared method. 1 takes a rule's place; 2 and 3 add to two.

## The rules as used

| Rule | Verdict |
|---|---|
| `slice-14` 1 an update against the same made at once | held: random sequences of updates against fresh objects, in most steps |
| 2 a constant carried is looked at and timed | not used |
| 3 a gate's runs have the machine alone | held |
| one review a lane, and of each fix round till one finds nothing | did not hold: see 1 |
| an odd figure is explained first | held: a frame alone 2 ms longer, a build three times slower, pictures that differ by load |
| on and off the store alike | held: each saving on both paths, or why not |
| parameters enable | not needed: no setting |
| file sizes at each step | held: files split as they grew |

Not used: lanes, briefs, merges, threads.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** 1 is what ended the rounds; 2 and 3 each name a wrong figure or picture that was believed.
2. **What it rests on, negated.** One review of the fixes misses what a second would have found.
3. **The negated world.** Nine steps had one review each, and the full runs after them found nothing of theirs.
4. **Both held.** 3 is the weakest: one case.

## Questions for the author left by this close

1. Merge 1 to 3, some, or none?
2. The next work. Candidates: the preset a pack opens with, in place of the testbed's action (recommended); one cull for
   a list's layers; the store's pose kept once, not twice.

Answered: 1 all; 2 not yet.

## Decided by the author

Decided by the author: merged: "Add all 3".

Applied in `.scaffolds/graphics/principles/README.md`: 1 in "A lighter loop"; 2 in "A frame's time comes from the kept
script"; 3 in "A fix is seen where its defect was seen".
