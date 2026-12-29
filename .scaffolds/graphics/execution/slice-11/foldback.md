# Fold-back: what slice-11 taught

Levels of color: one metric for layers and colors (size on screen), levels by group, by target and by copy, residue
names and secondary structure in packs, caps made cheap; beside them structures' cartoons from control points and levels
of detail by default. It ran in the orchestrator's session under the instance's lighter loop, no lanes, a fresh review
for each step.

Each proposed change is one item the author decides. The codes: **P** principles, **D** a design, **S** a package
`_spec`, **C** a check, **L** the next loop file and `_method/`.

## A. What each gate, lane and use found, by kind

From [findings.md](findings.md); approximate where a step's notes do not count.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| fresh reviews | about 25 | 0 | — | tests that could not fail; a first fix dearer and worse than its second (the ribbons) |
| the author's use | 5: Safari, surfaces missing, a folded tube, a camera reset, far copies' scattered colors | 3: carbons' color, the kinds in packs, the mesh and the tube alike | defaults of levels and overlap | two answers of the orchestrator's questioned, both rightly |
| the orchestrator's images, on and off the store | 5 | 0 | — | — |
| the last gate (visual suite) | 2, both of defaults changed in the work | 0 | — | three files past their size |
| measurements | 2: the caps' two causes | — | — | the full cell on the store could not be timed (the card's memory full) |

The counts say:

- **Reviews and the author's use found most.** What the author found was seen in motion, on another device or in a large
  scene: no still picture of a test showed it.
- **Defaults did the most harm late**: turning on tubes and levels for every structure broke two things only the full
  visual suite saw, many steps later.
- **One kind of defect came back**: a value or a sphere that belongs to a copy's target taken of its object, its level
  or its path instead (four bugs).

## B. What this work taught

1. **A changed default runs the visual suite's cases of its kind.** (P)
   - Proposed: a step that changes a default, of a param or of the visual chosen, runs the visual cases that draw that
     kind on both backends at its close.
   - Why: tubes and levels of detail by default framed a cartoon otherwise and emptied small units' surfaces. Every
     test, image comparison and review of those steps passed; the last gate found both.
   - Where: a clause of "Gates run what their stage reached" in `principles/README.md`.

2. **A copy is one target's in every kind, level and path.** (S)
   - Proposed: two rules of the spec. What decides a copy's distance and level is one sphere, its target's, the same for
     every kind, level of detail and path. A value that targets drawn as one object can differ in is in the merge key or
     read by target, never the first target's.
   - Why: a sphere a level left copies undrawn; a sphere about the particle changed levels up to 127 Å off; sides and
     groups' offsets of the first target were drawn for all. `slice-10` found two more of the kind.
   - Where: `packages/graphics/_spec/levels-of-detail.md` §1 and `particle-store.md` §2, as rules, the cases there now
     under them.

3. **"Inherent" is shown, not said.** (P)
   - Proposed: a difference between the two paths is called inherent only with its cause named and what undoing it would
     cost.
   - Why: the store's level sphere was written down as inherent; the author asked again, and it took no memory and no
     time to remove. Sides by the first target were next to be left the same way.
   - Where: a clause of "On and off the page store alike" in `principles/README.md`.

4. **A trial is believed with its picture.** (P)
   - Proposed: a trial build that is timed has its picture compared with the untouched build's in the same run, at one
     given camera, and no program is stopped by a time limit within a run counted.
   - Why: a trial of the caps showed 1.5 ms gained because the cap was gone; the store's caps showed no gain at a camera
     that did not cut them; pages were cut off by the limit of the command and looked like crashes.
   - Where: a clause of "A frame's time comes from the kept script" in `principles/README.md`. With the script this is
     the author's "note how to properly do measurements".

Nothing is proposed for the shared method.

## C. The earlier fold-backs' rules, checked against this work

| Rule | Verdict |
|---|---|
| `slice-10` B1 frame times by the kept script | held, amended by B4 |
| B2 an odd figure or a flaky test explained first | held in part: the draw count test's failure given its likely cause, not reproduced |
| B3 a fix seen where its defect was | held: the author's own scenes looked at again |
| B4 on and off the store alike | held, amended by B3 |
| B5 a step without a lane runs the size check and budgets | not held: three files passed their size again, found at the last gate |
| B6 a test of an empty device has its own context | not used |
| `slice-9` B3 gates run what their stage reached | amended by B1 |
| B5 parameters enable, defaults lean finer | held (`refineOnDemand`, the level fade) |
| B6 look trade-offs from images | held |
| B10 the lighter loop | held; the reviews of a fix round are now usual, and found defects (the ribbons, the last gate's) |
| A fold-back at every close | held |

The method's rules this work had no use for: lanes and their briefs, merges, threads, the novice pass (two closes in a
row); a design gate's code mocks, the browser tier's widths and themes (three).

## D. Not proposed

- **Tube and mesh in parity**: a rule of `geometry.md` §5 already, at the author's word.
- **The size check forgotten again**: the rule stands; the next checklist names it at each step.
- **Looking in motion**: a kept tool that moves the camera over a hand-over and counts what is drawn. Two tests do it.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 finds a default's harm at its step; B2 names the kind of defect that came back; B3 and B4
   close two ways a wrong statement was reported.
2. **What it rests on, negated.** B1: the visual cases are too slow or too noisy for a step. B2: a rule in a spec is not
   read where the next value is added.
3. **The negated world.** The cases of surfaces, cartoons and tiles took under two minutes on three profiles. B2 is the
   weakest: no check reads the merge key.
4. **Both held.** B1 is limited to a kind's cases. B2 is carried as a rule without a check.

## Questions for the author left by this close

1. Merge B1–B4, some, or none?
2. The testbed's action (Visual Effect, what a pack opens with): kept through `slice-12`, whose plan sets a ball & stick
   preset by it and whose frame times need it (recommended), or removed now?

Answered: 1 all; 2 kept through `slice-12`.

## Decided by the author

Decided by the author: merged: "Yes" (to: merge all four rules and keep the Visual Effect action through slice 12).

Applied: B1, B3 and B4 as clauses of "Gates run what their stage reached", "On and off the page store alike" and "A
frame's time comes from the kept script" in `.scaffolds/graphics/principles/README.md`; B2 as a rule in
`packages/graphics/_spec/levels-of-detail.md` and a clause in `particle-store.md` §2.
