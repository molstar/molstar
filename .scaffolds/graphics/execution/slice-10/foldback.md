# Fold-back: what slice-10 taught

A copy's visual effects: layers handing over by distance through one API and a testbed in the viewer, then the page
store brought to the cost and features of a list drawn off it. Stage 0 (COMPOSE, TESTBED), Stage 1 (CULL, MEET, BUILD,
RESET), Stage 2 (PARITY in ten steps, OVERLAY, ALIKE), the last gate. It ran in the orchestrator's session, with no
lanes and one fresh review for most steps, and was the first work under the instance's lighter loop from its start.

Each proposed change is one item the author decides. The codes: **P** principles, **D** a design, **S** a package
`_spec`, **C** a check, **L** the next loop file and `_method/`.

## A. What each gate, lane and use found, by kind

From `findings.md`; approximate where a row lists items without counting them.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| fresh reviews | about 30; none in two steps (index colors, stage rows) | 2 | — | tests that could not fail; units wrong in comments |
| the orchestrator's own checks (frame check, images, the viewer) | about 10: a range with a min and no max drew nothing; surfaces drawn too large by a stale row; a density grid hiding what is drawn | 3 | the element colors' jump | a fix that passed its tests and did nothing in the viewer |
| the author's use | 2: a fade while zooming; Banded still slow on the store | 2: the element colors' size a param; one metric for visuals and colors | — | — |
| gates | none in what is drawn | GATE 1: the store's cost | — | GATE: last: a popping figure 1 % up since MEET, two tests failing by a shared context, a leak on such a context, a worker's crash, three files past their size |
| measurements | 2: stage rows and draw lists written every frame | — | — | several figures reported and withdrawn |

The counts say:

- **The fresh reviews found most**, as in slice-9.
- **The figures were the least reliable source**: several were reported, then found to be the method's fault.
- **The last gate found what earlier steps had caused**: the popping figure moved at MEET and was read at the end.

## B. What this work taught

1. **A frame is measured by one kept script.** (P)
   - Proposed: a script in `scripts/`, made from this work's scratch one, and one line of the instance: a frame time
     reported comes from it, or says how it was read. It measures finished frames, three in flight, with every other
     loop stopped and the frames drawn counted; one camera for every build and path; levels settled; a fresh page a
     case, two runs at least, the builds in turn; the CPU's part and the draw calls beside the time.
   - Why: frames ticked by hand, the canvas's own loop with and without the display's rate, and a second loop drawing
     each gave a wrong figure that was reported (`drafts/foldback-notes.md`), one of them a gap of 1.7 times that did
     not exist. A rule alone leaves each of these faults to be avoided by hand every time.
   - Alternative: the rule alone, its seven points in the instance's manifest.
   - Where: the script; a new line in `principles/README.md`. The scratch script sets its scene up through the testbed's
     action; without that action it needs a way of its own (`setParticleLayers`).

2. **An odd figure or a flaky test is explained before it is dropped or reported.** (P)
   - Proposed: a figure that moves the unexpected way, or a test that fails once, is given its cause (one change undone
     at a time, or what it shares counted), or is written down as unexplained; it is called neither noise nor the
     product's fault before that.
   - Why: the stage rows' 351 ms were first taken for the script's, and were a defect; `isg_mature`'s gap was taken for
     a defect, and was the script's. Two flaky tests had one cause, found by counting the surfaces their context held.
   - Where: a line beside B1's in `principles/README.md`.

3. **A fix is seen where its defect was seen.** (P)
   - Proposed: a fix's test fails with the fix undone, and the defect's own view (the viewer, or a real frame) is looked
     at again; a fix that has no such proof says so.
   - Why: ALIKE's first fix passed its tests and changed nothing in the viewer. Undoing fixes showed which had no proof
     (the ghost lists, the store's half of a wait).
   - Where: this work's `loop.md` line "A proof is shown against its regression" moves to `principles/README.md`, with
     the second half added.

4. **On and off the page store alike.** (P)
   - Proposed: a change to how particle targets are drawn is made and tested on both paths. They have the same features
     and comparable cost; a difference is explained and inherent to the method, or it is a defect.
   - Why: the author: "on and off store should have comparable perf and same features"; "Differences between store on
     and off are ok as long as they are explained and inherent to the different methods". Comparing the two paths found
     five missing features and a surface drawn wrong.
   - Where: a line in `principles/README.md`; the decision itself is in `design/page-store.md`.

5. **A step done without a lane reads what a merge reads.** (P)
   - Proposed: at the close of a step made on the integration branch, the file-size check and the budget tests its
     changes reach (popping, triangles) are run, as at a lane's merge.
   - Why: slice-9's rule sits in the merge step, and this work had no merges: three files grew past their limits, and
     the popping budget was passed at MEET, all found at the last gate.
   - Where: one clause of "Gates run what their stage reached" in `principles/README.md`.

6. **A test that expects an empty device has a context of its own.** (P)
   - Proposed: a test asserting that nothing is held does not share its graphics context with other tests.
   - Why: `webgpu-merged-arena-surfaces` and `webgpu-molecular-surface-path` each failed once in a full run, by surfaces
     other tests had left.
   - Where: one clause of "A leak's test counts what it holds" in `principles/README.md`.

Nothing is proposed for the shared method: each item is this instance's.

## C. The earlier fold-backs' rules, checked against this work

| Rule (slice-9's fold-back) | Verdict |
|---|---|
| B1 every limit forced | held: region room, raster chunks and class limits forced at small scale |
| B2 a thread measures its case first | no threads; followed in PARITY's steps at the author's word |
| B3 gates run what their stage reached | held, amended by B5: the popping budget was reached at MEET and not run |
| B4 a merge reads the file-size check | not used (no merges): amended by B5 |
| B5 parameters enable, defaults lean finer | held: `lodFadeBy`, the element colors' radii |
| B6 look trade-offs from images | held: the fades and the element colors |
| B7 a fix in the served bundle before it is reported | held; B3 here adds the look itself |
| B8, B9 a thread's steps and close | not used |
| B10 the lighter loop | held; no bug is known that a second review of a fix round would have caught |
| A fold-back at every close | held |

The method's rules this work had no use for: lanes and their briefs, merges, threads, the novice pass (one close in a
row); a design gate's code mocks, the browser tier's widths and themes (two).

No rule was found with two homes or disagreeing with another.

## D. Not proposed

- **A fresh review of every step**: the loop has it already.
- **The worker's crash, the leak on a shared context, the bloom picture**: in `packages/graphics/TODO.md`.
- **`principles-ids` reads no id on Windows**: a fault of the shared check, for its owner.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B1 and B2 close the source of the withdrawn figures; B3 and B5 write down what caught, or would
   have caught, late finds; B4 and B6 are rules already followed by the end of the work.
2. **What it rests on, negated.** B1: a kept script goes stale, or is wrong for everyone at once. B5: more checks a step
   slow the work the lighter loop sped up.
3. **The negated world.** The scratch script was itself wrong after it was thought right (the second loop), so B1's risk
   is real. B5 adds two reads a step; their time was not measured.
4. **Both held.** B1 keeps the count of frames drawn as its own guard, the check that exposed the last fault. B5 is
   limited to those two reads.

## Questions for the author left by this close

1. Merge B1–B6, some, or none?
2. B1: the script, or the rule alone?
3. The testbed's action: kept until the levels of color are done, or removed now?
4. The metric of the levels of color: size on screen, or distance?

Answered: 1 all; 2 the script; 3 kept until then; 4 in the next slice.

## Decided by the author

Decided by the author: merged: "all but 4 which should decided in next slice" (4: the metric, question 4).

Applied: B1 as `scripts/frame-times.mjs` and a line, B2, B3 and B4 as lines, B5 and B6 as clauses of "Gates run what
their stage reached" and "A leak's test counts what it holds", all in `.scaffolds/graphics/principles/README.md`.
Making the script found three more faults of timing by its count of frames and draws: a subject telling its last frame
at once counted as a frame, a loop started twice, and a canvas made smaller by the viewer's panels (2.5 ms for 4.5).
GATE 2's figures are of that smaller canvas, on both paths alike.
