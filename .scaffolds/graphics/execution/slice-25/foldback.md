# Fold-back: what slice-25 taught

Large packs open faster: surfaces and cartoon meshes made on the CPU in short turns, the nearest first, a faster mesher,
a pack seen by its surface first. In the orchestrator's session under the instance's lighter loop, no lanes; the draft
reviewed once, two reviews of the code. The code: **P** principles.

## What found the failures

From `drafts/figures.md` and `drafts/design.md`.

| Source | Found | Of them |
|---|---|---|
| the figures before any design | 2 | without WebGPU 12 of 15 s for meshes no whole view draws; a jump that froze `master` for 22 s, which the first trial made worse |
| the review of the draft | 13 | four answered at once by the coarsest cartoon in the octahedron's place |
| the figures while it was built | 1 | levels each merged whole for every mesh made: slower in all than `master`; the far stage took them instead |
| the pictures compared with `master` | 1 | older: the insides of surfaces unlit, on both backends |
| the review of A to C | 11 | most of one cause: "made, not drawn yet" was a state other updates did not know of |
| the review of that, and of D | 7 | an update that fails midway, letting go lost, an export given up, two calls between D's two commits |
| the figures after each merge of `master` | 1 | of `master`'s: two pipelines take twice as long to compile |
| the author's look | 0 | |
| the last gate | 2 | both in tests: a race, five picture cases that did not say what they need |

- **Most of what the code's reviews found was in what happens between two turns or two commits**, of this work's own
  making: the freeze was gone, and what it had kept apart now met. Three of the first review's were older.

## Proposals

1. **What is left between two turns is listed, and each thing that can come there is tried.** (P) Work cut into turns
   or commits names the states left between them, and for each what an update, one that fails, a clip, letting go, an
   image and an export find and do; a test each where the answer is not "nothing to do". Changes: a clause of "A fix is
   seen where its defect was seen" (its list of what a visual is updated by). Why: the two reviews above; the
   draft said why turns are tasks of their own and not what is there between them. Costs: a table in the draft, some
   six tests.
2. **A new picture case runs once on every profile.** (P) `scripts/visual-tests.mjs --all --filter <the case>` before
   its commit. Changes: a clause of "Drawing shown where it must be". Why: five cases of two merged works draw spheres
   without saying so, and on WebGL1 without extensions 74 cases failed at this gate; the default run has three of seven
   profiles, CI the smoke cases alone. Costs: half a minute a case.

Nothing is proposed for the shared method.

## The rules as used

| Rule | Verdict |
|---|---|
| a trial before the design | held: two, both thrown away, each turned the draft |
| one review a lane and one of its fixes | held: the second found 7, six fixed, none looked for after |
| a faster way compared with the one before it, by its result | held: the same triangles by corner over 11,200 random tubes and three packs, again after `master`'s own change of the mesher |
| an item that makes one time shorter shows the others | held, and needed: it ended the first way to build C |
| a test fails with its fix undone | held for the second review's fixes, each; not written down for the first's |
| an odd figure is explained first | held: the slower end with WebGPU after the last merge, to the pipelines; the test that failed at the gate, by a delay put in |
| memory no higher | held by the trial's figure (a jump's heap 8.6 to 3.6 GB), not measured again as built; near meshes keep within their setting |
| older faults to the TODO | held but once: the unlit insides were fixed, as the pictures could not be compared without |

Not used: lanes, briefs, merges of lanes, threads.

## Questions for the author left by this close

1. Merge 1 and 2, or which?
2. What is next: `state.md`, "Next".

Answered: 1 both merged; 2 open.

## Decided by the author

Decided by the author: merged: "Yes" (to: add both rules, close the slice and commit).

Applied in `.scaffolds/graphics/principles/README.md`: 1 in "A fix is seen where its defect was seen", 2 in "Drawing shown
where it must be".
