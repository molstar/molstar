# Fold-back: what slice-27 taught

Asked as tests that pass on Windows, a review of the graphics tests' time and lanes, and a look at CI's times without a
GPU; tests that wait by the clock were added at the plan. In the orchestrator's session under the instance's lighter
loop, seven items, no lanes; one review of the whole change at its end. The code: **P** principles.

## What found the failures

From [findings.md](findings.md).

| Source | Found | Of them |
|---|---|---|
| the software renderer | 4 | "two frames alike" taken for settled; a count of frames that ran out before the pipelines were compiled; two tests that counted what others had left |
| breaking what a test is about | 0 | all twelve broken things seen |
| the review of the whole change | 10, two of them not faults | a wait that ended a pass too early; a time limit that never applied |
| running every lane, each alone | 1 | a medium test that made what the quick ones after it read |

- **The largest find was how much a GPU hides**: each of the four passed on one, every time.

## Proposals

1. **A drawing test is run once without a GPU before it is called done.** (P) A test of drawing that is new or changed runs
   once on a software renderer as well as on the GPU. Changes: a clause of "Drawing shown where it must be". Why: CI has no
   GPU, and what a fast one hides (a pipeline not compiled yet, a level made within a frame) fails there or, worse, checks
   less and passes. Costs: some minutes a change; the adapter's choice as an option of the test harness, a scratch file's
   here.
2. **A trim is judged by the time without a GPU.** (P) What is costly on CI is read there or on a software renderer, never
   on a GPU. Changes: a clause of "A frame's time comes from the kept script". Why: the two orders differ: samples and
   pixels cost next to nothing on a GPU, and much of a test's time on CI. Costs: none beyond 1.

Nothing is proposed for the shared method.

## The rules as used

| Rule | Verdict |
|---|---|
| a bound states the figures it stands between | held: each trimmed test has its passing and failing figure |
| a test fails with its fix undone | held, by breaking what each is about |
| an odd figure is explained first | held: the surfaces found left over were traced to the tests that leave them |
| one review, one of its fixes | one review; its fixes by the lanes alone |
| on and off the store alike | held: the sweeps run each option on both |

Not used: lanes, briefs, merges, threads.

## Decided by the author

Decided by the author: merged: "Add both rules".

Applied in `.scaffolds/graphics/principles/README.md`: 1 in "Drawing shown where it must be", 2 in "A frame's time comes
from the kept script". The software renderer is an option since: `pnpm test:native -- webgpu --software`.
