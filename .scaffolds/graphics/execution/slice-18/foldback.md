# Fold-back: what slice-18 taught

Each light by rays of its own, on by default; reflected light no longer too dark; rays that find thin things. Of 9
failures put right the author found 1 (the dark line where atoms meet, in a picture), the orchestrator's pictures 2 (the
facets of coarse meshes, dark patches on a large cartoon), figures against exact light 2, the independent review 3, a
timing run on WebGL 1. No design, no lanes, no novice pass.

## Proposals

1. **A shader written for both backends is timed on both, where it is timed.** Changes: a clause in "Drawing shown where
   it must be", in the instance's manifest, beside "is drawn on both before its commit"; no rule more. Why: times were
   read on WebGPU, on WebGL once a stage. The fixes after the review took nothing on WebGPU and 4 to 39% on WebGL.
   Looking for the cause found that Direct3D's compiler makes every read by derivatives, also in a branch not taken: the
   trace had taken about twice as long as it must, since before `slice-17`. Costs: a run in an installed Chrome, a
   minute or two a change that is timed.

## The rules as used

- Gates decide direction, not numbers: the trace was over its budget of time (0.89 for 0.70 ms), and the author decided
  on the pictures and the figures.
- A default by pictures, leaning finer: held ("Switch on").
- One review, its fix round not reviewed again: held; each of the six fixes has its test.
- A budget names the figure it starts from: it was the prototype's, whose march had neither of two rules that the built
  one needed. A prototype's time is a budget only for what the prototype does.
- Lanes, briefs, the novice pass, a design: no use here.

## Decided

Decided by the maintainer: merged: "Merge both first"

Applied, with `slice-17`'s: a clause of "Drawing shown where it must be" and its why, in
`.scaffolds/graphics/principles/README.md`.
