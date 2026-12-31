# Fold-back: what slice-20 taught

Light from a room or an image, on both backends and in Struct\*. No design apart from the plan, no lanes, a review by
two agents that wrote none of it. It found eleven defects; the tests against exact light had found none of them.

## Proposals

1. **What a change reaches is run before its commit.** An addition to "Drawing shown where it must be": a new or changed
   param of the canvas or the renderer runs `packages/struct` too, which has a row for each
   (`features/canvas/look.ts`, `CanvasPropSides`); a change to what illumination takes or gives runs
   `webgpu-hdr-chain`. Why: `slice-19` ended emitters at white under tone mapping, the first commit of this slice failed
   three tests of Struct\*; both had run the tests of their own area alone. Cost: under a minute each, a line in the
   manifest.

What else was learned is in rules that stand: a review by who did not write it, figures against the thing itself, both
backends drawn and timed.

## Decided

Decided by the maintainer: merged: "Add and commit"
