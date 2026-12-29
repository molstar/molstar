# Fold-back: what slice-19 taught

An emitter's own light counted once with illumination, and a fix of ambient occlusion measured and dropped. Small: no
design, no lanes, no review. Of 2 failures put right, the independent review of `slice-17` and `slice-18` had found
none: one was read in the code before it, the other shown by the new test on WebGL.

## Proposals

None. What was learned is in rules that stand:

- **One view is no finding.** The occlusion's fix was recommended on a single view (2.57 to 1.72 levels); over 33 cases
  it gives no smaller error (4.60 to 4.92). "A bound states the figures it stands between" asks for the reference of a
  figure, and the plan's measurement over many cases came before anything was built, as a plan's should.
- **The same test on both backends** found a defect that reading had missed: the plan said that WebGL's formulas are the
  same. "Drawing shown where it must be" asks for it already.

## Decided

Decided by the maintainer: not merged: nothing was proposed
