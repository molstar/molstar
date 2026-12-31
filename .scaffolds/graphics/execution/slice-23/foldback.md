# Fold-back: what slice-23 taught

A cartoon drawn from its control points held against the built mesh, residue by residue. No design apart from the plan,
no lanes, two independent reviews.

## What found the failures

From [findings.md](findings.md).

| Source | Found | Of them |
|---|---|---|
| the author's look | 4 | lines at a lower quality; tubular helices too short, bent another way, their caps folded |
| the first review, of the first fix | 6 | two regressions of that fix, in the shader and its copy on the CPU alike |
| the author's list of cases to look into | 4 | all of them real: cyclic, varying sizes, coarse, missing backbone |
| the second review, of all of it | 10 | a regression of the slice's own; nine fixed |
| the figures by residue, while it was built | 3 | a ribbon turned the other way, a tube open at a cut, the bounding sphere |
| the last gate | 0 | |

- **The tests before it found none of them.** They held the mean of an image, and the shader against its copy: a defect
  in both passes that. The figures by residue against the mesh are the test now (`_spec/geometry.md`, section 5).

## Proposals

None. What was learned is in rules that stand:

- **One view is no finding.** The bounding sphere was reported short on made-up rings alone, by at most 0.5: it had been
  looked for there alone. On real chains it was up to 1.0, and 5.0 where sizes vary. The report was put right.
- **A fix is seen where its defect was seen**: the viewer showed the same as the tests, and that a lower quality is a
  finer grid on the GPU than the mesh's, by design.

## Decided

Decided by the maintainer: not merged: nothing was proposed
