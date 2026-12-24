# Fold-back: what slice-13 taught

Ambient occlusion drawn without the artefacts found in it (a contour at the near plane, a depth too coarse for a large
range, a flat surface occluding itself, a normal that changed with the far plane) and cheaper where no frame changes.
Of 12 failures, the author found 1 (the report), the orchestrator's own review 4, the measurements 3 (the bias's cost,
the tiles' seam, the normal's far-plane choice: each by a test or a timing run after an item), the independent review 4
(one in the shaders, three in the tests). No design, no lanes, no novice pass: every item small or normal, on the
author's word after each.

## Proposals

1. **A threshold states the figures it stands between.** Changes: none replaced; a line in the instance's manifest
   under its tests. A test's bound carries, beside it, the figure measured with the change and the one without. Why:
   the review found three bounds whose passing figure was nowhere (a tile count tightened from 60 to 20 measured 1);
   a later failure then cannot be told from a narrow margin. Costs: two numbers in a comment a bound.
2. **A change to a shader written twice is drawn on both backends before its commit.** Changes: the manifest's "What
   must be drawn to be shown is shown on WebGPU or the native GL backend" becomes "on both where the shader is written
   for both". Why: the normals' change passed on WebGL and failed on WebGPU; the first items had no WebGL test until
   the fifth commit. Costs: the second suite's run, about two minutes an item.

## The rules as used

- Size decides the process: used as written; nothing here was core.
- Checks, each once: the touched tests after every item; the scaffold's checks only at the close (the folder was
  written after the work).
- A check that passes where something changed is a finding: used for every saving (byte-identical frames) and every
  fix (a test red before).
- Research, the novice pass, lanes and briefs: no use here.
- The plan written once before the work: not followed, the plan was written after; the template allows a work that
  starts on the maintainer's word alone.

## Decided

Decided by the maintainer: merged: "merge both and commit"

Applied: 1 as "A bound states the figures it stands between", 2 as a clause of "Drawing shown where it must be" and its
why, both in `.scaffolds/graphics/principles/README.md`; 2 also in step 5 of `.scaffolds/graphics/AGENTS.md`.
