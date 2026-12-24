# slice-13: occlusion without artefacts

## Asked

1. A report with a picture and a saved state: "occlusion artefact, thin light line. happens for small structure but
   more pronounced in bigger ones. independent of occlusion resolution, samples, blur reach, depth bias as far as I can
   tell"; "i see it in webgpu and webgl2".
2. A regression test; whether what the near plane clips still takes no occlusion, and a test of it.
3. "Do a general review of the occlusion code for correctness (no artifacts), performance and quality. Suggest
   improvements and Contrast to other possible approaches."
4. The review's items one by one, each picked after the one before: the depth's precision; the blur's exit and the
   reads a pixel, with the sample count as a uniform only timed; the sample bias and the stills' noise, then the bias
   fix made cheaper; a WebGL test; the multi-scale kernel's cost looked into; a fresh review; the normals; the depth
   levels in reach.
5. An independent review of the changes; this record's work folder; the spec's section; the close.

## Decided

- The sample count stays a pipeline constant: the author ("Ok so no to 2"), on the timing (a runtime bound 2 to 4% a
  frame, a new pipeline 40 to 70 ms once a value). In `_spec/effects.md`, section 3.
- The canvas keeps reusing its occlusion across multi-samples: the author, who saw no difference toggling it; a kernel
  for each sample serves the images that draw their own.
- The multi-scale kernel's levels are not moved to lower resolutions: as recommended, its cost at most 1.5 times the
  single scale's.
- No occlusion resolution that follows the view: the author ("not worth the complexity").
- No guard band on the canvas ("guard band is too expensive for realtime"); samples past the viewport stay clamped
  ("keep it clamped"). In `_spec/effects.md`, section 3.
- No changelog entry: the line is not in a release (5.x packs the window depth).
- The rules the code follows are a section of the package's spec: the author ("write the spec section in effects.md and
  finalize").

## Delivered

| Item | What | Commits | Verified by |
|---|---|---|---|
| The near plane's line | the plane's marker no surface's depth; what it clips unoccluded | `c45c22e4a` | the same view at two far planes, largest difference 30 to 6; `webgpu-occlusion-near-contour` red before |
| The depth's precision | 8 bits of occlusion, 24 of view z, the same memory; markers and packing in the chunks | `51d06756b` | far plane 50 Å against 1,000,000 Å, values over 8: 2,293 to 20 (WebGPU), 2,309 to 41 (WebGL) |
| Cheaper, the same frames | the blur's exit on the background; 9 depth reads for the normal; view z from two rows | `ae1ce7ca2` | frames byte-identical on both backends; 2.21 to 1.25 ms mostly background at full resolution |
| A flat surface | a sample's depth along the pixel's tangent plane | `46563582d` | 14 to 31 of 255 darker before, 0 after, both backends; a tiled image against the whole: 42 values off to 1 |
| Stills | a kernel for each multi-sample that draws its own occlusion | `46563582d` | mean error against 256 samples at 16 multi-samples: 2.7 to 1.0 |
| WebGL | a test of the near plane and of a flat surface on the native GL backend | `62c2bf163` | both red on the tree before the work |
| The normal | adjacent pixels; never through what is no surface | `7f97a8399` | half against full resolution, mean error 14.4 to 10.6; far plane 50 against 110: 11 to 6 |
| The depth levels | only those in reach of the kernel built | `b4ffdb1a1` | 48 views byte-identical; 1.04 to 0.91 ms and 0.96 to 0.79 ms with the structure small in view; the bound's test |
| The review | thin cylinders' interiors at the near plane; the tests' setup and bound | `39f7efabd` | cut ball and stick, interior pixels occluded: 8 of 126 to 1; both suites green |

## Cost

Not measured by kind: one session, the orchestrator building, two read-only review agents at the end (about five
minutes each). In the packages 17 files, 1,091 lines added and 185 deleted before the spec's section; the WebGPU
occlusion tests about a minute, the native GL suites about two, each run after every item.

## Learned

- A marker in a packed value must be a value nothing else can take: the reported line and the review's cylinder gap
  were both a marker's range and a surface's meeting.
- A saving is proved by frames that are byte-identical, drawn after a view that would leave stale state: it found
  nothing, and nothing else would have.
- A change to a shader written twice shows on one backend only as easily as on both: the normals' change failed the
  near plane's test on WebGPU alone.
- Figures on white unlit spheres overstate what a lit, colored view shows: the kernels' gain measured 4 against 1 and
  was not seen in the viewer.
- Reviewers without the work's conclusions found what its own review did not: the cylinder interiors, a test that met
  its worst case by chance.

## Left open

In `packages/graphics/TODO.md`, "Ambient occlusion": a mesh interior's cap past the near plane's threshold; the far
plane's residual at 1,000,000 Å; the kernel's tangent parallel to a normal; the tangent plane over a clamped sample's
distance; the base bias in scene units; no test comparing the two backends' images; the kernel table's order across a
test worker's files; the near plane's test file in the quick lane. The first commit is published; the others are on the
work's branch.
