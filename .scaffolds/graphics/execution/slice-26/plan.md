# Plan: slice-26

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-26`. **Illumination close to the spheres of a large model**: a turning frame, hovered or not, at a third
of its time or less, the image the same. Asked by the author: "illumination is slow with spheres at mesoscale size
especially when close - analyze and plan performance improvements", and "the combined sphere illu perf work should be
done as a slice".

Before it: `slice-17` to `slice-20` (illumination that lights right). `slice-25` (large packs open faster) runs beside
it, in other files.

## What is slow

In the author's view (a viewer, WebGPU, turning, something hovered) a frame takes 61 ms with illumination and 6
without. Of the 61: the two inputs of the trace 33, marking 18, the trace 9.5.

The benchmark shows the same: `postsynstubby_2`, a packed synapse of 0.52 M particles as spacefill, RTX 4070 Ti, WebGPU,
2560 × 1440, turning, one ray a pixel, Hi-Z on; ms a frame; the zoom a part of the whole view's distance.

| Zoom | Without illumination | With | Its input by the raster | And the thickness |
|---|---|---|---|---|
| 0.3 | 6.5 | 45 | 33 | 19 |
| 0.1 | 11 | 79 | 60 | 33 |
| 0.03 | 12 | 74 | 51 | 30 |

Where it goes at zoom 0.1, ms on the GPU, and what a prototype (removed) made of it:

| Pass | Before | Prototype | Why it is slow |
|---|---|---|---|
| Tracing input, both phases | 31 | 12 | impostors: the sphere raster draws the opaque pass alone |
| Thickness (the farthest back faces) | 41 | 16 | impostors too, and nothing may be culled by occlusion |
| Marking's depth, while something is marked | 41 | 0.05 | the scene drawn again, though the input's depth is there |
| Trace, 1 ray | 3 | 3 | |
| Trace, 8 rays | 23 | not tried | the rays climbed to at rest, half of them kept while the camera moves |
| Denoise, compose | 1 | 1 | |

**Why close is worst**: an impostor writes its depth, so the GPU cannot reject a hidden one before shading it. Close up a
sphere covers more pixels, and every sphere along a pixel is shaded. The raster keeps the nearest in a compute kernel
and shades a pixel once.

The prototype's image at zoom 0.1: 271 of 3.7 M pixels off by more than 5 %, scattered. The thickness itself, clipping,
solid interiors, stereo, tiles and the page store were not compared.

## Done when

- The budgets below are met, and without illumination nothing is slower.
- The input's and the thickness's targets are the impostors' within a bound that states its figures: with clip objects,
  solid interiors, a view of part of the canvas, tiles, on and off the page store (both eyes: illumination draws a
  stereo view by its middle camera, on the TODO).
- Marking under illumination draws the scene again only where the input's depth lacks something.
- No first frame lacks spheres or compiles a pipeline.
- The author has judged the rays of a turning view by pictures.
- How the quality adjusts itself, and the settings it works with, are gone over as a whole (QUALITY): what stays has its
  reason in `effects.md`, section 4, what changes was agreed at Gate 2.

## The design

1. **Marking reads the traced input's depth** (MARK, built): the input's opaque depth, and its transparent layer's where
   one was drawn, go to the marking pass as the draw pass's do, with the jitter of the sample the input was drawn with.
   The depth pass stays where the debug or pointer helpers drew into that depth, and where it stayed before.
2. **The tracing input by the sphere raster** (INPUT): the raster is prepared after the cull, as the draw pass does, and
   resolved before the impostors of both phases, in the `tracing` variant: `SphereRasterPass.resolve` takes the variant.
   The kernels do not change, nor the shader: the resolve gives the impostor's inputs, the variant's outputs follow. The
   raster is finished before the thickness is culled, in frames of one phase too. The resolve's pipeline is asked for
   with the pass's others.
3. **The thickness by the sphere raster** (THICK): the kernel gets a flag for the back: the far hit in place of the near
   one, the bits of its depth turned around, so that the same atomic maximum keeps the farthest. A uniform of its own
   (the prototype borrowed one). The culler is given the raster's split for whole views too. No occlusion, neither the
   culler's nor the raster's own. A far hit clipped away is no back face and a solid interior has its cap, as the
   impostors draw them.
4. **Fewer rays while slow frames move** (RAYS, by Gate 1): a moving camera draws first iterations alone, whose rays stay
   at half of what the view climbed to at rest, however slow the frames. They get a limit of their own, lowered where two
   in a row miss `targetFps`, raised where they are faster, never above that half. At rest nothing changes.
   Replaced by Gate 2's.
5. **The automatic quality and the settings of quality** (QUALITY, a step of its own on the author's word): gone over
   together, measured before anything is designed. Below.

1, 4 and 5 are for both backends; 2 and 3 for WebGPU with 64-bit atomics, where the raster runs.
2 and 3 change the agreed design of the raster ("the opaque pass only"): `design/sphere-raster.md` takes them at Gate 0,
`design/marking.md` what hides a mark (1; it says nothing of it yet).

## Stages and lanes

### Stage 0: marking

- **MARK** (small, done before the gate, on the author's word: "Marking fix"): design 1.
- Gate 0: the questions below.

### Stage 1: the raster

- **INPUT** (core): design 2. The benchmark's cases with it: zoom 0.3, 0.1 and 0.03, still, turning and hovering.
- **THICK** (normal, after INPUT): design 3.
- One review of both.
- Gate 1: the pictures and times of a turn; the same turn at 1, 2, 4 and 8 rays, and by them RAYS or not.

### Stage 2: the quality

RAYS (design 4) is no lane of its own: Gate 1 put its limit into QUALITY (the author: "In the quality step").

- **LOG** (small): what a canvas does today, in a browser: rays, steps, refinements and the time of each frame.
- Gate 2: the rules and the settings, by LOG's figures and pictures.
- **QUALITY** (core: a default or a setting may change): what Gate 2 agreed, `effects.md` in the same commit.
- **QUARTER** (prototype, after QUALITY): one pixel in four in a turn where one ray of the fewest steps misses the time.
- Gate 3: its pictures and times: kept and built, or a TODO.

### Last

- LOOK: the author's view, the largest packs on and off the store, a small model. Gate: last. FINALIZE.

## The automatic quality and its settings

What there is, read in the code and the rule run by hand with its defaults (`getAdjustedProps`: `rendersPerFrame` 1 to
16, `targetFps` 30, `steps` 32, `refineSteps` 4, `maxIterations` 5, so 32 iterations a rest). LOG confirms or corrects
it:

- **A moving view is not adjusted**: half the rays its last rest ended with, rounded up, 12 steps, 1 refinement, however
  slow its frames.
- **At rest it climbs a step a frame**, the 20 steps first, then the refinements; the second ray comes at iteration 24.
- **So an image depends on what came before**: where every frame is fast, the first rest has 68 rays a pixel in all and
  ends at 9 a frame (a turn then has 5); the second has 480 and ends at 16 (8).
- **It outlives what it was fitted to**: another model or canvas size keeps it (`resetQuality` is called by tests alone).
- **It fills the time it is given**: a rest climbs till a frame takes 33 ms, so a view at rest is as slow as allowed. The
  time is from draw to draw, with the display's pace and all else the page does.
- **Two floors are no settings**: three eighths of `steps`, and one refinement.
- **The settings are on two sides in Struct\***: iterations, rays and frame rate are the device's; steps, refinements,
  bounces and denoise the look's, though the adjustment lowers two of them.
- **Nothing says "better" or "faster" for all of it**: a dozen numbers, and beside them the canvas's own
  (multi-sampling, `pixelScale`, occlusion's samples), which nothing adjusts.

What Gate 2 answers, each by LOG's figures or by pictures:

1. What a turning view starts with, what lowers and raises it, and its least (Gate 1's pictures).
2. What is raised first: which of rays, steps, refinements and bounces shows most for a millisecond.
3. What is kept from one rest to the next, and what starts it over.
4. Whether a still view climbs to the same image each time, and how slow it may make the page.
5. The settings: which stay, their defaults, which side each is on, and whether one choice of quality stands over them.
   Defaults lean to the finer quality, as decided before.

**LOG's scenes**: from a fresh start one rest, a turn, a second rest, a turn; a slow turn from a climbed rest; a small
model, then a large one; the canvas made larger. In the installed Chrome, WebGPU and WebGL2: the headless benchmark does
not wait for the GPU, so it climbs always.

**Not in it**, unless the author says so: atoms made coarser by the time a frame takes (`lodPixelSize`; the author: not
for now), and what "Out of scope" lists.

## Measurements

By `scripts/benchmark.mjs`, whose cases know illumination; its figures are compared with its own alone, not with
`scripts/frame-times.mjs`'s. The view of the tables above:

| What | Before | Budget | Stage |
|---|---|---|---|
| Turning, zoom 0.3, 0.1, 0.03 | 45, 79, 74 ms | 21, 36, 33 ms | 1 |
| The same hovered, zoom 0.1 | 121 to 132 ms | 2 ms over not hovered | 0 |
| Without illumination | 6.5, 11, 12 ms | the same | 1 |
| WebGL, turning and hovered, zoom 0.1 | 94 to 100, 133 to 136 ms | not slower; 2 ms over not hovered | 0 |

In the author's view this comes to about 15 ms for the 61, by the same ratios.

## Gate 0

**Agreed**, all four as recommended (the author: "Go as recommended", "Commit the marking fix, then build tracing input
and thickness; rays decided by pictures").

1. **How far?** Recommended: MARK, INPUT and THICK, then RAYS by the pictures of Gate 1. MARK alone leaves a turning
   frame at 79 ms.
2. **The raster draws more than the opaque pass**: the agreed design changes, and `sphereRaster` and its limits then hold
   for illumination's inputs too. Recommended: yes, with no new param: `off` turns both off, `only` tests both.
3. **The rest of the thickness**: after THICK it is still half of the inputs' time (16 of 28 ms). Copies wholly in front
   of the farthest back face could be left out by a second pyramid, seen from behind, which helps devices without the
   raster too; half the resolution is visible. Recommended: neither here; the first to the TODO, with THICK's figures.
4. **Commits**: the go covers commits on this branch, an item each, never a push. Recommended: yes, MARK's first.

## Gate 2

**Agreed**, all six as recommended (the author: "build the new rule, then prototype quarter-pixel tracing"). The author's
two conditions: the rule works for small models and weak GPUs, and a view at rest is taken over at any
time without a hitch. Today's rule fails the second ([findings.md](findings.md), "Taking over"), so they come first:

1. **Never far ahead of the GPU**: at rest the next iteration waits for the last one's end; in a turn at most two frames
   are unfinished. While illumination is on; nothing else of the canvas changes. The canvas asks after each frame to be
   told of the GPU's end (`waitForGpuCommandsComplete`, no thread waits) and counts those not ended; a display frame
   over the limit draws nothing, the image shown stays. The controls run on, so the next frame drawn has the newest
   camera. Not for images, synchronous or forced draws, a host's own frames, XR; not on WebGL1, which has no fence. A
   lost context sets the count to none.
2. **An iteration at rest stays within `targetFps`' time**, by times of the GPU's end: raised only after two frames that
   ran alone and agree, at most doubled and only where the doubled time still fits, lowered at once by as much as needed.
   Every rest climbs from the turn's quality.
3. **A turn**: full steps and as many rays (1 to 4) as take about 8 ms, by the time a ray took at rest; where one ray
   takes longer, fewer steps, down to today's 12. So a small GPU keeps today's light, a fast one gets the still image's.
4. **Started over** with another model or canvas size.
5. **Settings**: none new, no default changed.

This leaves a small GPU at some 9 frames a second in a turn (one ray of 12 steps is 90 of 111 ms), though a third as late.
6. **A lane of its own for it, after QUALITY**: where one ray of the fewest steps misses the time, a turn traces one pixel
   in four and fills in along surfaces, about 50 ms (estimated); at rest every pixel. By pictures before it is kept.
   Recommended: yes. It was out of scope before.

A candidate of 1 to 3 ran in the built viewer, patched from outside, on both GPUs with WebGPU.

## Last gate

Passed: 1, prototyped first, then finished (the author). What to do about the thickness of the largest packs, more than
half of a turning frame (LOOK):

1. **Leave out what is hidden from behind** (BACK, core, WebGPU): copies wholly in front of the farthest back faces are
   not drawn, by a second depth pyramid in two phases, as the front's. The image stays. Its figures and what the
   prototype taught are in [findings.md](findings.md).
2. **Another thickness for large models**, a fixed one: not taken, `auto` stays.
3. **Neither**: not taken.

**The density grid is optional** (the author): `hiZ.occluderGrid`, on by default, one switch for both sides. From behind
it hides at an optical depth of 7 at most.

After it, two prototypes of the author's ideas ([findings.md](findings.md)):

- **A thickness limited by how far a ray goes** (`rayDistance`): dropped. A crowded cell got far too bright, its back more
  than its middle, and to the author none of the pictures looked right, today's too dark.
- **Hidden space by the density grid** (GRID, core, WebGPU): taken, held against light cast at the atoms themselves. The
  front's thickness is a setting of its own, 32 Å, and goes by the material's density. Wide views stay too bright.

## Known risks

- **`slice-16`** (glass and shadows, not merged) changes `renderer.ts` too, where INPUT and THICK ask for the raster:
  whichever merges second adapts.
- Without 64-bit atomics (WebGL, some devices) only MARK and RAYS help.
- The raster's values change per view: an input's prepare must not leave them for the opaque pass's draw lists.
- The largest packs are still slower with illumination than with a fixed thickness, by up to 2.4 times (BACK's figures).

## Out of scope

A fixed thickness as the default: `auto` stays, by an earlier decision (a fixed 256 Å takes the frame at zoom 0.1 from 79
to 33 ms today, as a setting). A trace of one pixel in four on small GPUs (on the TODO), unless Gate 2 takes it in.
