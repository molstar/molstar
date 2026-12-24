# Plan: slice-13

Work id `slice-13`. **Occlusion without artefacts**: the screen-space ambient occlusion (`SsaoPass`, its blur and its
upsampling, on WebGL and WebGPU) drawn without the artefacts found in it, cheaper where that changes no frame. It
started on the author's word alone, from a report ("occlusion artefact, thin light line. happens for small structure
but more pronounced in bigger ones. independent of occlusion resolution, samples, blur reach, depth bias as far as I can
tell"; "i see it in webgpu and webgl2"), then a review the author asked for ("a general review of the occlusion code
for correctness (no artifacts), performance and quality"), its items taken one by one as the author picked them. Written
after the work, as its record of what was decided; the items are [checklist.md](checklist.md), what each found is in
[findings.md](findings.md).

No work before it in this area: the post-processing passes join the scaffold with it. None planned after.

## Done when

- A surface at the near plane, a flat surface and a scene of any depth range are occluded the same on both backends,
  each by a test that draws it (`webgpu-occlusion-near-contour`, `webgpu-occlusion-samples`, `webgl-occlusion`).
- What the near plane clips takes no occlusion.
- Nothing the work made cheaper changes a frame: byte-identical before and after, or a test of the bound it relies on.
- An independent review of the changes read, its findings verified and fixed or listed.

## The designs

None: no public API, no new rule a later work builds on. The area has no design file yet; one is written when a work
changes how occlusion is built, not what it gets wrong.

## Stages and lanes

All items small or normal, done by the orchestrator on the work's branch, a commit each, the author choosing the next
after each: a fix needs its picture or its number first, a saving its timing.

### Stage 1: the reported line

- Small: the near plane's marker in the packed texel; its regression test; what the plane clips unoccluded.
- Gate: the author's saved state drawn without the line.

### Stage 2: the review's items

- Normal: the packed texel's depth at 24 bits.
- Small: the blur's exit on the background; fewer depth reads a pixel.
- Normal: a flat surface's self-occlusion (the sample's depth taken along the pixel's tangent plane).
- Small: a kernel for each multi-sample that draws its own occlusion.
- Small: a WebGL test of its own.
- Small: the normal from adjacent pixels, never through what is no surface.
- Small: only the depth levels in reach of the kernel built.
- Gate: an independent review of all of it.

## Research

None.

## Measurements

No budgets set before the work. What was measured, and where, is in [findings.md](findings.md): frame times on WebGPU
through the headless plugin (a spacefill of the repository's example structure at 3072², the best of 4 runs of 40
frames), differences between frames as counts of 8-bit values.

## Gate 0

None held: the work started on the report.

## Risks, and out of scope

- The WebGL and WebGPU shaders are kept alike by hand; the tests compare behaviour on each, not the two images.
- Out of scope, each decided by the author: the sample count as a uniform (timed: 2 to 4% a frame slower, for a hitch
  once a value; "Ok so no to 2"); the multi-scale kernel's levels at lower resolutions (at most 1.5 times the single
  scale's cost); a resolution that follows the view ("not worth the complexity"); a guard band on the canvas ("guard
  band is too expensive for realtime"; samples past the viewport stay clamped: "keep it clamped").
