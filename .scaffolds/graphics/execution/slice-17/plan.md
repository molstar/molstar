# Plan: slice-17

Work id `slice-17` (`slice-14` to `slice-16` are taken by work not on `master` yet). **Illumination that lights right,
with less noise from as many rays**: the screen-space path tracing (`IlluminationPass`: its trace, denoise and compose,
on WebGL and WebGPU) without the defects found in it, its rays better spent, its denoise replaced; then the effects
right in a view that fills part of the canvas. It started on the author's word alone, from a review ("review ssgi code,
suggest performance and quality improvments"), its items picked one by one, each after the one before. Written after
the work, as its record of what was decided; the items are [checklist.md](checklist.md), what each found is in
[findings.md](findings.md).

Before it in this area: [illumination-performance.md](../../plans/gl/illumination-performance.md), done, on what the
inputs cost in large scenes. None planned after.

## Done when

- A surface nothing occludes is lit as it is shaded, and reflected light takes on the color of the surface it falls on:
  on both backends, by tests that fail without it (`webgpu-illumination`, `webgl-illumination`).
- As many rays leave less noise than random ones, and the denoise brings the image nearer to the converged one than no
  denoise does: after a ray a pixel, at rest and in an exported image.
- A view of part of a canvas looks as on a canvas of its own size, effect by effect, on both backends
  (`webgpu-partial-view`, `webgl-partial-view`), but for what goes by the target's pixels.
- What is made for views of part of a canvas changes no image of a whole one.
- An independent review has read the changes, its findings verified and fixed or listed.

## The designs

None. The rules the code follows were written into `packages/graphics/_spec/effects.md` with the changes: section 4
(illumination), section 5 (a view of part of its target). One param is replaced, `denoiseThreshold` by
`denoiseTolerance`: how much the light may differ, not the image's color. The author had its figures before saying
"commit the denoiser"; the name is new since the independent review.

## Stages and lanes

All items small or normal, done by the orchestrator on the work's branch, one commit for an item or a few, the author
choosing the next: a defect is reproduced before it is fixed, an idea measured before it is built.

### Stage 1: the review

- The passes, the shaders and their callers read; each suspicion and each idea tried as a patch outside the repository.
- Gate: which defects to fix.

### Stage 2: the four defects

- Normal: surfaces occluding themselves; reflected light in the wrong color.
- Normal: iterations averaged without their number of rays; a pause taken for a slow frame.

### Stage 3: less noise from as many rays

- Small: the first bounce's rays in evenly spread directions.
- Normal: the denoise on the light alone, along surfaces, as render passes on every backend.
- Gate: images turning, at rest and exported.

### Stage 4: views of part of a canvas

- Small: illumination, its denoise too.
- Small: ambient occlusion and outlines, stereo's eyes among such views; the other effects measured.

### Stage 5: the close

- Small: what this scaffold asks of a work: the figures beside the tests' bounds, the size of `canvas3d.ts`.
- One review of all of it, by an agent that did not write it.
- Gate: last.

## Research

None.

## Measurements

No budgets set before the work. How the figures of [findings.md](findings.md) were read:

- **Errors**: the root mean square over the pixels on objects, in 0–255 levels, of the repository's example structure,
  against the same view after 8,192 rays a pixel, **not denoised**. Against a converged image that went through the
  denoise its blur does not show: the first figures of stage 3 had that flaw and were read again; those of stage 2's
  averages have it still, and tell the averaging's part alone.
- **Views of part of a canvas**: the same view on a canvas of its size, at 320 × 240.
- **Times**: on WebGPU the context's GPU timer by pass, 1920 × 1080, an RTX 4070 Ti, frames drawn in between to keep the
  GPU's clocks up (the times double without); on WebGL the clock, a pixel read back after each batch. Not
  `scripts/frame-times.mjs`: its figures are not to be compared with these.

## Gate 0

None held: the work started on the review.

## Risks, and out of scope

- The shaders are written twice, GLSL and WGSL, kept alike by hand; each backend's tests hold the same of its own.
- `slice-16`, on its own branch, writes a section 4 (shadows) into the same spec and edits `ssao.ts`: tried, a merge
  conflicts in one place of `ssao.ts` and in two of `effects.md`, whose sections are then renumbered; one with
  `slice-14`'s in the table of `_spec/README.md`.
- Out of scope: light on transparent objects and from volumes; rays that leave the view, or pass behind what it shows.
