# Graphics: open items

## Effect params not yet physical (effects.md §1)

Each would get a new name, its old values dropped on load, a default of today's look at 1080p.

- **DOF** `blurSize` (taps, a kernel size in pixels) and `blurSpread`: the blur in heights of the image.
- **Outlines** `scale` (pixels): the outline's width in heights of the image.
- **SSAO** `blurKernelSize` (taps): the blur in heights of the image, or a quality setting that changes no size.

## Review master's mark colours in the colour chain

Master's mark colours (`markPrimaryColor`, `markSecondaryColor`; `uMarkPrimaryColor`, `uMarkSecondaryColor` in
`apply-marker-color.glsl.ts` and `common.wgsl.ts`) came in by the merge and are converted as the other marking colours
are (`colorToVec3` in the renderer's colour space, set again on a change of it). Review the marking code they came with:
that the shaders mix them where the other marking colours are linear, the marker data and `mark-index.ts`, and the
marking pass's changes (`passes/marking.ts`).
