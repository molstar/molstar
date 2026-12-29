# State: slice-19

Branch: that of `slice-17` and `slice-18`, on whose trace it builds; not published

## Where it stands

Built on both backends, as answered at Gate 0 ("Emitter once"): the [plan](plan.md)'s stages 1 and 3, and of stage 2 the
exposure alone (`f2fa79eef`). The rules are in sections 3 and 4 of `packages/graphics/_spec/effects.md`, the changelog's
entries in `.changelogs/unreleased/illumination-fixes.md`. Both items are gone from `packages/graphics/TODO.md`.

- **The emitter's own light counts once** (`getLit`, the clamp of the shaded input). By a test against light cast
  exactly, an emitter among atoms that cover it, exposure 1.4: 29 levels of 255 too bright before, 0.2 now.
- **What it throws on others is doubled as before**, and follows the exposure now: at the default exposure of 1 nothing
  changes.
- **Found on the way, WebGL alone, in v5.14.0 too**: what is drawn unlit (`ignoreLight`) had its emission in the color
  that the trace takes for the surface's, so it counted a third time. Fixed in `chunks/apply-light-color.glsl.ts`.
- Lines, points, text, images and splats never add emission to their shading, so with illumination on they were brighter
  for it than with it off. Lines at emissive 0.5, red, no bloom: 131 off, 185 on before, 147 on now; what is left is the
  light that they throw on each other.
- Images without an emitter are the same to the bit (WebGPU at four settings, WebGL1). The trace and the compose take as
  long as before on WebGPU, the frame as long on WebGL1.
- **Occlusion at a canvas's edge: no change**, for want of a gain. The figures are in the plan, the reason in the spec.

## Next

Nothing. Nothing has run in CI.

## Verify

`webgpu-illumination` and `webgl-illumination` in `packages/engine/headless/src/_test/`: "shows what a surface gives off
once, however much covers it" and "shows what gives off light brighter than white in linear light". The browser cases
under `renderer/`, `color-space/`, `postprocessing/`, `composition/`, `overlay/` and `transparency/illumination/`.

Closed: records/slice-19/emission-once.md
