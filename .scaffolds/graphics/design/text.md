# Text: glyph quads in world units, on both backends

## Intent

Labels and annotations are text geometry (`geo/geometry/text/`), drawn by the text renderable with a font atlas, in
WebGL (`gl/webgl/shader/text.vert.ts`) and WebGPU (`gl/webgpu/shader/text.wgsl.ts`).

## Precedents

- Signed-distance-field glyph atlases (the common technique in engines and map renderers): taken, a glyph quad an
  item, a background plane, offsets in view space.
- `Mesh`'s screen size here: a mesh can be sized in CSS pixels at any zoom (`Mesh.Params.screenSize`, `uScreenSize`),
  used by gizmos in the overlay layer.

## Decision

- **Sizes in world units**: a glyph's size is the size theme's, scaled by `uModelScale`; the offsets
  (`offsetX`, `offsetY`, `offsetZ`) in the same units; a label grows and shrinks with zoom.
- **The same layout on both backends**: the WebGL and WebGPU shaders place the quad, the background plane and the
  offsets identically.
- **No screen-constant size**: WebGL keeps a commented `FIXED_SIZE` sketch; WebGPU has none.

## Defaults

As built: the size theme's size in Å, a label scaling with the camera's distance; no minimum or maximum on screen.
**Mock**: none (a design of what stands). **Precedent**: map labels in world units.

## Rejected alternatives

- DOM labels over the canvas: one element a label does not reach thousands.

## Consequences

- A label meant to read at a fixed size on screen is resized by its caller each frame (a value written per frame,
  committed through `Canvas3D.update`).

## Tensions

- One size space for every label, against labels that should stay readable at any zoom.

## Self-check

The claim: text in world units suffices. Negated: a label must keep its pixels at any zoom. That world explains
callers rewriting sizes every frame; the mesh already answers it, text does not.

## In the specs

| Decision | Where |
|---|---|
| Sizes in world units; the same layout on both backends | text › Sizes |
