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
- **Sizes on screen, by choice**: `screenSize` (CSS pixels; 0, the default, sizes in world units), the same name,
  unit and meaning as the mesh's: the glyphs' corners and offsets scaled by one CSS pixel's size at the item's depth,
  one formula (`cssPixelSize`) shared by the mesh and the text, WebGL and WebGPU. The depth of what a label labels
  stays in world units. Why: a label reads at any zoom without its caller rewriting sizes each frame.
- **Bounds stay in world units**: a screen-sized text keeps its world-unit bounds and is not culled by them; the
  overlay's camera grows them by its depth offset at the far side. Why: a label of no extent would close the scene's
  planes about itself and cut its quads.

## Defaults

`screenSize` 0: the size theme's size in Å, a label scaling with the camera's distance, as before. Set, a label keeps
its height in CSS pixels at every distance and pixel ratio; no minimum or maximum on screen.
**Mock**: none (a design of what stands). **Precedent**: map labels in world units.

## Rejected alternatives

- DOM labels over the canvas: one element a label does not reach thousands.
- Bounds without the glyphs' corners (grown at the camera's near distance): a lone label's bounds of no extent, its
  quads cut by the planes fitted to them.

## Consequences

- A label sized on screen draws at its pixels with no per-frame write; its bounds are larger than it draws far away.
- Screen-sized objects with an instance grid are still culled per instance by their world spheres.

## Tensions

- Sizes on screen, bounds in the world: culling by bounds that do not shrink with the label.

## Self-check

The claim: text in world units suffices. Negated: a label must keep its pixels at any zoom. Both hold: the option
serves the second, the default the first.

## In the specs

| Decision | Where |
|---|---|
| Sizes in world units or on screen; the same layout on both backends | text › 1. Sizes |
| Bounds in world units | text › 2. Bounds |
