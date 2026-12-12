# Text

Labels and annotations as text geometry (`geo/geometry/text/`): glyph quads from a signed-distance-field font atlas, a
background plane and tethers, drawn by the text renderable in WebGL (`gl/webgl/shader/text.vert.ts`) and WebGPU
(`gl/webgpu/shader/text.wgsl.ts`).

## 1. Sizes

- **World units by default**: a unit of a label's size (the size theme's, times `sizeFactor`) and of its offsets
  (`offsetX`, `offsetY`, `offsetZ`) is an Å, scaled by `uModelScale`; a label grows and shrinks with zoom.
- **Or constant on screen**: `Text.Params.screenSize` > 0 (`uScreenSize`) makes a unit that many CSS pixels at any zoom,
  as `Mesh.Params.screenSize` does for meshes: one name, one unit, one meaning across geometries. Not hidden: a label's
  size on screen is a person's setting. Why: a label that must read at any zoom is otherwise resized by its caller every
  frame.
- **One formula**: a unit on screen is `uScreenSize` times the view size of a CSS pixel at the label's depth
  (`cssPixelSize` in the common GLSL and WGSL chunks, which meshes use too; the overlay camera's `getScreenSizeScale` is
  its TypeScript twin). The corners and the in-plane offsets take it at the depth the label is drawn at (after its depth
  offset), so its pixels are exact; `offsetZ` at the label's own depth.
- **An item's depth stays in world units**: the depth a label is drawn toward the camera by (the builder's `depth`, e.g.
  the radius of what it labels) is a length of the scene, not of the text.
- **The same layout on both backends**: the WebGL and WebGPU shaders place the quad, the background plane and the
  offsets identically.

## 2. Bounds

- **World units, sized on screen too**: a screen-sized text keeps the bounds of world units (its labels grown by their
  corners at the size theme's size). Why: they are what the scene's planes and a camera's fit hold; without the corners
  a lone label at a point has bounds of no extent and the planes cut its quads.
- **Not culled by them**: its size in the world depends on the camera (`uScreenSize` > 0: `DrawFact.CameraBounds`).
- **The overlay's planes** fit screen-sized text at its bounds grown by its depth offset at the size a unit has at the
  bounds' far side (`overlay-helper.ts`): its quads face the camera at their labels' depths, so only that offset reaches
  further in depth on screen.
- **The main scene's planes do not hold the depth offset of screen-sized text**: there it is `offsetZ` times the view
  size of a CSS pixel at the label's depth, unbounded as the view zooms out, and the planes are fitted from the world
  bounds alone (only the overlay adds the offset). So a label drawn in the main scene with `offsetZ` > 0 can pass the
  near plane and be cut zoomed out. Why: the scene's bounds stay independent of the camera (a camera's fit and the
  culling read them). A label that must not be cut is drawn in the overlay, or with `offsetZ` 0.
