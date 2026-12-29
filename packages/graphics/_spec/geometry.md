# Geometry

The geometries (`geo/geometry/`) and their builders: what a builder adds, what a geometry says of itself to the passes.

## 1. Builders

- **A cylinder of no length adds nothing to a mesh** (`mesh/builder/cylinder.ts`: equal points, a length or a scale of
  0). Why: it has no direction, so its matrix is singular (warned of) and its triangles have no area; callers with
  points that may coincide (a model's atoms) need no check of their own.

## 2. Opaque images

- **What makes an image says whether it is opaque** (`Image.opaque`): every fragment drawn takes the object's alpha,
  since no texel drawn has an alpha below 1 or an iso level cuts the image. It is never read from the texels. Why:
  reading them costs every update, and only the maker knows.
- **At alpha 1 an opaque image is drawn by the opaque pass alone** and counts as opaque in the scene's averages; any
  other is drawn by both the opaque and the transparent pass, each keeping its own fragments. Why: an image counted as
  transparent asks the transparent passes and their depth of a scene with nothing transparent.
- **In its values, not its state** (`imageOpaque`, read with the draw table's facts). Why: the state is made from the
  props alone, and the geometry changes in place.
- **An interpolated alpha within half a texel's step of 1 is 1** (the image shaders, every image without an iso level).
  Why: a division that rounds below 1 would drop an opaque image's fragment from the only pass that draws it. In an
  image with transparent texels (a cutout) such a fragment is drawn by the opaque pass and writes depth, as one of alpha
  1 does: less than a step of 8 bits from opaque, it hides what is behind it, and drawn by the transparent pass it would
  leave holes in the depth of an opaque part.

## 3. Volume slices

- **A cell is drawn centred on its grid point**, as an isosurface has it, in every mode of a slice
  (`repr/volume/slice.ts`): a slice covers from half a cell before the first grid point to half a cell past the last,
  the outer cells whole. Why: the value is the grid point's; drawn from there on, it is half a cell off the surface of
  the same data.
- **Past the outer grid points the values are the outer ones'** (a periodic volume's wrap), and the box is cut by the
  image's trim, not by its texels. Why: an interpolated image reads texels outside the box.
- **A plane's image covers the box**, whatever its transform's scale and skew: a square as wide as the sphere around the
  box, a texel at most the smallest cell edge, up to 2048 a side and the texel growing past it. Why: sizes in cells are
  not lengths, and a texel a length fits one cell size only; a cell much shorter along one axis asks for thousands of
  texels, seconds of sampling and more than some devices' textures take.
- **A frame turns about the middle of the box**, between the outer grid points. Why: half a cell off, a grid one cell
  thick has nothing in its middle.
- **A pick answers the nearest cell**, the lower one halfway between two layers. Why: it is the cell drawn there.
- **A slice is drawn from the grid's texture where it can** (`Image.VolumeSource`, `dImageSource`): the same quad, its
  corners' places in the grid computed in doubles and interpolated, a fragment the cell of its nearest grid point, its
  value read there (a cubic reading the texels' lattice), coloured uniformly times the value or by its palette (a theme
  by value gives the palette alone, `direct`); its group the cell's index by the tensor's strides. A moved plane or
  level writes the corners and a uniform (the builder's `updateGeometry`), no colours, locations or marks made again.
  Why: a move of 48 ms at 256³ on the CPU takes 0.05 ms.
- **The image of texels stays** without a context, 3d or filtered half-float textures, for a side over half the largest
  3d texture, over 512 MB of texture, a space without strides, a periodic volume, a theme by location, or `tryUseGpu`
  off; the reason goes to `logGpuFallback`. Why: each lacks what the shader reads.
- **`nearest` is the nearest cell's value**, on the GPU at each fragment, in the image of texels at each texel's centre
  (not a value interpolated there), the level cutting a texel whole: at a texel's centre both draw and pick the same
  cell. Why: one picture and one pick for one setting, whichever draws it.
- **A slab takes the values about the plane together** (`slab`: `mean`, `max`, `min`), then colours and cuts them by the
  level: by slices a smallest cell edge apart (grid mode: the cell's own in each layer, stored values), by Å a sample
  each half edge, odd, 63 at most (a mean spreads them past that, a maximum or minimum ends at 31 half edges); along the
  plane's true normal; a sample outside the box not counted, the middle one always. The samples are about the cell's
  grid point in grid mode, about the nearest lattice point (a texel's centre) in frame and plane modes, so a cell or
  texel is drawn whole, and the image of texels draws its texels whole (`nearest`): the two draw the same. Cubic reads
  are off under a slab. Its count, step and aggregation are uniforms; a pass drawing no colour reads nothing where the
  level cuts nothing. Why: the aggregate of the data, not of colours; a radius scrubbed compiles nothing.
- **A periodic volume is drawn by the image of texels.** Why: from the texture each instance (a unit cell) would draw
  its own part of the one plane, a point of the plane in its cell's frame by `aInstance` and a quad collapsed where the
  plane misses the cell; grid mode indexes the layers of the whole range, so a layer maps to a cell and a layer in it;
  reads across a face wrap by hand in the cubic and the slab. More than a day's work for a picture the image already
  draws.
- **A slice keeps its count of marks** (`markedCount`, `marking.md §1`), set to 0 wherever its markers are made. Why: a
  hover cleared on a slice of 16 M cells would otherwise read a marker a cell.
- **An image's layers go by group up to `MaxLayerEntries` (2^24) group instances, by instance past them**
  (`uLayerInstanceGranularity`), the markers by group still. Why: a layer takes 4 bytes an entry, 64 MB at the bound (a
  256³ slice), a marker one. An update that lays them out anew (that granularity, the group or instance count) in the
  same render object gets the representation's layers again. Why: entries in the old layout are another's. The visuals
  of structures apply their layers' loci by that granularity too (a plane's image).
- **A slice's pick keeps its cell under instance granularity** (`picksGroupOfInstance`); its marking is the instance's.
  Why: the cell is the answer, the marks the cost.

## 4. A grid's texture

- **One for a context, grid and data type, counted by its holders** (`repr/volume/grid-texture.ts`): the first visual
  that draws it makes it, the last lets it go. Why: the volumes and slices of one grid would each hold its cells; kept
  until the volume goes, it would outlive its use.
- **Filled a few layers at a time through one small array, yielding between them**, and those who ask meanwhile wait for
  the same fill. An aborted or failed fill leaves no texture, and one who waited fills its own. Why: converting a large
  grid takes a frame or ten; an array of all of it is the texture's memory again.
- **Not moved to another context** (it has no source, `Texture.getSource`): the visuals acquire the new one's. Why: a
  transfer works object by object, and each would end with a copy of its own.
- **A visual destroyed while its geometry is made disposes it on arrival** (`VolumeVisual`). Why: its destroy had
  nothing to let go yet.

## 5. A cartoon: the tube and the built mesh

A polymer's trace is drawn from its control points (`Tubes`, the surface made in the vertex stage: WebGPU) or as a built
mesh (`polymer-trace-mesh.ts`: WebGL, `tryUseGpu` off, no canvas).

- **The two look the same, whatever the options.** An option of the trace or of a surface's shading works in both, or in
  neither; a look changed in one is changed in the other, in the same change. Why: the backend and `tryUseGpu` choose
  how a cartoon is drawn, not what it is; who sees one has no way to tell why it differs. No option falls back to the
  mesh. Why: a shading option would then cost a large structure its mesh.
- **Held by images** (`webgpu-polymer-trace-parity.test.ts`: a case an option, the share of pixels one alone covers and
  the shades' difference bounded). A new option gets a case; a bound is raised only with its reason beside it.
- **The CPU's copy of the vertex stage too** (`createTubeMesh`, a geometry export's): the same surface, held by its own
  tests.
- **Both have one bounding sphere** (`getPolymerTraceBoundingSphere`): the unit's out by the size factor, farther where
  the profiles reach past it (large sizes); a piece of a long chain has its own points'. Why: a camera fitted to it, its
  levels and the layers beside it would else change with how it is drawn.
- **In a tight turn the direction across is turned along with the curve** (`TubeTightTurn`; the mesh's `turnNormals`).
  Why: blended from a span's start to its end it passes by the curve's own direction there, and what is left across the
  curve snaps around: the ribbon folds or pinches. Elsewhere each blends its own way, less than a pixel apart.
- **The inside of a surface cut open is the interior** in both (a back face: `interior`), and flat or flipped faces are
  by the mesh's rules (`flatShaded`, `flipSided`: the winding's sense swapped, smooth normals lit as before). A flat
  strip (a tube's coarsest grids, a mesh's level of two around) has no inside: its back lies in its front's place and is
  not drawn, whatever is culled, flipped or see-through, on every backend (a mesh's `MeshLodLevel.flat`). Why: it would
  be drawn over the front in the interior's color, or blended with it twice.
- **A flat side is shaded by its own normals at every grid**: a rectangle's corner is two vertices in a tube too, one a
  side: the finest grid's own, a coarser one ends a side with a vertex id more (`TubeSideEnds`, `getTubeAround`). Never
  decided by the pixel: normals mixed between two sides, replaced where they lean too far, drew teeth along a ribbon's
  edges. A flat strip is shaded by its faces.
- **What differs, and why**: how fine they are is set by `linearSegments` and `radialSegments` in the mesh and by
  `tubeLevel` in the tube at a custom quality (its grids are a fixed set of index patterns); at the qualities by name
  the tube is the finer (`getTubeLevel`), as it costs no memory. Whole and far off, a tube's last level is strips and
  covers more than the mesh's coarsest. A tube's normals far off its face are replaced by the face's in the fragment
  stage, the mesh has vertices twice at its edges.

## 6. Cylinder impostors

- **A quad a cylinder** (`QuadItems`, the spheres' shared indices), across the view before the whole cylinder, as long
  and wide as it is from there; the fragment stage finds the cylinder and its caps by the ray, whatever drew the pixel.
  Why: most sticks are a few pixels, their cost their vertices and triangles; a box (6 vertices, 4 triangles) took a
  frame of ball & stick targets 1.3 to 1.4 times as long. In perspective a quad before the cylinder covers it, as what
  is farther off is seen smaller.
- **The whole view where no quad fits before it**: the camera in, beside or right before a cylinder. Those out of the
  view, by the bounding sphere, are left out before. Why: every cylinder that crosses the camera's plane would else fill
  the view; so it is those next to the camera.
- **What varies along the axis is mixed by where the ray hits** (`colorMode` `interpolate`, a stick's two halves), not
  by the corners. Why: the quad's corners are not on the axis. A color by data vertex (a volume's) without either is
  still mixed over the quad, start to end: exact seen from the side, not end on nor over the whole view.
- **A ray along the axis meets the caps** (`k2` by the cross product, kept off 0). Why: a cylinder seen end on in an
  orthographic view was not drawn, a long one nearly end on in part.
- **An impostor's emissive depth is a little before its color's** (`emissiveDepth`, spheres and cylinders), tested
  against the depth the color render stored. Why: two programs round the same hit differently, and a thin stick lost
  some of its own pixels in the emissive render: its glow changed with the view, and at a tile's edge. Relative to the
  depth (2e-6), as a constant is angstroms far from a near plane close by; a step (6e-8) besides without a clip range of
  0 to 1, where an emitter some angstroms behind another object thousands away still glows. The inside's and the caps'
  depth stays: caps are ordered by less.

## 7. A surface's smoothed colors

- **On WebGPU they differ a little from run to run, and that is accepted.** The smoothing samples every second or third
  vertex (`getColorSmoothingProps`), and a surface made there has its vertices in the order in which the GPU's
  workgroups reserved room for them (`gl/compute/marching-cubes/arena.ts`). Of an image of 1cbs a fifth of the pixels
  differ, one in a hundred by more than 10 levels of 255, at most 39; the shape and the normals are the same. Why: with
  every vertex sampled, runs are the same to the bit, but new colors take 3.2 ms in place of 2.3 (1cbs, RTX 4070 Ti).
  Images compared to the bit take a `sampleStride` of 1, no smoothing or no surface.
