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
- **And by residue** (`polymer-trace-parity.test.ts`: the largest distance of a residue's surface from the mesh's, in
  Angstrom). A change of the trace's ends, caps, sizes or frames is held there. Why: a residue out of place hardly moves
  an image's mean.
- **The CPU's copy of the vertex stage too** (`createTubeMesh`, a geometry export's): the same surface, held by its own
  tests.
- **Both have one bounding sphere** (`createPolymerTraceSphere`): the unit's out by the size factor, farther where the
  profiles reach past it (large sizes). It goes by the points the trace is drawn through and, where a unit cuts a chain,
  by its end beyond (`PolymerTraceCut.end`, the size there on its way to the next residue's), not by the unit's atoms: a
  tubular helix is beside them, a cut end past them. The mesh grows it as it is built, the tube by its frames, a pass
  over the trace each. A piece of a long chain has its own points'. Why one: a camera fitted to it, its levels and the
  layers beside it would else change with how it is drawn.
- **In a tight turn the direction across is turned along with the curve** (`TubeTightTurn`; the mesh's `turnNormals`).
  Why: blended from a span's start to its end it passes by the curve's own direction there, and what is left across the
  curve snaps around: the ribbon folds or pinches. Elsewhere each blends its own way, less than a pixel apart.
- **A tubular helix goes on straight along its axis at its ends, and what is next to it goes on to that axis.** Its
  first and last points hold the way to the trace's point beyond them (the iterator's, `PolymerTraceFrames.beyond`) in
  place of a direction across, which a round tube does not need (`TubeStraightStart`, `TubeStraightEnd`); a coil or a
  strand knows by its own code that a helix's end is beside it (`TubeAxisBefore`, `TubeAxisAfter`). Why: the points are
  smoothed, so the end's direction made from them bends the helix another way than the mesh, and a span to halfway
  between a coil's atom and an axis leaves a gap; by the code, a trace without such helices reads no more points. Of a
  strand it goes on from the strand's smoothed point (from its atom it ends beside the axis), its direction across the
  strand's own. A helix of one residue has no axis: it lies along the chain, at a chain's end from the residue beside
  it.
- **A cyclic polymer is closed**: no end, no cap where its last residue meets its first, a helix or strand going on
  across. The frames mark the two (`PolymerFrameClosure`, in a stored trace too); a tube's neighbors are the points next
  to it in its data, so the points beyond either end are in it again, hidden (`getTraceOrder`). A unit without one of
  the two ends there, capped (the iterator's `closedStart`, `closedEnd`); with a residue beside the closure missing the
  trace goes across it as far as that end's residues do.
- **A part of a chain is drawn as it is in the whole chain**, halfway to the residue left out and open there, unless the
  kind changes. So two parts shown apart meet. The frames hold the chain's next two points beyond each cut
  (`PolymerTraceFrames.cuts`), the tube has them hidden as a closure's. A trace stored without its structure has its own
  points alone and ends at the last, closed (`getClosedPolymerTraceFrames`). Why: nothing would be there to meet.
- **A size goes on to the next residue's, also across a cap**: halfway there the ring is of the mean of the two sizes,
  each side in its own profile (`tubeOverhang`: a point's size whatever its profile). Why: a theme's sizes are the
  residues', not the kinds'; an arrow's width alone is its own residue's.
- **A residue's direction across is one, whichever neighbor asks for it** (the iterator's `setAcross`): by its backbone
  atoms, or lacking one across the plane of its trace point and its neighbors'. So a helix or strand goes on through
  residues of a trace atom alone, uncut.
- **The frame's normal is across the curve as it is drawn**: by the points the iterator gives, next to a tubular helix
  not the ones beside it, by none where the unit's chain ends, and by the standard tension where the kind changes. Why:
  near a right angle between two directions a tangent slightly off picks the other side, and the ribbon turns the other
  way around; one not quite across leaves a hairline crack between two residues.
- **A chain of coarse elements ends as one of residues**: past its last element by its own size, and where the unit
  lacks elements between two.
- **One point alone is a sphere**, as far around it as a chain goes past its end: by its size, of a tubular helix too.
- **A strand's arrow comes to its point where its residue's span ends**, at a chain's end half a span after its start.
- **A round cap closes over the whole span of the helix's last residue**, as half an ellipsoid, its normals eased in as
  the mesh's (`addTube`). Why: a helix is wider than a residue's span is long; a half sphere within it folds back over
  the tube, its inside showing in stripes.
- **The inside of a surface cut open is the interior** in both (a back face: `interior`), and flat or flipped faces are
  by the mesh's rules (`flatShaded`, `flipSided`: the winding's sense swapped, smooth normals lit as before). A flat
  strip (a tube's coarsest grids, a mesh's level of two around) has no inside: its back lies in its front's place and is
  not drawn, whatever is culled, flipped or see-through, on every backend (a mesh's `MeshLodLevel.flat`). Why: it would
  be drawn over the front in the interior's color, or blended with it twice.
- **A flat side is shaded by its own normals at every grid**: a rectangle's corner is two vertices in a tube too, one a
  side: the finest grid's own, a coarser one ends a side with a vertex id more (`TubeSideEnds`, `getTubeAround`). Never
  decided by the pixel: normals mixed between two sides, replaced where they lean too far, drew teeth along a ribbon's
  edges. A flat strip is shaded by its faces.
- **A round side by its profile's normals at every grid**, never replaced where they are far from a face's. Why: a
  helix's flat ellipse has edges more than 60 degrees off its faces at 8 around; replaced by the pixel, they drew bright
  lines along the ribbon.
- **What differs, and why**: how fine they are is set by `linearSegments` and `radialSegments` in the mesh and by
  `tubeLevel` in the tube at a custom quality (its grids are a fixed set of index patterns); at the qualities by name
  the tube is the finer (`getTubeLevel`), as it costs no memory. Whole and far off, a tube's last level is strips and
  covers more than the mesh's coarsest.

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

## 8. Splats that add light

Gaussian splats have two modes (`GaussianSplats.Params.light`): they cover what is behind them, sorted (off, the
default: a scene from photographs), or they add their light (a volume fitted as a sum of Gaussians
`Σ a exp(-½ (x-μ)ᵀ S⁻¹ (x-μ))`), each pixel the sum of the volume along its ray, through a window and a color.

- **The amplitudes are the geometry's** (`create`'s `light.density`, `tSplatDensity`): four 32-bit floats a splat, one a
  channel, of either sign; without them the opacity is the first channel's. Why: a density has a scale of its own, not 0
  to 1, and channels picked by group are channels a splat.
- **The light a window's 1 stands for is `light.scale`, a channel each**, estimated without it (`estimateLightScale`:
  about the most light along the three axes). Why: a sum along rays has no natural maximum, and a volume should be seen
  as it opens; a host sets it to show several objects in one unit, or an amplitude's own.
- **No order**: none is made, uploaded or read, and none kept while light is on (`tSplatOrder`). Its count is how
  `updateSplatOrder` tells that the splats' count changed, so nothing else makes one of another count. Why: its state's
  scratch would stay as small as before.
- **A splat's light in a pixel is its line integral** (`gaussian-splats.vert`, `.wgsl`), from the rows `u, v, z` of the
  projection times its axes: the peak `a √(2π) |det| / √det C'`, over the ray's cosine, `C'` its covariance on screen
  with the dilation (0.3 px²). So a long splat end on is as bright as it is long, and the dilation keeps the total light
  however small a splat is. Every determinant is a sum of squares. Why: the inverse of a needle's covariance is not
  stable. Exact in an orthographic view; in perspective as good as the projection at the center, worse with a splat's
  size over its distance (3 % for one a sixth of it across).
- **Cut at `kernelSize`, not by `alphaCutoff`**, and no bound on a splat's size on screen. Why: many splats below any
  cutoff are what is seen.
- **Summed in a target of its own** (`SplatLightPass`, the optional pass `splatLight`; without it, on WebGL1, or without
  a float target that blends and a depth texture, nothing is drawn, warned of once): 32-bit floats where they blend,
  else 16, a component a channel; then a quad windows, colors and adds them to the image, after what is transparent, in
  every transparency mode and in illumination. Why: in 8 bits a splat below 1/255 is lost, and a window acts on the sum.
  In 16 bits what is below a two-thousandth of the sum so far is lost.
- **Objects of one look and one scale are one sum**, others a sum each.
- **A window moved draws the frame, the splats with it.** Why: a sum kept would have to know that the camera, the depth,
  the jitter of a sample and every value are the same.
- **Light adds no alpha**: a pass that skips an empty texel of the transparent image tests all of it, not its alpha.
- **In front of a depth `t` is `Φ((t - t*)/s)` of a splat's light**, `t*` its brightest point on the ray, `s` its
  deviation along it: at the opaque depth, the near and far planes, and where the ray enters and leaves a clip object
  (`lightShare`), in place of a test at the center. Exact for planes, and for one object of any shape; of several holes
  the overlap is taken off twice.
- **Picked is the group of the splat that gives the most light on the ray, at its brightest point**, within two
  deviations on screen, only where nothing solid is: its rank is its depth, under any surface's (1e-10 times `L/(1+L)`).
  Why: a click on a surface means it, and one pass finds the brightest without a read back.
- **Left out**: the constant background (a window's start), fog, light dimmed by what is transparent before it, the
  colors of themes, marks, overpaint and view-dependent color in light.
