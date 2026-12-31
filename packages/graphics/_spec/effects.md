# Effects

The canvas's post-processing (SSAO, shadows, outlines, bloom, the glow light, DOF, antialiasing, tone mapping), its
illumination and the screen effects outside graphics (`ScreenEffect`, `canvas3d/effects/`), as their params give them.

## 1. Params are physical, not the implementation's

An effect's look is set in quantities of what is shown, never in terms of the algorithm that draws it:

- **the scene's**: lengths in Å (the glow light's `radius`, occlusion's `distance` and multi-scale `baseDistance`, DOF's
  `focusRange`); one that spans orders of magnitude on a log slider (`PD.Numeric`'s `scale: 'log'`), not as an exponent;
- **the image's**: sizes as fractions of its height (bloom's `reach`: how far the glow reaches, in heights of the image;
  the outlines' `width` and `depthGap` (the least gap outlined, of the image's height at its depth), depth of field's
  and occlusion's blur `blurReach`, the marking edges' `edgeWidth`; the screen effects' pixelate `blockSize`), not in
  pixels; a shape of the frame by its shorter side (the vignette's `radius`: round, reaching the edges in a portrait
  view too);
- **light and colour**: intensities, colours, ratios (strength, threshold, knee; chromatic aberration's `strength`, a
  magnification about the view's center).

Not: level counts, kernel taps, mip levels, a curve that maps onto them, or pixels. The implementation maps the quantity
to its internals (bloom: `x = log2(reach · height)` levels of its dual-filter chain, `passes/bloom.ts`; the outlines'
radius, DOF's samples and spread, occlusion's blur taps: `passes/params.ts`) and clamps where it cannot reach it (a
large image's bloom: the chain's depth; the outlines' radius, occlusion's taps); a canvas's outline thinner in a shorter
window, at least a pixel. A kernel that follows the height is a uniform, its loop bound by a constant maximum, never a
define: a resize then recompiles nothing.

Not effects: the screen layer's overlays (the camera helper's axes, the scale line) are UI, sized in CSS pixels; an
image draws them at the share of it they take on the canvas (`ScreenHelper.pixelScale`: the image's height over the
canvas's as laid out, set by `ImagePass`; `canvas.md` §3), so an export looks like the canvas, larger. The scene's sizes
in CSS pixels (lines and points sized in pixels: `lineSizeUnit`, `pointSizeUnit`; fixed-size labels and gizmos:
`screenSize`) are drawn by the same scale: the passes set the renderer's pixel ratio to `ScreenHelper.pixelRatio`. The
levels of detail are not: they go by the pixels drawn (`canvas.md` §4).

Quality settings (sample counts, iterations, the resolution an effect is computed at) may be the implementation's, but
change only how faithfully the look is drawn, never its size or strength.

Why: the values outlive the code. Sessions, MVS files, presets and apps' settings store them; a quantity of what is
shown keeps its meaning when the algorithm changes (another blur, another backend), and gives the same look at any image
size (a preview, the canvas, a 4K export), where pixels and level counts scale with the resolution.

When a param's meaning changes, it gets a new name: a saved value of the old meaning is then dropped on load (an unknown
key, `PD.normalizeParams`) and the default taken, never read as something else (bloom's `radius`, which mixed five fixed
levels' weights, became `reach`). Unless the old value converts exactly: then a saved one is mapped onto the new name
once on load, by its effect's migration next to its params (`migrateSsaoParams`: occlusion's `radius`, 2^x Å, as
`distance`, Å; `migrateDofParams`: DOF's `PPM` as `focusRange`), which sessions (`normalizeCanvas3DProps`, before the
normalization) and MVS files' post-processing params (`modifyCanvasProps`) apply, so they keep their look; the old key
is then dropped as any other. A rename with the same meaning is such a mapping.

## 2. An image is the frame's, whole or tiled

An image larger than the render target renders as tiles (`ImagePass.getPixels`: sub-frusta of the frame's camera, each
with an overlap past its part, stitched). Each effect draws a tile as its part of the whole frame:

- **Keyed to the frame**: noise, dither and patterns at the frame's pixel (`uFrameRect`, a pass's `uFrameOffset`), sizes
  and level counts by the frame's height (`Camera.getFrame`), never the target's or the tile's.
- **Reduced resolutions in powers of two** (`ImageTiles.reducedScale`), the tiles aligned to the coarsest grid on
  (`ImagePass.tileAlign`): a texel covers the same frame pixels in every tile. A reduced target is `ceil(W·s)` texels of
  exactly `1/s` pixels (`reducedSize`), the last in part, read by the frame's grid (`W·s`), never by its size; a
  rasterizing pass draws by a `ReducedCamera` (its projection onto that grid). Why: `W / floor(W·s)`-wide texels put a
  tile's a fraction of a texel off the whole frame's at the far edge.
- **Its reach stated**: `reach(value, view)` on the descriptor (`ScreenEffect`, `ComposeProducer`), how far it reads
  past a pixel in frame pixels at `view` (pixels per Å at the nearest depth, the pixel ratio, the frame's size, the
  canvas's height and the field of view), an upper bound; none for an effect reading its own pixel only. Multi-scale
  occlusion's (`getMultiScaleReach`): its level window's far end in the canvas's CSS pixels (at least `2^(spacing + 2)`
  times the near end, not only `reach` frame heights), and under a perspective a sample nearer the camera farther on
  screen (`r·√(1 + a²) / (z − r)`, the whole frame where its radius reaches the camera). Why: a reach stated short stays
  in a tile whose overlap fits it and seams. The overlap is `chainReach`: the compose producers' largest (they read the
  scene side by side) plus the output chain's effects' sum (each reads the last's output).
- **The overlap's budget an eighth of the target** (`ImageTiles.overlapBudget`), raised to what the tiles overlap anyway
  (`tileBudget`: an effect reading no context, the floor), the overlap at most three eighths (`maxOverlap`: a quarter of
  a tile its own). Past the budget an effect reads the context's one render where it can; one reading no context
  (outlines, depth of field, the glow light, antialiasing) keeps its reach up to `maxOverlap`, past it cut; bloom
  gathers its levels from the tiles only past `maxOverlap`, then keeping the budget's in the tile (`chainReach`'s
  `gatherBudget`, the descriptor's `contextGathers`). Why: a tile's own share of what it renders is `(S − 2o)² / S²`,
  56% at an eighth, 6% at three eighths (about 9× the renders); the context is one render of at most a target, but
  bloom's gathering a second render of every tile, worth it only where it gathers anyway; what the tiles overlap anyway
  costs nothing, and in the tile an effect is exact.
- **Far reads from the context**: an effect reaching past the overlap's budget reads the frame's context there
  (`FrameContext`: the whole frame rendered once at the largest power-of-two fraction fitting the target,
  `ImageTiles.contextScale`, its sides rounded up, `contextView`; its opaque and transparent depths, bound as the draw
  pass's `frameContext` while the tiles render; a frame's uv mapped to its). It states what stays in the tile
  (`contextReach`); `chainReach` with a budget counts that and lists it. SSAO, single and multi-scale: a sample within
  32 texels reads the full depth, a farther one a depth pyramid's level (`DepthLevels`) by its distance, in both
  renders; a level's cells are the frame's at any tile offset (whole texels of `2^j` from the frame's first,
  `DepthLevels.plan`'s offset, one more a side; not the tiles aligned to the coarsest level, a level's texel more
  overlap a side), so a tile reads its own levels, and the context's pyramid as wide in the frame for a cell whose
  center is past the tile; its near samples, blur and upsampling stay in the tile. Why: whole and tiled one computation,
  but for the context's texels being rendered at its scale rather than taken from the frame's; a far sample reading a
  level, not the full depth, is what makes the context's coarser depth the same input. The context renders once,
  unjittered, its crop shifted `(1 − scale) / 2` texels toward the first (`contextView`), so that its levels read the
  frame pixels the frame's own levels do (a cell's center pixel): unjittered and unshifted they are half a frame pixel
  off, a band of steps where a tile's samples cross into it. Its cells keep the frame's index (`FrameContext.cellUv`,
  SSAO's), its image is shifted (`uv`, the shadows' and illumination's: a read 0 or 1 frame pixel off, not ½). Shadows:
  a ray's step past the tile reads the context's depth (`contextReach` 1). Illumination (a pass before the chain, its
  reach `illuminationReach`: a path of `bounces` rays, each `rayDistance` projected, and the denoise's ±15): a ray's
  step past the tile reads the context's tracing input (`FrameContext.trace`: the depth, colour, normal and thickness
  its hits read, copied after the context's one iteration), the denoise stays in the tile; its quality full in every
  iteration (§4), so that every tile traces the same samples.
- **A guard band past the frame, optional** (`ImageParams.guardBand`: `off` by default, `auto` the effects' whole reach,
  `on` a share of the longer side; at most an eighth of it, `ImageTiles.maxGuard`, rounded up to the frame's grids'
  period, `align`, so that it is the same however the frame tiles, with `auto` bloom's no coarser than the band rounded
  up to a power of two, `ImagePass.guardAlign`; past a quarter of the target cut to the largest grid within it, a tiled
  image then differing at its edges): the frame rendered past its edges at full resolution, its pixels the frame's
  (`ImageTiles.grid`'s `band`: the tiles on its edges reach past it, the whole frame one tile only where it fits with
  it; `Camera.Crop`'s `band`). Every effect with a reach reads real pixels there; bloom's frame levels cover it
  (`FrameContext.band`). Past the band, SSAO's samples and the shadows' rays read the context's depths
  (`ImageTiles.context`, the effects' `guardReach`, `chainReach`'s `guard`; `uReadBounds`, the shadows' fade at its
  edges). Off: what reads past the frame clamps at its edge, as the canvas does. Why: an effect reading past the edge
  otherwise sees the edge's depth or nothing (occlusion and shadows lost where a caster lies outside the view, no glow
  or blur from there); optional, because it costs pixels (a band of an eighth: +56% of a square frame) and the canvas
  has none. Bloom's period in `auto`: its frame levels cover any band, only the level a tile gathers into them needs the
  band in its period, and that is within the band rounded up to a power of two (the band is bloom's reach past the
  tile's budget, or an eighth of a frame that tiles with it); the whole period (128) overshot the band up to twice,
  where the power of two reads the same at the edges for fewer pixels (60 at 480²: 64, a third fewer pixels than 128).
- **Gathered from the tiles**: bloom past the overlap draws in the tile the levels whose reach fits the budget the
  output chain leaves (`getBloomTileLevels`); a first pass over every tile copies its inner part of the next level into
  a frame-wide level kept with the context (`FrameContext.gathering`, `target`), the chain from it runs once on the
  whole frame, and the tiles' up chains read it by the frame's uv. Why: the whole render's computation at the whole
  render's sizes; the context's render at a fraction of the size glows differently where a feature is a pixel or two,
  worse than a cut reach but at the largest reaches. A second render of every tile, the first drawing only bloom's input
  and bloom (`FrameContext.Gatherer`: the scene's passes, no other producer, compose or output chain); under
  illumination one iteration traced (`ImagePass.illuminationProps`). Why: bloom reads the scene's colour, depths and
  emitters, never the composed image; under illumination the tracing input's shading, the same in every iteration.

Why: an effect that keys anything to the target draws a different image in each tile (seams, a pattern that jumps at a
tile edge); one whose reach is not known gets an overlap too small, or an image of many more tiles than needed. Stated
by the effect, it holds for effects outside graphics too.

## 3. Ambient occlusion

Screen-space ambient occlusion (`SsaoPass`, `passes/ssao.ts`; the shaders `ssao` and `ssao-blur`, the packing in the
common chunks): the pass at a fraction of the frame, a depth-aware blur in two passes, an upsampling by depth where it
is composed. Occlusion is where a surface is; nothing else takes any, and nothing but the scene decides how much.

- **The packed texel**: occlusion in 8 bits (x), the view z in 24 (yzw: linear from far to near, `packSsaoViewZ`), in an
  RGBA8 target. Why 24: the blur and the upsampling compare view z by a bias in Å; at 16 bits of near to far the
  occlusion degraded as the range grew (a far plane at 1,000,000 Å). Why 8 is enough: full visibility unpacks to 1
  exactly, and the result is rounded three times (the pass, the blur's two), up to 1.5 of 255.
- **Two depths are no surface, and no surface's depth is theirs**: the background (all bytes 0, `isSsaoBackground`) and
  what the near plane clips (all bytes 1, `isSsaoNearClip`); a surface's view z is clamped between them. Why: a marker
  that was also a depth left a contour without occlusion on every surface crossing it. What the plane clips is told by
  the window depth, not the packed one, from a depth that follows the projection (`getSsaoNearClipDepth`): the
  impostors' interiors are drawn 1e-7 / radius (spheres) and 2e-7 / radius (cylinders) of the depth off the plane, a
  mesh's cap 1e-4 of the plane's distance behind it with its depth 1e-4 towards its face's. That is within 2e-4 of the
  near distance with a perspective and 1e-4 of the far one without; the threshold is a quarter beyond. Why not a
  constant depth: a distance behind the plane is another depth for another near and far.
- **What the near plane clips takes no occlusion**, and neither it nor the background is blurred or blurred from (both
  blur passes return at once). Why: a cut is not a surface in the scene; the exit also skips most of a frame.
- **The normal is of the pixel and its adjacent pixels of the full depth**, not of the pass's texels (two pixels apart
  at half the resolution). Of the two sides an axis, the one whose extrapolation from two pixels away fits the pixel's
  depth; a pixel two away that is no surface is not extrapolated from, a side whose neighbour is none is the last
  choice. Why: such a difference is no slope, and which is smaller changed with the far plane. At the outermost pixel
  the side past the edge reads as the pixel itself and is taken for a flat one: left so. Why: with that side left out
  the outer 8 pixels are no nearer to the same view in a larger frame (at the left edge 4.9 levels of 255 off, not 4.6),
  since the samples past the edge read its depth all the same; a guard band helps.
- **A sample's depth is taken to the sample along the pixel's tangent plane.** A depth is read at its texel's center, up
  to half a texel off the sample; on a slope that is nearer by more than the bias once a pixel is about 1 Å, and a flat
  surface occluded itself. The plane's slope is at most 8 for a read of the full depth, at most 1 (45°) for one of a
  depth level. Why the lower cap: a level's texel is many pixels, as likely another surface, and steeper the result
  followed where the level's cells lie (a tile's edge, an image's size).
- **Only the depth levels in reach are built** (`getLevelsInReach`): a sample is at most the kernel's radius from a
  surface at the near plane or behind it, so at most `radius · sqrt(1 + t²) / (near − radius)` focal lengths from its
  pixel (`t`: the tangent of the widest angle off the axis), by `radius` alone with an orthographic projection; all of
  them for the multi-scale kernel (its radii follow the size on screen) and where the kernel reaches the camera. The
  shader's last level is the last built (`uLevelCount`). Why: the pyramid was a third of the pass's cost with the
  structure small in view; a bound too low then reads a finer level, never a stale one. A frame's context builds all of
  its levels.
- **A kernel for each multi-sample that draws its own occlusion** (`SsaoPass.kernel`: another slice of the vectors,
  turned): their noise averages, 16 samples of 32 as 256. Kernel 0 for a frame of its own, for a canvas that reuses its
  occlusion across samples (`reuseOcclusion`, its default) and under illumination. A kernel is a uniform: no new
  program. The vectors are the same in whatever order sample counts are asked for (a vector's candidates by its place in
  the table): a noise figure does not depend on what drew before.
- **Every length of the pass follows the camera's scale**: the radius, the blur's depth bias, and how far in front of a
  sample a surface is to occlude it (`SampleBias`, 0.025 Å, against the depth's rounding on a flat surface).
- **The sample count is a define.** Why, against section 1's rule for kernels: it does not follow the frame's size, and
  a loop bound at run time cost 2 to 4% a frame, a new pipeline 40 to 70 ms once a value.
- **A sample past the viewport reads the border's depth** (clamped), on the canvas; an image has its band (section 2).
  That depth is taken to the sample along the pixel's tangent plane as any other, over the whole way from the border: a
  flat surface that leaves the view stays unoccluded at its edge. Why: a band costs pixels every frame, and any other
  read there is as much a guess.
- **The packed depth's step is the range's 2⁻²⁴**, and the weights of the upsampling and the blur are by that depth's
  difference: with a far plane at 1,000,000 Å (a step of 0.06 Å) some 40 values of a 128² frame differ from a near
  range's by more than 8 of 255, at the atoms' edges (`webgpu-occlusion-near-contour` bounds it). Why it stays: a floor
  of the step under the upsampling's weight (0.001 Å otherwise) softened every edge (204 values, 565 at four steps), and
  rounding the pixel's depth as the texel's was worse too (140).
- **The shaders are written twice** (GLSL, WGSL) and compute the same: a change is drawn on both, each backend with a
  test of its own for the near plane and a flat surface (`webgl-occlusion`, `webgpu-occlusion-*`), and the visual tests
  compare the two (`postprocessing/occlusion/**`, with a cut by the near plane and a flat surface at a slant).

## 4. Illumination

Screen-space path tracing (`IlluminationPass`, `passes/illumination.ts`; `TracingPass`, `passes/tracing.ts`;
`TraceRanges`, `passes/trace-ranges.ts`; `DenoisePass`, `passes/denoise.ts`; the shaders `trace`, `trace-ranges`,
`illumination-denoise` and `illumination-compose`): rays from each pixel's surface marched through the depth, averaged
over iterations, denoised, then joined with the surface's color. A ray that leaves the scene brings the light its last
surface is lit with, so a surface nothing occludes looks as it is shaded.

- **A ray is looked at where something may be hit, not at even steps** (`rayMarch`). Its first pixels are looked at in
  any case. The rest of its way, up to `rayDistance`, is cut into stretches, each longer than the one before, three for
  about four looks; the looks (`steps`) are shared evenly among those that a surface may be in. Why: steps at fixed
  places, far apart far off, jump over thin things: light shone through a cartoon's ribbons, and more steps were a dear
  cure, four times as many for as little light.
  - What may be hit is told by cells of the depth (`TraceRanges`), those of a level `2^l` pixels a side: the nearest
    front and the farthest back of the surfaces seen in each. A stretch is judged by the two cells its ends are in, of a
    level as large as it is long. They are in one float32 texture, about 7 bytes a pixel, made once for each traced
    image: a texture without mipmaps is one that every backend draws into and reads. The first level is beside the
    others, those below each other (`TraceRanges.getOrigin`). Why: all in a row are wider than the depth, and an image
    as wide as a texture can be came out blank.
  - A look reads the farthest surface of 2 × 2 pixels, front and back at once (the first level's blue and alpha), not
    the full depth. Why: one read in place of three, a quarter of the trace's time, for nearly the same light (a cartoon
    0.6 levels of 255 brighter); any other of those pixels hides more of it from rays along a surface.
  - The first pixels take three looks at the full depth, 2, 4 and 8 pixels on, a later bounce's one, 4 on. Why: with the
    first and the last alone, light came past small neighbors, by up to 20 levels of 255 in small views.
  - Past a tile the context's cells are read, and its texels as they are, as large already (§2). Its looks are elsewhere
    than in the whole frame: other noise, no seam.
- **Few looks only where a GPU has no time for more, or that is not known yet** (3 of 8 at the least, `TraceQuality`).
  Why: rays with few looks pass through what should block them, so a view that turned was too bright and got darker once
  it stopped; more rays show less than that, whose noise the denoise takes out.
- **A depth is taken to the ray along the tangent plane of the surface it left** (`getSlopeShift`), within the texel
  read and up to four pixels from the ray's start. Why: a depth is its texel's center's, up to half a texel off the ray,
  and a ray's first steps are shorter than a pixel; a lone sphere occluded a third of its own rim. The slope is at most
  8: the texels around a steeper pixel are as likely another surface's. Farther from the start the surface read is
  another: the plane gains nothing there, and with the larger texels of a tile's context (§2) it made a tile brighter
  than the whole frame. Past the view's border the border's depth is taken as read: carried on along the plane, it made
  close views far too bright.
- **There a hit counts only if it is one along the plane of the surface read, too** (`getTexelSlope`, by that texel's
  normal). Why: where two atoms meet, the depths of the other, taken along the plane of the first, seem nearer than they
  are: a dark line along every contact. Judged at hits, not at every step: the normal is a read more, for the same
  image.
- **A pixel's rays leave the flat facet it shows, not the smooth surface of its normal** (`getFacetNormal`): the plane
  through the depths of the pixels beside it, on each axis of the side more along the normal's surface (past an edge
  there is another), the normal itself where the two are more than 45° apart. Their directions are lifted some 6° off it
  (`liftOff`), a light's off the smooth surface instead. Why: the normals of a coarse mesh are smoother than it is, and
  a ray along the smooth surface runs into the facets around: whole facets dark.
- **A light's rays may run beneath the facet they leave** (`getDive`), as deep as its plane rises over them, until they
  are more than a pixel in front of what is drawn. Why: they all go one way. Lifted off each facet by how far it turns
  from the light, those of one pass over what hides the light from the next: wedges in the shape of the triangles
  wherever a surface turns away from a light. The ambient light's rays go every way, and a lift of some does not show;
  beneath the facets they find more of a coarse mesh dark (a lone atom's pixels: 13 % in place of 2 %).
- **Each light reaches a surface by its own rays** (`shadowEnable`, on by default; `getShadowShare`): of the shading,
  the ambient light's part is left where the pixel's ray leaves the scene, a light's where a ray toward it does. Why:
  one share for all of the shading, as with it off, dims a light where the sky is covered, though the light is in plain
  view: about twice as far from light cast exactly.
  - The lit shaders write the ambient light's part, by luminance, into the alpha of the shaded input (`ambientPart`): no
    target more. It is 1 for what is drawn unlit, which no light's shadow falls on. It is no coverage: bloom, which
    reads this input, takes what is drawn as opaque.
  - The rest is one number for all lights, split by the diffuse light of each: a highlight takes part in the shadows of
    all. Every light is traced: one takes the trace a quarter longer, two or three about twice as long.
  - A shadow takes of the light, not of what is shown of it: what is brighter than can be shown is cut off after the
    shadows, by ray (`getShadowShare` is more than 1 there). Why: of three strong lights two light a surface as bright
    as it gets, and the third's shadow, taken off the shading that is cut off already, was too dark by up to 100 levels
    of 255.
  - A ray toward a light starts on the surface and takes the thickness the image gives (`shadowThickness` 0). Why: with
    half an Å, or from a start up to an Å off, a light shines through atoms.
  - Its looks are moved by a random part of the way to the next (`rayMarch`'s `shift`). Why: a pixel's rays toward a
    light run alike, and by the same looks all of them miss the same thin ribbon: dark patches on a cartoon that no
    number of rays takes out. The rays that bounce spread to all sides, there it gains nothing.
  - Where a bounced ray leaves the scene, all lights shine on its last surface. Why: rays toward them from there as well
    cost more than those from the pixel, for a seventh of the error left.
- **Rays march in the target's uv, by the view's projection carried onto the target** (§5; the trace's `uProjection` and
  `uInvProjection`, the denoise's `uEye`): carried over once a frame, not at every step of a ray.
- **A bounced ray goes on from where the ray was last in front of what it met** (`trace`): the search for a hit keeps
  the last place in front of a surface and the first behind one (`binarySearch`), and the texel at the second gives the
  color and the normal. Within the ray's first pixels, where its look goes by the slope of the surface (`rayMarch`), it
  goes on from the texel's surface. Why: from beneath a surface the ray is blocked at once, and reflected light was
  lost, up to half of it by few looks; the texel's surface is beside an outline often far in front of the ray.
- **A ray that goes far behind a front met a side that the image does not show** (`trace`): it is more than a pixel and
  the search's last step behind the front, taken along its slope, or meets it from behind. It goes on as off an upright
  wall that faces it, in the front's color, tilted to the viewer by 1/16. Why: by the front's normal, or by that of
  whatever surface is beside it, the dark sides of a packed structure's atoms were as bright as their fronts, but not
  right beside an outline: a black line around every atom, most of all by ambient light alone. Upright, whole molecules
  were too dark by 1 level of 255 more; tilted by more, the light from the viewer's side comes off the sides that are
  turned from it.
- **Behind the fronts, space is as crowded as the particles' density grid says** (WebGPU; `FrameOccluder`,
  `getHiddenDensity`), with `thicknessMode` `auto` where the frame has such a grid (`canvas.md §1`; `hiZ.occluderGrid`
  turns it off). A solid surface blocks every ray up to `frontThickness` behind its front. Farther behind, a ray adds up
  the density along its way and is stopped at a random depth of it; it meets a wall there, in the front's color. How far
  back everything reaches is not drawn. Why: with one depth a pixel, the farthest back behind it, a crowded cell is
  solid behind its front, and what stands deeper gets no light; and drawing it was most of what a full cell took. In
  five views of two cells the light is 11.3 levels of 255 off that of rays cast at their atoms as far as `rayDistance`
  (256 Å), in place of 16.0 (blocks of 8 × 8 pixels), and they turn 1.3 to 2.6 times as fast. Off that of rays of any
  length it is 12.2, in place of 13.2, and farther off than before in the widest view (12.5, 10.6).
  - `frontThickness` is 32 Å, chosen by those views; a protein of 50 Å reaches about as far behind its visible side.
    Without it a molecule is no more solid than its surroundings, and light comes through it. 16 to 64 Å differ little.
    It is that of a material `density` of 0.5 (spacefill, surfaces), and goes by it: a cartoon (0.1) blocks 6.4 Å. Why:
    a cartoon is mostly gaps, and as thick as spacefill it lay in the shadow of itself. So particle targets have the
    density of their type as structures do (`SparseDensity`), not one for all; what stands in for a target without a
    trace or bonds is as solid as spacefill, of a material of its own (`getTargetMaterialId`), density being a uniform.
  - The density counts three times (`HiddenDensity`). Why: the grid's is that of molecules spread evenly over cells of
    hundreds of Å, but they stand close, and a ray starts at one. Chosen by the same views; a thicker front and a higher
    factor do much the same, so only one of them is a param.
  - It is that of one content, the one that hides most (`getSceneOccluder`). All else drawn is a front as thick.
  - The program reads its cells only where the scene has one (`dDensityGrid`, `sceneMayHaveOccluder`), and from the
    first frame so drawn on, a grid or not. Why: put in place in every call of `rayMarch` it is more than half of the
    program's compile time (1.3 s against 0.6 s), which every scene paid at illumination's first use; kept, no frame
    waits for a program as grids come and go. The scene's, not the frame's: a grid that hides nothing now (its object
    hidden) would else have the plan compile one program and the frame want the other.
  - A grid that comes to a view being traced is left out, its input drawn as without one, until that program is compiled
    (`TracingPass.isGridAwaited`); the view is then traced anew. Why: a trace skipped is an image without its light.
  - What the content does not draw stops nothing: what is clipped away, and what is nearer or farther than it is drawn.
  - The input decides, for all its iterations (`TracingHistory.occluder`). Why: no average is of two kinds of light. An
    image keeps the grid there was as it began, for all its tiles (`ImagePass.setOccluder`): the canvas draws meanwhile.
  - `thicknessFactor` does nothing then: it scales what is drawn. `shadowThickness` takes the front thickness's place
    for the lights' rays, the density counts from it on. Not along a ray's dive beneath the facets it leaves
    (`getDive`): there it is in front of nothing hidden.
  - What stops a ray there gives off no light. Why: it is something else than the front, whose glow it would have.
- **The ambient light that a bounced ray's surface gets is the room's there, by its normal**, where a room lights the
  scene (`environment.md §3`).
- **A ray past the near or the far plane left the scene, and so did one that meets nothing.** Why: nothing is drawn
  there, and a hit took the background's clear color for a surface's.
- **A hit beside an outline is one, whatever its texel shows** (`trace`). A look reads one surface for 2 × 2 pixels, and
  the search for the hit may end past an edge: where the texel it ends on is background, the ray hit what its look read
  (`getSurfaceTexel`). Why: taken for rays that left the scene, those were a sixth of the rays that hit a cartoon, and
  atoms standing apart got 13 levels of 255 too much light.
- **Light takes on the color of the surface it falls on**, at each bounce that of the surface the ray left; the color of
  the surface it comes from is in it already. Why: otherwise a black floor beside a red wall is lit red.
- **The average holds the light on a pixel's surface, not its color** (`TracingHistory.accumulateTarget`): in alpha the
  share of its shading that is left (by its occlusion and shadows), in rgb what other surfaces reflect and emit onto it.
  The compose lights the surface with it (`getLit`): as it is shaded by the share, in its color by the rest. Why: the
  denoise averages light alone, and colors, highlights and edges stay as they are drawn.
- **What a surface emits is on it once, however much covers it.** The shaded input has it already (bloom reads it
  there), over the lit color, which is at most 1; the share takes of the emission too, so the compose adds back what it
  took, at the renderer's exposure (`getLit`). Why: an emitter that nothing covers looks the same with illumination on
  and off, and what covers a surface dims the light on it, not the light it gives off. The color of the input is without
  the emission, on what is drawn unlit too: it colors what falls on the surface. The shaded input is stored as the
  composed image is, in half floats where that keeps light above 1. Why: in 8 bits an emitter ended at white, and tone
  mapping, bloom and an extended display had nothing above it to show.
- **An emitter lights others with twice what it shows itself** (`trace`): a stronger glow around it, kept as a look;
  once would be close to light cast exactly.
- **The average weighs rays, not iterations** (`TracingHistory.rays`). Why: the quality is adapted, an iteration traces
  between 1 and 16 rays a pixel, and the same weight for each ray leaves the least noise.
- **A pixel's rays leave its surface in evenly spread directions, not random ones** (`spreadUnitVector`): from ray to
  ray by the sequence R2 (`RayStep`), which goes on over the iterations and the jitter samples
  (`TracingHistory.allRays`); from pixel to pixel by interleaved gradient noise (`ditherNoise`), a coordinate each from
  the pixel and from the pixel with x and y swapped. Why: as many rays leave less noise, those of a pixel as well as
  those of the neighbors the denoise averages. The pass works out the sequence's place (`uSpreadOffset`): a view can
  take millions of rays, and a shader's floats would leave all pixels the same few directions. Not a lattice over the
  pixels: as little noise, but it shows as a weave. The first bounce only: spreading the second as well gained nothing.
- **The denoise averages the light of pixels on the same surface** (`DenoisePass`): four passes of 3 × 3 taps, 1, 2, 4
  and 8 pixels apart (`DenoiseSteps`), so 15 pixels around for 36 taps. A tap counts less the farther it lies off the
  tangent plane of the pixel's own surface, in pixels, so alike near and far, and the more its light differs, half as
  much in each pass as in the one before; the background counts not at all. The tap's normal is not compared: a read
  more a tap, for an image nearer to the converged one by a hundredth.
- **How much light may differ falls with the rays** (`getDenoiseTolerance`): `denoiseTolerance`'s upper end after one
  ray a pixel, then less, faster than the noise falls, down to its lower end. Why: after one ray most of a difference is
  noise, after hundreds it is the surface's, and a fixed threshold leaves a traced image blurred however long it is
  traced. Where jitter samples are averaged, each is denoised with its own rays times the square root of the samples:
  their average takes the rest of the noise out, no average takes out blur.
- **Each jitter sample of multi-sampling is averaged on its own and composed once**, all with the same weight
  (`getIterationSample`): the trace's average starts over with each. Why: averaging the running averages weighs the
  first rays, the noisiest, most; and denoising and composing cost more than a ray a pixel. A canvas shows the first
  sample as it refines, then the complete ones; an image its first iteration, then the complete ones.
- **Outlines and bloom are drawn once for the iterations of one input**, not in each (`ComposeProducers.plan`,
  `ComposeIO.input`): anew with an input drawn again, other props, targets of another size or whose storage was
  released, or after any other plan that drew them. Why: they read what the input drew, not the traced light, and took
  0.2 of an iteration's 1.7 ms (1cbs as spacefill, 1920 × 1080). A preparing plan draws nothing but binds what it is of,
  so they are bound again after one, not drawn. Why: the canvas prepares whenever it is idle, and what is drawn must not
  depend on when that is.
- **The quality follows the time the GPU takes for an iteration** (`TraceQuality`, `canvas.md §1`), not the time from
  frame to frame. Why: a browser takes frames ahead of a busy GPU, so frames came fast while they waited, and the
  quality rose until it swung. Timed is an iteration whose image was composed and that no unfinished frame was before,
  not the first of a further sample, which draws the scene as well; where other views draw into the pass between, each
  iteration does, and its time has it.
- **An iteration at rest stays within a frame at `targetFps`.** Why: the user takes a view over at any time, and what is
  being traced ends first. So more is traced only after two iterations that were fast enough, at most twice as much and
  what is expected to fit; less at once, and not as much again in that rest where two took too long (one may be the
  page's). The rays are rounded to the nearest, so two iterations a rest may be over by a tenth. Why: twice the rays
  take less than twice the time (the denoise is the same, and an idle GPU's clock rises), and rounded down a view stayed
  at one ray where one took 18 ms. Two, as a single time can be too short to be true (a pipeline that still compiles
  draws nothing). Each rest starts from what the turn traced, not from the last rest's quality. Why: another view can
  take several times as long.
- **A view that moves, and a further sample's input, trace what fits a quarter of that time**, by the time of a ray at
  the last rest: all steps with 1 to 4 rays, else fewer steps; the least of both while no time is known. Less from where
  two of its frames on end take over two frames' time, till the next rest. Why: a view that got closer took several
  times as long as at that rest. Not where they take a bit too long, as the scene is in that time.
- **Where the least of that takes a GPU more than a frame, a view that moves traces one pixel in four**
  (`TraceWork.isQuarter`): the first of each 2 × 2, into a target of a quarter of the pixels
  (`TracingPass.quarterTarget`), taken only where it is needed. Why: on a small GPU the trace is two thirds of such a
  frame, which then takes half as long. As any first iteration, that of a scene changed at rest is one too.
  - Told by two iterations of the last rest that both take that long, and till both take less than 3/4 of a frame. Why:
    a GPU that takes about a frame would trace one turn so and the next not; one of the two may be the page's.
  - Where only a slow turn tells, the scene may be what takes the time: it is on trial for three frames, and stays where
    most take 1/4 to 3/4 of what one took before; less says that the page took the time. One that failed is made again
    only where frames take half as long again, or were fast between. Why: a scene slow to draw would flicker at the
    start of each turn.
  - Off again without a rest where frames take less than a quarter of their time, so that all pixels surely have it.
    Why: a view that spins never rests.
  - **The light of the others is filled in along their surfaces** (`DenoisePass.fill`): of the 3 × 3 traced pixels
    around, by how near they are and how far off the tangent plane of the pixel's surface, as the denoise weighs its
    taps; the nearest where none is on it. Depth, normal and color are those of every pixel, so edges and colors stay
    sharp. It is drawn into the view's own average, so what reads that needs to know nothing: the denoise, marks drawn
    over the image, another view.
  - The next iteration replaces it, and where none goes on with that average (a sample of one iteration, one in all) all
    pixels are traced: nothing of it is in the image at rest, nor in one exported.
  - The rays' directions are spread over the traced pixels, not all of them (`spreadUnitVector`'s pixel). Why: every
    second value of the noise is no even spread.
- **It starts over with a scene's first content, another size and illumination switched on**
  (`IlluminationPass.resetQuality`). Why: the times of a small model had a large one turn with too many rays.
- **Without a frame rate to reach (`targetFps` 0) every iteration has full quality, and so has an image's.** Why: an
  image is drawn in no time that its quality could follow; by climbing as on a canvas it had 68 rays a pixel in place
  of 512.
- **The shaders are written twice** (GLSL, WGSL) and compute the same, but for the density grid (WGSL alone, as it is
  loaded for WebGPU's culling): a change is made in both, each backend with a test of its own for a lone atom (as a
  coarse mesh too), a shadow on a coarse mesh, the contact of atoms, atoms standing apart, the light of each light (in
  part of a canvas, from behind something far off and of strong lights too) and reflected light (between layers of atoms
  too) against light cast exactly, the color of reflected light, the cells, the noise and the denoise
  (`webgl-illumination`, `webgpu-illumination`).
- **They differ in how they march.** In GLSL one call of `rayMarch` serves every bounce, and its loops end at the most
  that the params allow, left at the uniforms (`uSteps`): one program whatever the quality. Why: Direct3D's compiler
  puts every call in place, and a second one doubles its time, over a second already; WebGL1's loops need constants, and
  a program for each quality stalled a view as it adapted. In WGSL the first and the later bounces have a call each: an
  eighth faster. In GLSL every texture is read at its one level (`readTexture`), as WGSL has it anyway. Why: Direct3D's
  compiler takes a read by derivatives out of the branch it is in, so all of them are made: more than twice the time.

## 5. A view of part of its target

A view may fill part of the target an effect draws into: a `viewport` within the canvas, stereo's eyes side by side. It
looks there as on a canvas of its own size, but for what goes by the target's pixels: the noise and the cells of
occlusion's depth levels.

- **An effect that turns uvs into positions, or back, takes the view's place in the target into account.** Shaders that
  read and step in the target's uv (occlusion, outlines, the trace and denoise of the illumination) take the view's
  projection carried onto the target, `getTargetProjection`; those that work in the view's own uv (shadows, depth of
  field, the glow light) map to it and back by `uBounds`. Why: the view's own projection takes the view for the whole
  target, so positions are stretched and shifted. Surfaces occluded themselves, a lone sphere lost up to half its light,
  and outlines were drawn where no edge is.
- **Reads beside the pixel stay within the view** (`uBounds`: `bounded`, `texture_read_bounded_wgsl`), as they clamp at
  the edge of a target of the view's own. Why: past its sides the target holds another view, or what no pass of this one
  cleared; the outline of marked parts ended a pixel or two before the view's sides.
- **An effect with grids coarser than a pixel starts them at the view's first pixel**: bloom's levels and the glow light
  at half the resolution are drawn from the corner of their targets (`levelView`, `GlowLightPass.render`), the glow
  light's cells counted from the view (`frameOffset`). Why: from the canvas' corner a cell holds other pixels of the
  view at each offset; at an odd one the glow light was up to 43 levels of 255 off, bloom up to 9.
- **Each backend has a test that compares such a view with an image of the view alone**, effect by effect
  (`webgl-partial-view`, `webgpu-partial-view`).
