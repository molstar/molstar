# Effects

The canvas's post-processing (SSAO, shadows, outlines, bloom, the glow light, DOF, antialiasing, tone mapping) and the
screen effects outside graphics (`ScreenEffect`, `canvas3d/effects/`), as their params give them.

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
  reach `illuminationReach`: a path of `bounces` rays, each `rayDistance` projected, and the denoise's ±6): a ray's step
  past the tile reads the context's tracing input (`FrameContext.trace`: the depth, colour, normal and thickness its
  hits read, copied after the context's one iteration), the denoise stays in the tile; its quality fixed by the
  iteration (`targetFps` 0 in an image render), so that every tile traces the same samples.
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
  choice. Why: such a difference is no slope, and which is smaller changed with the far plane.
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
