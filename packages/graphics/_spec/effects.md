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
canvas's, set by `ImagePass`), so an export looks like the canvas, larger. The scene's sizes in CSS pixels (lines and
points sized in pixels: `lineSizeUnit`, `pointSizeUnit`; the levels of detail by size on screen) are drawn by the same
scale: the passes set the renderer's pixel ratio to `ScreenHelper.pixelRatio`.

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
