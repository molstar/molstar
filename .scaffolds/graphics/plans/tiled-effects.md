# Tiled images: every effect

Status: done. Every effect tiles, a tiled image equals the whole within the bar; what was measured and not changed is
under step 5, the choices under Decisions.

An image past the render target's side renders as tiles (`ImagePass.getPixels`, `ImageTiles`): sub-frusta of one camera
(`Camera.Crop`), each with an overlap, stitched. Illumination was refused or turned off (`ImagePass.untileable`,
`struct.export.untileable`, `effects-off`), as was an effect whose reach passes the overlap's cap (multi-scale occlusion,
occlusion's radius close in). Goal: every effect tiles, and a tiled image equals the same frame rendered whole.

## Principle

**A pixel's computation depends on frame coordinates only, never on the tile's.** The whole render is the one-tile case
of the tiled one. Three things broke it, each with its fix:

1. **Tile-local coordinates**: noise and sizes keyed to `gl_FragCoord`, `uTexSize` or the viewport → a frame rect
   (tile origin and frame size) every pass can read.
2. **Grids and patterns that start at the tile's origin**: reduced-resolution targets, the mip chain, the 4×4 patterns →
   tile origins aligned to the largest period, reduced sizes derived from the frame's.
3. **Reach past the overlap**: an overlap that is the max of three effects' reaches, where the chain needs the sum of
   all of them, and effects whose reach is a share of the frame → every pass declares its reach; what reaches past an
   overlap budget reads a context frame (the whole frame at reduced resolution, rendered once).

## Where each effect stands (audit)

| Effect                   | Reach in frame pixels                                                                    | Tile-local before the plan                                                                       |
| ------------------------ | ---------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------ |
| SSAO, single scale       | `2^radius·ppu` + blur `(k/2)/s` + normals 2/s + upsample 1/s (`s` with the pixel ratio)  | bayer4 rotation on `gl_FragCoord`; `floor(W·s)` grid; `uPixelScale` per tile; clamp to the tile  |
| SSAO, multi-scale        | its level window's far end, farther under a perspective; blur ≤ 10 CSS px                | as above, plus the half and quarter depth copies' grids                                          |
| Shadows                  | `maxDistance·ppu`                                                                        | `screenFade` over 1/12 of the tile; a ray leaving the tile counts as lit                         |
| Outlines                 | `round(scale·pixelRatio)` + 2 (`reach` assumes `4·ceil(scale)`)                          | none                                                                                             |
| Marking                  | `edgeScale·pixelRatio` (≤ 3·pr) + 1 + its mask AA                                        | none                                                                                             |
| FXAA / SMAA / CAS        | ≤ 26.5 (default) / 58.5; `2·maxSearchSteps + 4`; +1                                      | none; not counted                                                                                |
| Bloom                    | `(spread + 3)·2^(levels+1)`: up to 7 levels by `reach` of the frame's height             | its level count by the target's height (fixed: the frame's)                                      |
| Depth of field           | `(round(blurSize·pr)−1)/2·blurSpread`, ≤ ~155·pr                                         | none (focus from the scene and camera)                                                           |
| Illumination             | unbounded: rays and bounces cross the frame; denoise ±15                                 | RNG on `gl_FragCoord` (WebGPU: tile height too); clamp to the tile; quality adapts to frame time |
| Clip ghost, volumes      | `1/r`, `1/volumeResolutionScale`                                                         | none (fixed: their texels and the jitter's noise the frame's)                                    |
| Background               | 0                                                                                        | crop handled, except the ortho skybox (uncropped) and the gradient dither                        |
| Lines, points (attenuated) | 0                                                                                      | sized by the renderer's `uViewport.w`: the tile's height                                         |
| LOD fade                 | 0                                                                                        | 4×4 Bayer on `gl_FragCoord`                                                                      |
| Output dither            | 0                                                                                        | interleaved gradient noise on `gl_FragCoord` (fixed: the frame's pixel); the backends' origins differ |
| Glow light               | 4 cells of `8·2^level` px (its radius on screen) + 2                                     | its cells' grid starts at the tile's origin (fixed: the frame's)                                 |

Every row's tile-local part is fixed (steps 2–6); what is left is under each step's Left. No pass reduces over the
whole frame (no exposure or histogram); `emissiveAverage`, `opacityAverage` and the DOF focus are scene values, the
same in every tile.

## Steps

Each step lands on its own and leaves tiling no worse; the equivalence test (step 1) grows with each.

### 1. The equivalence test

A Dawn (and WebGL headless) harness: render a fixture whole at W×H, then the same frame with `maxTargetSize` a third of
it (tiled), compare. It reports the largest difference and the count of pixels past 1 level of 8 bits: at most 1 level
for 99.9% of the pixels, a few levels only next to a depth discontinuity (a cropped projection rounds differently in the
last bits, so coverage can flip at silhouettes: bit-exact is not reachable). The same bar for the effects that read the
context (step 5): tiled and whole are one computation. Each effect parametrised over the cases that move its reach
(pixel ratio 1, 1.5 and 2, resolution scale < 1, ortho and perspective). Quick lane: one effect, a small frame; medium:
the sweep. It fails today for each row of the table above: the test list is the work list. Where levels move to the
context (bloom's, SSAO's coarse ones), whole and tiled images are also compared by eye at the default settings: metrics
alone misjudge those.

Measured on Dawn (`plugin/headless`, `webgpu-image-tiles.test.ts`: 1CBS at 240², targets of 128, so 9 to 64 tiles;
`MOLSTAR_TILES_MEASURE=1` prints each case's difference):

- Within the bar: no effects (perspective, orthographic), outlines (pixel ratio 1 and 2), FXAA, sharpening, shadows,
  both gradients (their dither within a level), depth of field at its defaults, and occlusion at a small radius (its
  rotation and half-resolution grid start at the tile, its blur hides them).
- Seams: occlusion at its defaults (2755 pixels, a line of 98) and multi-scale (5006, 128), both reaching past the overlap
  (capped at 48 px here); bloom (20603, 196).
- So far the seams are reach (steps 4–5) and bloom's grid (step 3); what step 2 fixes stays within a level where a blur
  follows. Its cases still to add: the unblurred patterns (volume jitter, LOD fade, the illumination RNG), attenuated
  lines and points, the ortho skybox, pixel ratio 1.5 and resolution scales below 1.
- SMAA is not measured: its lookup textures are decoded images, Node has none (the visual tests cover it).

On WebGL (and WebGPU again) in Chrome, the visual suite's `tiles/` cases (`tests/src/visual/cases/tiles.ts`): a case
with `tiled` renders its image again in tiles (`maxTargetSize`) and fails past the same bar, or with a seam (more than 4
pixels off on one row or column). 1CBS, a cartoon in a half-transparent surface, at 256² against tiles of 128: no
effects (perspective, orthographic), occlusion at a small radius (full and a quarter of the resolution), multi-scale
occlusion (its far levels from the context, step 5), shadows, outlines, FXAA, SMAA, sharpening, depth of field, bloom at
a short reach, a gradient, linear light. All within it on WebGL2, WebGL1 and WebGPU. The headless WebGL harness is not
written: headless-gl is WebGL1 only.

### 2. Frame coordinates

The frame comes from `Camera.Crop` (`Camera.getFrame`); each pattern keeps its own y origin (the existing patterns
count from the bottom-left in both backends: they stay as they are on the canvas, a tile adds its offset):

- Done:
  - The renderer's global `uFrameRect`: xy what a fragment's coordinates from the target's bottom-left add to be the
    frame's (0 but in a tile), zw the frame's size; `RenderCamera.crop` sets it. In the target's pixels: a pass at a
    reduced scale gets its offset in that pass's texels: picking scaled as its viewport is to the camera's, the volumes
    and the clip ghost by their camera per draw (`RenderCamera.targetScale`, the WebGL row rounded up as occlusion's);
    its size stays the frame's in pixels, so attenuated sizes there stay what its viewport gave. It sizes attenuated points and lines (were the tile's height: ~20k pixels
    off, now 0 and 3) and keys the LOD fade's Bayer pattern.
  - Shadows: `uFrameBounds` (a `bounds` window rect, the frame in uv of the target), the screen fade at the frame's
    edges (a long-ray case: 66 pixels in a line of 8 along a tile edge, now 1).
  - Gradient backgrounds: the dither at the frame's pixel (the background's `uViewport` is already the frame under a
    crop): 36k pixels a level off, now 1.
  - SSAO: `uFrameOffset`, the tile's offset in SSAO texels, keys the kernel's rotation (exact once tiles align, step 3;
    the test's tiles happen to, so it shows no change there).
  - Volumes: the ray jitter's noise at the frame's pixel (`uFrameRect`, at the volume's scale), varied by
    `uViewOffset` (the projection's off-centre terms it hashed before differ per tile under a crop).
  - Illumination: the tracer's random state at the frame's pixel (`uFrameOffset`); exact once illumination tiles
    (step 6).
  - The orthographic skybox's camera copies the crop, as the perspective one already did.
  - The output step's dither at the frame's pixel (`uFrameOffset`), and SSAO's `uPixelScale` by the canvas's CSS
    pixels (`SsaoPass.screenScale`), with the branches they were on.

### 3. Alignment and reduced grids

- Done:
  - **Every reduced scale is a power of two, always**, rounded down (`ImageTiles.reducedScale`): SSAO's `s`
    (`min(1, resolutionScale, 1/pixelRatio)`, so pixel ratio 1.5 gives 0.5, not 2/3), the clip ghost's `r` (0.75
    goes), the volume scale. Why: one rule for the canvas, whole and tiled images, so tiling never changes the look;
    rounding down never costs more; the defaults (0.5) already are. The params keep their ranges and document it.
  - `ImageTiles.grid(…, align, alignFromBottom)`: every edge of a rendered part inside the frame on a multiple of
    `align` from the frame's left and top, or its bottom on WebGL (a target's texels start at its bottom-left there),
    so a reduced target's texels are the frame's and its size is `outer / 2^k` exactly. `align` is not a fixed 64 but
    `ImagePass.tileAlign`: the coarsest grid of the passes on (SSAO `1/s`, its levels the frame's cells at any offset;
    volumes; the clip ghost; bloom's `BloomPass.Period`, 32), 1 when none: a fixed 64 costs up to 2·63 pixels a side
    for nothing, and leaves no tile at small targets. Halved where tiles of the target cannot keep it.
  - Bloom's mips need nothing more: the aligned interior tiles halve exactly, and a tile at the frame's edge rounds
    as the frame does.
  - SSAO samples its own depth at a full-resolution pixel's center (`uSampleShift`, `(s − 1)/2` texels): at `s < 1`
    a texel's center falls between pixels, and which one the read takes was rounding, changed by the tile's size (the
    small-radius case: 540 pixels differed with tiles at 2-pixel multiples, 16 now; 105 before alignment).
- Measured: occlusion at a small radius (half and quarter scale, pixel ratio 1.5) within the bar; the rest as step 1
  (reach).
- Exact texels at any size: SSAO's targets are `ceil(W·s)` texels of exactly `1/s` pixels, the last in part; its
  passes and the upsampling map uv by the frame's grid (`W·s`, `uGridSize`, `uOcclusionGridSize`), not the target's
  size (they had `W / floor(W·s)`-wide texels: the whole and the tiled image a fraction of a texel apart at the far
  edge). Odd size at a quarter scale on Dawn: 5895 pixels → 0.
- The same for the rasterizing passes, the direct volumes (`volumeResolutionScale`) and the clip ghost
  (`resolution`): targets of `ceil(W·s)` texels (`reducedSize`), drawn by a `ReducedCamera` (the viewport rounded out
  to whole texels, never past the target; the projection mapping the camera's viewport onto `W·s` texels exactly in
  clip space, as a WebGL viewport is whole texels); the composites read by the frame's grid (`uVolumeScale`,
  `uGhostScale`). The renderer sets the projection and the frame rect's offset per draw (`RenderCamera.targetScale`):
  they drew with the main camera's projection and the frame's offset in pixels. The ray reads the opaque depth an
  eighth of a texel inside the pixel past a texel's center (it falls on a pixel's edge; WGSL's `110 / 55` came out
  under 2), the composite's depth-aware upsampling takes the same pixel. Odd size (234) at a quarter scale on Dawn:
  the direct volume 26138 pixels (204 in a line) → 0, the clip ghost 2626 (105) → 0; at half scale 1694 → 0.

### 4. Reach as a pass contract

- Done:
  - **Each effect states its reach**: `reach(value, view)` on `ScreenEffect` and `ComposeProducer` (an antialiasing
    mode's own), in frame pixels at `ReachView` (pixels per Å at the nearest depth, the pixel ratio, the frame's size,
    the canvas's height and the field of view),
    an upper bound; none where it reads its own pixel only (tone mapping). `chainReach` (`effects/reach.ts`) sums
    them as the frame runs them: the compose producers' largest (side by side on the scene, with the passes before the
    chain: marking's edges, the clip ghost's, the volumes' upsampling), plus the output chain's effects' sum. With a
    scene only what draws in it (bloom's emissive mode). `ImagePass.tileReach`/`tileOverlap` over the canvas's effect
    list; Struct\*'s plan over the default list, from its look. `ImageTiles.reach`, `TileEffects` and
    `ImagePass.tileEffects` removed.
  - The reaches, from the shaders: SSAO `2^radius·ppu` (multi-scale: `getMultiScaleReach`) + `((k−1)/2 + 1)/s`;
    shadows `maxDistance·ppu + 1`; outlines `round(scale·pr)`; glow light 4 cells of its level + 2; bloom
    `(spread + 3)·2^(levels+1)`; DOF `(round(blurSize·pr)−1)/2·blurSpread + 1`; FXAA its search (26.5 at 12 steps) + 1;
    SMAA `2·maxSearchSteps + 6`; CAS 1.
  - **Bloom and depth of field tile**: out of `untileable` (illumination alone), Struct\*'s `untileableOf` too. Bloom's
    level count and reach by the frame's height (`Camera.getFrame`), not the tile's.
  - **The output step's dither at the frame's pixel** (tone mapping's `uFrameOffset`): it dithered by the tile's, about
    a quarter of the pixels a level off wherever the chain is half-float (bloom, the glow light, linear light).
  - Struct\*: an effect reaching past the overlap's cap is turned off by its id (`passProps`), the others' reach the
    overlap.
- Measured (240², targets of 128): bloom 1 pixel past a level (was 29,758; its reach of 61 px past the 48 px cap, what
  it reads there faint), bloom at a short reach 1 (92 before the dither fix), DOF and FXAA within the bar. Left as
  known: occlusion at the defaults and multi-scale, their reach past the cap (step 5).
- The budget stayed three eighths until the context frame (step 5) read what reaches past it: an eighth before that
  turned every reach between the two into a seam. Lowered in step 5 (The budget an eighth).
- The glow light's cells are the frame's (`8·2^level` pixels): each pass keys them by the tile's offset in the frame
  (the reduce's `uCellOffset`, a halving's `uInShift` where the level below starts at an odd cell, the gather's
  `uCellOffset`), a tile's cells one more than it covers; no `tileAlign` (its level is a view's). At half resolution
  the tiles align to 2 and the light's pixels map by the frame's grid (`gridSize`), read at their first pixel's
  centre (`uSampleShift`); the reduce reads depth at a pixel's centre (nearest, not at the filtered read's corner:
  which pixel it took was rounding, changed by the target's size). Dawn, 720×384 on targets of 512: exact.

### 5. The context frame

- **The overlap budget an eighth of the target's side** (`overlapBudget`; `maxOverlap`, three eighths, what an effect
  reading no context may take), with the context reading past it. Why: a tile's own share of what it renders is
  `(S − 2o)² / S²`, 56% at `S/8`, 6% at `3S/8` (about 9× the renders).
- Multi-resolution passes split by level: **a level at scale `2^−j` with `j ≥ k` (the context's) reads the context;
  the finer levels render in the tile** and their reach counts in the overlap. Bloom: its levels to the context's scale
  in the tile, the coarser (the bulk of its reach) from the context; SSAO: below.
- A single-resolution pass whose reach exceeds what is left of the budget reads the context for the part past the
  overlap (shadows, illumination's rays).
- When a frame tiles and some pass's reach exceeds the budget: render the whole frame once, uncropped, at the largest
  power-of-two fraction that fits the target (`2^−k`), keeping what the far reads need: depth (and its half/quarter
  levels), normals, and for illumination the shaded and colour inputs. Each tile binds it with its frame rect.
- Reads: inside the tile's outer rect → the tile's own targets; outside it and inside the frame → the context; outside
  the frame → as today. One `sampleFrame` helper per input, used by:
  - **Multi-scale SSAO**: the half and quarter depth copies become a depth pyramid, and a sample reads the pyramid level
    its spacing selects, nothing else (today: past 32 texels the half, past 64 the quarter). The whole render builds
    every level itself; a tiled one builds the levels finer than `2^−k` per tile and takes the rest from the context.
    Same inputs, same level choice: tiled and whole are one computation, no special case. The overlap holds every
    level finer than the context (step 4).
  - **Bloom**: its coarser levels the frame's (below: gathered from the tiles, not the context's render).
  - **Shadows** past the overlap: the ray continues in the context's depth.
  - **Illumination**: a ray leaving the outer rect continues against the context's depth, normals and colour.
- The context's memory counts in `ImagePass.getByteCount` and Struct\*'s export plan (`peakBytes`).

Done (the context, SSAO's far samples, the depth pyramid):

- `FrameContext` (`passes/frame-context.ts`): when an effect that can read it reaches past the cap, `readTiled` renders
  the whole frame once at `ImageTiles.contextScale` (at most a half), copies its opaque depth (in SSAO's level format)
  and its transparent depth, and binds it as `DrawPass.frameContext` while the tiles render. Its bytes count in
  `getByteCount` and `peakBytes`.
- Reach: a descriptor's `contextReach` is what stays in the tile; `chainReach` with a budget counts it and lists the
  effect in `context`. Occlusion's is its blur and upsampling; Struct\*'s plan no longer turns occlusion off.
- SSAO (WGSL, GLSL, `dFrameContext`): a sample is clamped to the frame (`uFrameBounds`, the frame in the tile's uv, a
  `bounds` window rect); outside the tile it reads the context's depths at the frame's uv.
- The depth pyramid (`passes/depth-levels.ts`, `DepthLevels`): multi-scale's half and quarter copies became levels 1 to
  10 in one atlas texture a depth (the texture units as before), each copied from the full depth, the texel nearest its
  center. A sample at `d` SSAO texels past 32 reads level `floor(log2(d / 16))` (as the half and quarter did up to 64,
  continued). A level's cells are the frame's at any tile offset (below), so a tile reads its own levels, and the
  context's pyramid, the level as wide in the frame (`uContextLevelShift`), for a cell whose center is past the tile.
  The context builds its pyramid from its depth copies.
- Single-scale occlusion reads the pyramid too: its far samples a level, as multi-scale, in both renders (was the full
  depth at any distance, which the context's coarser depth could not match). Within 32 texels the full depth, the
  tile's own, so that near zone counts in what stays in the tile (`contextReach`); outside the tile level 0 maps to the
  context's level 0. The levels are nearest texel reads, not the linear filtering of packed depth behind the 2024 mobile
  artefacts of the half and quarter targets (not checked on a phone).
- The context's view (`ImageTiles.contextView`): its sides rounded up, the frame at its scale cropped from the first
  texel, a frame's uv mapped to the context's (`uContextUv`). A shift aligning their sample points by half a texel was
  measured worse (216 against 93) and dropped.
- Bloom past the overlap, two passes over the tiles: a tile draws the levels whose reach fits what the output chain
  leaves of the budget (`getBloomTileLevels`, `ReachView.budget`, `FrameContext.budget`); a first pass over every tile
  (`FrameContext.gathering`, nothing read) copies its inner part of the next level into a frame-wide one
  (`FrameContext.target`); the first tile of the second pass runs the chain from it once on the whole frame, at the
  whole render's sizes and weights; each tile's up chain reads that level by the frame's uv (`dContextInput`). Whole
  and tiled one computation. Taking the coarser levels from the context's render instead (at a half or a quarter) was
  measured worse than cutting the reach at the overlap except at bloom's largest reach: a feature a pixel or two wide
  glows differently at the context's resolution (exact with a context at the frame's size). Costs a second render of
  every tile; Struct\*'s `peakBytes` counts the frame's levels. The context's render only where an effect reads its
  depths (`FrameContext.rendered`: SSAO reads them only then).
- The compose producers' budget is what the output chain leaves of it (`chainReach`'s `chain`), so that a producer
  keeping part of its reach in the tile fits with the chain.
- Shadows past the tile: a ray's step outside the tile reads the context's depth at the frame's uv (`contextReach` 1:
  its own pixel stays), its fade at the edges of what it reads (`uReadBounds`).
- The guard band, whole and tiled: the context covers the frame and a band past its edges (`ImageTiles.context`: the
  effects' `guardReach`, `chainReach`'s `guard`, at most an eighth of the longer side, `maxGuard`, in whole context
  texels; the scale the largest fitting both), so that SSAO's samples and the shadows' rays past the frame's edge read
  real depth, not the edge's clamped. With the guard band on (step 6b) only, past the frame's rendered band; a whole
  image then renders the context too (the frame a crop of itself). Struct\*'s plan counts it (`contextGuard`).

Measured on Dawn (240², targets of 128: a context of 120², the overlap the floor, 16):

- Occlusion at its defaults: 131 pixels off, a line of 8 (was 2755, 98). With a context at the frame's full size: 1
  pixel, so the binding is exact and what is left is the context's resolution. With far samples reading levels (480²,
  targets of 256, 36 tiles): at most 2 levels, none past the bar's 2. Untiled, the levels change its look little:
  2 levels at its defaults, 3 with transparency, 9 on 0.8% of the pixels unblurred (sample noise the blur hides); the
  other occlusion visual cases unchanged; alike by eye. The overlap at the cap (48) instead of the floor: 68 pixels, a
  line of 6, at 64 tiles instead of 9.
- Multi-scale: with the context's depth alone 98, a line of 5 (was 5006, 128); with the pyramid 23, a line of 3,
  within the bar (28, a line of 3, with the near zone in the tile). Untiled, the levels past the quarter change its
  look little: the six multi-scale visual cases at most 22 levels on 12% of the pixels (the ladder at its widest), the
  256² ones 2 pixels; alike by eye.
- Shadows at 32 steps, 40 Å (rays far past the overlap): 33 pixels, a line of 5 (cut at the tile: far more, seams);
  at 960² on targets of 256 624, a line of 89: a ray's binary hit against the context's coarser depth, along a
  shadow's edge.
- The guard band: a whole image of 480² zoomed in, 1CBS past every edge, against the middle of a frame 120 px larger a
  side (pixels past 8 levels): occlusion 32 (122 without), shadows at 20 Å 5931 (23153 without; what is left reaches
  past the band's cap of 60). Alike by eye, the edges no longer lit where a caster lies past them.
- Bloom (pixels past a level): threshold 0 at 240², 1 (its reach cut at the cap: 1; from the context's render:
  2071); emitters on black at its largest reach, 480² on targets of 256: 0. At 960² on targets of 256, emitters at
  the largest reach: 1 (cut: 74% of the pixels, seams at the tiles' edges; the context's render: 51%, no seams, at
  most 25 levels). A silhouette pixel flipping under the tile's projection glows: a blob of a few pixels.
- The visual `tiles/` cases with default occlusion (opaque, and its transparent variant, not kept), multi-scale and
  bloom at its largest reach (kept) within the bar on WebGL2, WebGL1 and WebGPU (256², tiles of 128).

The gathering pass drawing only what bloom reads (`FrameContext.gathering`, `FrameContext.Gatherer`): a tile draws the
scene's passes (bloom's input: the opaque and transparent colour and depths, the emissive render) and bloom's producer
alone (`ComposeProducers.plan`'s `only`); the other producers (SSAO, shadows, outlines, the glow light), the compose
program, the clip ghost, the helpers, the output chain and marking are skipped (`DrawPass.planEye`,
`renderPostprocessing`), and nothing read (as before). Every effect of the chain's output reads the composed image, not
bloom's input, so none must stay.

- Measured on Dawn (1CBS with emissive ball-and-stick, 960² on targets of 256, before and after interleaved in one
  process, 7 runs each, medians; other GPU suites running): bloom alone at its largest reach (225 tiles) 974 → 844 ms;
  with occlusion, outlines and FXAA (900 tiles) 5943 → 5058 ms; luminosity mode with occlusion and outlines 7478 →
  6287 ms. The images bit-identical to before (their hashes), the guard band's case (480×512 on 512) too. What is left
  of the gathering pass is the scene's draw and the per-render overhead.
- The Dawn bloom cases unchanged (largest reach: 0 pixels off; with the guard band 12, a line of 5); the visual `tiles/`
  and `postprocessing/bloom/` cases pass on WebGL2, WebGL1 and WebGPU.

Done (the levels on the frame's grid):

- A depth level's cells are the frame's at any tile offset, as the glow light's (step 4): `DepthLevels.plan` keys them
  by the tile's offset in the frame, in SSAO texels (a level's texel `i` the frame's cell `i + floor(offset / 2^j)`, its
  depth read at the cell's center pixel's center: on a texels' boundary which one a nearest read took was rounding), a
  level one cell more a side; the SSAO pass maps a sample to the frame's cell (`uLevelOffset`), the cells whole within
  the frame and its band (`uLevelBounds`), as the whole render. A tile reads every level of its own; a cell whose center
  is past it reads the context. `uOwnLevels` gone; `tileAlign` SSAO's texel, not the quarter: at 240² on targets of
  128 the occlusion cases 64 tiles, not 225. Occlusion's reach adds a far sample's cell, its center up to 1/32 of the
  distance past it.
- Why not the tiles aligned to the coarsest level a tile reads: that level's texel (up to `2^10` SSAO texels) more
  overlap a side, its count by the view, and halved where tiles of the target cannot keep it (off the grid again); keyed
  cells cost a texel a level and keep the alignment at the SSAO texel.

Measured on Dawn (pixels past a level, a line):

- Multi-scale within the overlap (no context; 512² on targets of 384, full resolution, spacing 1, `reach` 0.3,
  orthographic, 25 tiles): 0, max 1, 45 pixels off at all, exact (was 522 off at all, past the bar's 0.1%). Its
  perspective variant with 30% more overlap: 0 (was 54, a line of 5).
- With a context, its resolution is what is left: multi-scale 21, a line of 3 (28 before, at 225 tiles; at the
  texel's alignment with the quarter's own levels 36, a line of 5); occlusion at its defaults 3, a line of 2 (0);
  its guard band 19, a line of 5 in two blobs of a few pixels on a row (17, a line of 3, at the quarter's alignment:
  the tiles' edges elsewhere), no seam. The visual `tiles/**` and `postprocessing/occlusion*` cases pass on WebGL2,
  WebGL1 and WebGPU.

Done (the budget an eighth):

- `ImageTiles.overlapBudget` (an eighth of the target): past it an effect reads the context's one render where it can
  (occlusion, shadows, illumination's paths). The overlap's cap stays three eighths (`maxOverlap`) for what reads no
  context: outlines, depth of field, the glow light (144 px at 720² on targets of 512, past that target's eighth),
  FXAA, SMAA, bloom within its reach; cutting them at an eighth would seam them or turn them off, and they have no far
  read to move to. Why the split: the context covers a reach at the cost of one render of at most a target, so the
  budget can drop to where tiles are cheap; a context-less reach either fits the tile or is lost.
- The budget raised to what the tiles overlap anyway (`ImageTiles.tileBudget`: the effects' overlap at the eighth, the
  floor, at most `maxOverlap`): an effect within that stays in the tile, exact and with no context render. With
  `overlap` ≤ the first's, the raise never adds tiles.
- Bloom: its levels are gathered by a render of every tile, not the context's one render, so it gathers only past
  `maxOverlap` (the descriptor's `contextGathers`, `chainReach`'s `gatherBudget`); gathering anyway, it keeps in the
  tile the levels within the budget (`FrameContext.budget` the budget less the chain), not three eighths. Lowering its
  gathering threshold too would add a second render of every tile where it now has none.
- Struct\*'s plan the same (`gridOf`: `tileBudget`, bloom's gather budget `maxOverlap`).

Measured: the Dawn suite (240², targets of 128: the eighth is 16, the floor) unchanged in every case but bloom, whose
overlap halves at the same difference (31 → 16, 60 → 30 at 480² on 256; 64 tiles both, the bloom grid's alignment
kept at a larger period); a new case, shadows of 0.25 Å (31 px at the near plane, between the eighth and three
eighths): 16 tiles → 9 reading the context, within the bar (1 pixel). Occlusion's near zone (64 px at half
resolution, step 5 Left) keeps it at 48 on targets of 128. Tile counts by `ImagePass.tileReach` and `ImageTiles.grid`
(bloom on luminosity; pixels per Å at the nearest depth):

| Frame on target | ppu | Effects                    | Overlap (context) before | Tiles | After                  | Tiles |
| --------------- | --- | -------------------------- | ------------------------ | ----- | ---------------------- | ----- |
| 8192² on 4096   | 20  | occlusion                  | 656                      | 9     | 80 (occlusion)         | 9     |
| 8192² on 4096   | 40  | occlusion                  | 1296                     | 36    | 80 (occlusion)         | 9     |
| 8192² on 4096   | 40  | occlusion, shadow, outline | 1296                     | 36    | 121 (occlusion)        | 9     |
| 8192² on 4096   | 40  | occlusion, bloom           | 1296                     | 64    | 960 (occlusion)        | 25    |
| 16384² on 4096  | 20  | occlusion                  | 656                      | 36    | 80 (occlusion)         | 25    |
| 16384² on 4096  | 40  | occlusion                  | 1296                     | 144   | 80 (occlusion)         | 25    |
| 16384² on 4096  | 40  | occlusion, bloom           | 1296                     | 225   | 960 (occlusion)        | 81    |
| 8192² on 2048   | 20  | occlusion                  | 656                      | 144   | 80 (occlusion)         | 25    |
| 8192² on 2048   | 2   | bloom                      | 480 (bloom)              | 121   | 240 (bloom)            | 49    |
| 8192² on 2048   | 20  | occlusion, bloom           | 656 (bloom)              | 484   | 240 (occlusion, bloom) | 49    |
| 4096² on 1024   | 2   | bloom                      | 240 (bloom)              | 256   | 120 (bloom)            | 64    |

Unchanged: what fits the eighth (occlusion far away, shadows within it), what already read the context (occlusion close
in on small targets, illumination), what reads none.

Done (the gathering pass under illumination):

- It traced every iteration of every tile (`IlluminationPass` plans its own frame), though bloom reads the tracing
  input's shading (`shadedTextureOpaque`, the transparent input), the same in every iteration, not the traced light:
  it traces one (`ImagePass.illuminationProps`, as the context's render). Measured on Dawn (240² on targets of 128, 225
  tiles, bloom at its largest reach): at 8 iterations the gathering pass 78 s → 0.6 s of 162 s; at 3 iterations the
  image 6.8 → 3.7 s (emissive), 4.4 → 2.9 s (luminosity), bit-identical (their hashes). A Dawn case: illumination with
  bloom gathering, 54 pixels off (the bar 57), scattered.

Done (multi-scale's reach bounded):

- Its reach was `reach` frame heights; its levels' far end is at least `2^(spacing + 2)` times the near end
  (`getLevelWindow`: 512 CSS px at the defaults), and under a perspective a sample nearer the camera lands farther on
  screen. `getMultiScaleReach` counts both: the window's far end in the canvas's CSS pixels (`ReachView.canvasHeight`,
  the image's screen scale), times `√(1 + a²) / (1 − k)` under a perspective (`ReachView.fov`; `k` the radius over the
  depth, the far end over the frame's height at any depth; `a` the frame's widest tangent off its axis), the whole frame
  where `k ≥ 1`. Struct\*'s plan the same (the view's size by the pixel ratio).
- Measured on Dawn: 512² on targets of 384, `reach` 0.25, full resolution, perspective (90°), the overlap asked for 144
  (what a tile can overlap): 2049 pixels off, a line of 73, with the stated reach in the tile (132); exact with it past
  (the context). The bound against offsets sampled in the frustum (1600×900, 60°): 10% past the farthest of 200 000.
  Since the budget an eighth, a reach past it reads the context anyway: the bound matters where the overlap is raised
  (asked for, or by another effect).

Measured, not changed:

- In emissive mode the gathering pass draws the scene's colour for its depth alone (bloom reads the emissive render and
  the depths). Its whole opaque colour draw skipped (an upper bound for a depth-only one) on Dawn (960² on targets of
  256, 225 tiles, emissive ball-and-stick, bloom at its largest reach): the gathering pass 175 → 157 ms, the image 470
  → 448 ms. A depth-only scene pass in the three transparency paths (and WebGL1's packed depth) for under 5%: not
  worth it.
- Illumination on thin geometry (ball-and-stick at a tenth of the size, 240² on targets of 128): a ray past the tile
  tests the context's half-size input, where a stick a pixel or two wide is partly lost, and hits differently. Without
  emitters that is noise: at 3 iterations 641 pixels off (rays of 4 Å) and 8234 (256 Å), at 12 iterations 26 and 19,
  within the bar (a line of 6, as the other illumination cases). With emitters (emissive sticks) a hit's light is far
  brighter: 745 pixels at 3 iterations, 1418 at 12, scattered, as many brighter as darker, alike by eye. The context at
  the frame's size would be exact but does not fit where a frame tiles (step 6's measurements).

### 6. Illumination, deterministic

- RNG on frame pixels (step 2); in an image render, no adaptation to frame time (`getAdjustedProps` off: fixed `steps`,
  `refineSteps`, `rendersPerFrame`), so every tile runs the same samples.
- Denoise's ±15 and the compose chain count in the overlap (step 4); rays past it read the context (step 5).
- Out of `untileable`.

Done:

- An image traces at `targetFps` 0 (`ImagePass.illuminationProps`): the steps raised by one an iteration from the same
  start in every render and tile (`restart(true)` per render), whole and tiled alike. The context's render one
  iteration (`maxIterations` 0): its tracing input is what it keeps.
- Reach (`illuminationReach`, shared with Struct\*'s plan): a path of `bounces` rays, each `rayDistance` projected at
  the nearest depth (a bounce starts where the last hit; one ray measured short: a forced overlap of 48 instead of 16
  took 71 pixels to 7), and the denoise's ±15. Past what the chain leaves of the budget the paths read the context, the
  denoise stays in the tile (`denoise + 1`); past the frame its guard band (`guard`). The bound is at the camera's near
  plane, so in practice the paths always read the context.
- The context keeps the tracing input (`FrameContext.trace`, `TraceInput`): colour (half float where it renders, else
  bytes), normals and thickness copied after its iteration, with its depth. The trace shaders (GLSL, WGSL,
  `dFrameContext`): a hit's depth, thickness, colour and normal outside the tile read the context at the frame's uv,
  the march clamped to the frame and its band (`uReadBounds`); bounce 0 reads its own pixel.
- Struct\*: `untileableOf` empty; `gridOf` counts illumination's overlap and context (`traced`: `peakBytes` 16 bytes a
  context texel more).

Measured on Dawn (240², targets of 128, 9 tiles, overlap 16; 4 iterations): rays of 4 Å, 71 pixels past a level (max
44), a line of 6; of 64 Å, 271, a line of 11 (a ray's hit against the context's coarser input, scattered, no seam).
Each render deterministic (twice the same: 0). The visual `tiles/illumination` (256², 8 iterations, 4 Å) within the
default bar on WebGL2, WebGL1 and WebGPU; the illumination visual cases unchanged on all three.

The context stays at a half (measured on Dawn, 240², targets of 128; pixels past a level, the longest line):

| Context, overlap               | 4 Å, 4 iterations | 64 Å, 4 | 4 Å, 32 (the default) | 256 Å (the default), 32 | Tiles |
| ------------------------------ | ----------------- | ------- | --------------------- | ----------------------- | ----- |
| Half, 16 (kept)                | 71, 6             | 271, 11 | 38, 4                 | 33, 4                   | 9     |
| Half, 48 (the cap)             | 7, 2              | 180, 7  | 16, 1                 | 19, 3                   | 64    |
| The frame's size, 16 (a probe) | 3, 2              | 6, 4    | 1, 1                  | 2, 1                    | 9     |

- At the frame's size the binding is exact: the half's coarser input is the whole difference. Not taken: a frame
  tiles where it passes the device's target (the default cap), so a context at its size passes the texture limit too
  (a half is the largest that fits up to twice it), and it holds 24 bytes a frame pixel (a frame of 16k² 6 GB). A
  frame-wide input gathered from the tiles (their input is a pixel's own) would be exact for frames within the
  texture limit only: a tile cap below the device's (`maxTargetPx`), not the default.
- A larger overlap keeps short paths in the tile at 7× the tiles, each tracing every iteration, and does not help
  the long rays (the default distance, 256 Å).
- What is left: a ray's hit tested against the coarser input, single pixels scattered, no seam; alike by eye. The
  iterations average it: at the default 32 within the bar (0.1%, a line of 4). The Dawn cases trace 32 iterations
  at the bar (a line of 6 allowed); the visual `tiles/illumination` (8 iterations, 4 Å) at most 5 pixels, a line
  of 2, on WebGL2, WebGL1 and WebGPU: at the default bar.

### 6b. The guard band, optional, for every effect

An effect reading past the frame's edge sees nothing there (the edge's depth clamped, a ray counted lit, no glow from
outside), so a whole image's edges differ from the same view inside a larger frame.

Done:

- `ImageParams.guardBand`: `off` (default: the image matches the canvas, no cost), `auto` (the effects' whole reach,
  `tileReach` without a budget, so the same however the frame tiles), `on` with `size` a share of the longer side; at
  most an eighth of it (`ImageTiles.maxGuard`, `ImagePass.guardBand`).
- Overscan: `ImageTiles.grid`'s `band`, rounded up to the requested `align` (not the halved one: whole and tiled the
  same band; bloom's part of it below, `auto`); the edge tiles' outer rects reach past the frame by it, the whole frame
  one tile where it fits with it (`2·max(overlap, band)` in a tile's step). A band past a quarter of the target is cut
  to whole periods of the largest grid within it (no failure; the tiled image then differs at its edges).
  `Camera.Crop`'s `band` tells the passes: the shadows' read bounds and fade at the band's edges, SSAO's clamp the
  larger of the band and the context's. Frame coordinates stay the frame's.
- The context's band only with the option on, and only where an effect reaches past the overscan
  (`guard > band`).
- Bloom's frame levels cover the frame and its band (`FrameContext.band`): sized as the extended frame, an edge tile
  gathering the band's part, the tiles reading them by the extended frame's uv.
- Struct\*: `config.export.image.guardBand` (`off`, `auto`), the pass's `guardBand`; `gridOf` the band (the whole
  reach, capped), one tile only where the frame fits with it, `peakBytes` the band's read-back and levels.

Measured on Dawn (pixels past 8 levels against the middle of a frame 120 px larger a side, 480², 1CBS past every edge;
the band off → on): occlusion 569 → 4 (band 64), shadows at 20 Å 25466 → 5863 (60; what is left reaches past the
cap), outlines 13 → 0, depth of field 103 → 0. Tiled with the band equals whole with it within the bar (occlusion,
shadows past the tile, outlines, depth of field; bloom at its largest reach: silhouette pixels' blobs, a line of 8, on
targets of 512: its band 64, below). The visual `tiles/guard-band/` cases (occlusion, shadows, outlines, depth of
field, bloom) within the bar on WebGL2, WebGL1 and WebGPU.

Done: the image panel's control in Struct\*'s viewer (Guard band, the config's at first; `ImageRequest.guardBand`).

Done: bloom's period in `auto`'s band no coarser than the band rounded up to a power of two (`ImagePass.guardAlign`,
`ImageTiles.grid`'s `bandAlign`), not its whole period (128). Its frame levels cover any band; only the level a tile
gathers needs the band in its period, at most an eighth of the target, within the band's power of two (the band is
bloom's reach past the tile's budget, or an eighth of a frame tiling with it: over 7/8 of the target). Measured on Dawn
(480², bloom emissive at reach 0.13, against the middle of a frame 128 px larger a side, the reference that 128 equals;
pixels off by more than 8 levels): off 27649, rounded down to the period within the cap (32) 2926, the reach unrounded
(60) 3 but tiled ≠ whole (at reach 0.25: 18566 pixels, a line of 141; not in the tiles' period), 64 0 (max 6), 128 0; by
eye 64 and 128 the same, 32 dims the corners. 64 renders 608² against 736². Tiled equals whole at reaches 0.25, 0.13,
0.02 on targets of 512, 384 and 256 (at 384 and 256 the band was cut to 64 in the tiles, 128 whole: now 64 in both). The
Dawn case at its largest reach: 12 pixels, a line of 5 → 46, a line of 8 (a second silhouette pixel flipping under the
tile's projection, its glow a blob, where the tiles' rects moved with the band; its bar 6 → 8).

### 7. Removals

- `ImagePass.untileable`/`untileableEffects`, Struct\*'s `struct.export.untileable` and `struct.export.effects-off`,
  `config.export.tile.untileable`; the multi-scale occlusion stop-gap in Struct\*'s export plan. Public API: in
  `breaking-v6-changes.md`. Spec (Struct\* Tiles, graphics passes), docs (image export), changelog entry.

Done:

- `ImagePass.untileable` and `untileableEffects` removed (v6-only API); `getPixels` cuts the reach of an effect that
  reads no context at what a tile can overlap, the caller's to turn off.
- Struct\*: `config.export.tile.untileable`, the `struct.export.untileable` refusal and `untileableOf` removed; what
  reaches past a tile's overlap and reads no context at that zoom (`gridOf`'s `off`: depth of field at its widest on a
  small target) is still turned off for the render with one warning (`struct.export.effects-off`). The multi-scale
  occlusion stop-gap went with step 5.
- v5's screenshot `targetIterationTimeMs` retired (`ViewportScreenshotHelper`, Struct\*'s request and image panel): an
  image traces at the quality its iteration sets. In `breaking-v6-changes.md` (Screenshot iteration time).

## Decisions

- Reduced scales: powers of two, always, rounded down (step 3).
- The whole render is the one-tile case: SSAO's coarse levels through the same pyramid (step 5).
- Overlap budget: an eighth of the target, raised to what the tiles overlap anyway; levels at or below the context's
  scale read the context (step 5). What reads no context, and bloom's gathering (a render of every tile), keep three
  eighths.
- Occlusion's near zone (32 SSAO texels, the full depth) stays in the tile, raising the overlap past the eighth on
  small targets (240² on 128: 64 tiles, within the bar); at an export's targets (2048 and up, an eighth 256) it fits.
  Accepted: a smaller zone would change occlusion's look on the canvas too (step 5).
- The interactive canvas gets no guard band (step 6b): a larger drawing buffer every frame, the viewport its middle,
  for edges an image can render past on request.
- Tolerance: at most 1 level for 99.9% of the pixels, a few at silhouettes, the same for the context's effects; the
  multi-resolution tradeoffs also judged by eye (step 1).
