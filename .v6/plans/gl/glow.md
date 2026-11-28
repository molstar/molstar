# Plan: Glow (wide bloom and emitted light on the scene)

## Status

Done: steps 1 to 7 and 9 (bloom: the dual-filter chain, levels by size, the Karis first level, the soft knee, half-float
targets; the glow light; tone mapping; the glow light's cost: half resolution, one emissive render with bloom; the glow
light on transparent objects; fixes from use: brightness by an atom, cells read whole, WebGL2 half-float filtering, lights at their emitters'
position, a light per cell faded by its distance; no light on the near plane's caps; shadows open). Two
parts: bloom that reaches as far as the image asks (part 1) and emitted light tinting the geometry near emissive objects
(part 2). Reference: chimenodes (MIT, ChimeraX, GLSL 3.3), its "glow" (a dual-Kawase bloom) and
"glowlight" (screen-space point lights from glowing atoms); the "neon" and "cinematic" looks rely on both, with AgX tone
mapping after.

## Today

- **Bloom** (`passes/bloom.ts`, a compose producer, `BloomParams`): three.js's UnrealBloom. The source is the emissive
  render (`emissiveTarget`, `mode: 'emissive'`, the default) or a luminosity threshold of the scene (`'luminosity'`,
  threshold 0 to 1); five levels (`MipCount`), each a separable Gaussian (kernels 3 to 11 texels) at half the previous
  size; the composite weights the levels (`bloomFactors` 1 to 0.2), `radius` only mixing those weights with their
  mirror (toward the coarse levels), tinted per level, added in the compose program. Every target rgba8.
- **Reach**: the coarsest level is 1/32 of the image whatever its size, its kernel 11 texels: some 350 px at full
  resolution, weighted 0.2 at `radius` 0. A halo as wide as the reference's (a quarter of the image around a ligand)
  needs the coarse levels at full weight and more of them on a large image; in rgba8 a faint wide halo bands, and the
  threshold can't exceed 1 (no headroom above white).
- **Light on the scene**: none. Emissive objects glow (bloom, screen space) but light nothing around them; under
  illumination the tracing does (emissive materials light the scene), not in the default render.

## Design

### 1. Bloom with a reach by the image's size

- **Levels by size, dual-Kawase**: the chain halves until a level is about 4 texels high (`log2(height / 4)`, at most 7:
  a 1080p image gets 7, a 256 px one 6), the levels drawn used per `radius`: `x = sqrt(radius) * (top - 1) + 1`, the
  levels `floor(x)`, the tap spread `0.75 + 0.75 * fract(x)` texels (the radius continuous between level counts, the
  sqrt giving the small radii more range). Down: 5 taps (the center 4x, the diagonals); up: an 8-tap tent (axes 1x,
  diagonals 2x) accumulated level to level. Fewer passes than the Gaussians (one a level each way, not two), no
  per-level kernel; the tint per level goes (one tint, or none: open).
- **The first downsample Karis-weighted** (`1 / (1 + luma)` per tap): a single bright texel does not flicker as the
  camera moves.
- **Threshold with a soft knee** (`luminosity` mode): `w = clamp(l - t + k, 0, 2k)^2 / 4k`, the colour scaled by
  `max(l - t, w) / l`; threshold and knee params, the threshold above 1 where the chain is float.
- **Float targets** where the context renders to half-float (`floatRenderTarget`/half): no banding of wide faint halos,
  emissive strengths above 1; rgba8 elsewhere as today.
- **Params**: `strength` (0 to 5), `radius` (0 to 1, the mapping above; its meaning changes: v6 unreleased), `threshold`,
  `knee`, `mode`, `transparency` as today. The compose program adds it as today (display-referred; a tone mapping
  after, when there is one, step 22's grading or a `tone` effect).
- Why rewrite, not extend: more Gaussian levels cost two passes and a kernel each, and the fixed count ignores the image
  size; the dual-Kawase chain is the standard (Call of Duty, Blender's EEVEE Next, three.js's later ports), cheaper at
  the same reach.

### 2. Emitted light on the scene ("glow light")

- **What**: geometry near an emissive object takes its light, falling off with 3D distance: a ligand's glow on the
  pocket's surface and the helices around it. Additive, scaled by the receiver's albedo (`0.2 + 0.8 * luma`), not
  shadowed (as the reference: a bounded tint, not lighting).
- **Screen space from the emissive render**, not a list of lights: the reference clusters glowing atoms into at most 32
  point lights on the CPU; Mol*'s emissive is a theme layer on any object (per group), drawn into `emissiveTarget`
  for bloom already. So: the emissive colour and its view-space position (from its depth) reduced to a low resolution
  (1/8 or 1/16: a weighted average position and the summed emission per cell); each pixel gathers a fixed grid of those
  cells within the projected radius, each a point light at its position: `q = d / R`, `falloff = 1 / (1 + q^2)^2`,
  cut off between `2R` and `3R`, a normal factor from the depth (`mix(0.7, 1, 0.5 + 0.5 * n.l)`). `R` in scene units
  (Å, default 6), its screen size from the camera.
- **Where**: a compose producer beside bloom (it reads the emissive render and the opaque depth, both bloom's and the
  draw pass's, and adds in the compose program), built in and off by default; listed with the defaults. Not under
  illumination (the trace lights emissive surfaces itself).
- **Cost**: the reduction is one pass at low resolution; the gather a fixed number of taps (e.g. 7x7) per pixel at full
  or half resolution, upsampled depth-aware as SSAO's. Measured against SSAO's.

### 3. Tone mapping (beside, not in this plan)

The reference's looks end in AgX: a `tone` effect (the `color` group, class `tone`, before grading) in the screen-effects
extension (step 22's pattern): AgX, ACES, filmic, exposure. Display-referred input (the chain is), so a fit, not a true
HDR mapping, until a linear chain (modular-passes.md, Decisions open). As built (step 4): white kept white (the curve
divided by itself at the scaled white: a white background unchanged) and the exposure relative to each operator's
keeping middle grey, so 0 is the image's brightness with the operator's contrast and colour; no filmic (below).

## Steps

1. Bloom: the dual-Kawase chain, the levels by size and `radius`'s mapping, the Karis first level, the soft knee; rgba8
   first (the same targets), images compared before and after (`postprocessing/bloom*`, the emissive cases) by eye.
   Done: the up chain a running average of the levels (8-bit targets clamp a sum at 1), the last pass to the full size
   by the strength and 0.6 a level (five levels as bright as the old chain's weights, the near glow kept as the reach
   grows); `radius` default 0.5 (0: one level, a tight glow); the per-level tints and factors gone. Found on the way:
   the luminosity pass read at the placeholder texture's size until a resize, so a canvas never resized (headless, the
   visual harness) drew no bloom; fixed, and `webgpu-bloom` checks the glow on such a canvas. A visual case on black
   (`bloom/emissive-wide`, radius 1).
2. Bloom: half-float targets where supported, the threshold above 1; the emissive strengths' range. Done: the
   luminosity, level and composite targets half-float where the context renders into and filters it
   (`halfFloatRenderTarget`, `halfFloatTextureLinear`: `getBloomTargetType`), 8-bit elsewhere (the visual `webgl2`
   profile, minimum capabilities); a wide halo on black no longer bands (in rgba8 it breaks into blotches, the hue
   shifting). Not done, no use yet: a threshold above 1 and emissive above 1, as the colour and emissive inputs are
   8-bit and display-referred; with a linear chain (modular-passes.md, Decisions open).
3. Glow light: the reduction and the gather (both backends), the producer and its params, off by default; a visual
   case (an emissive ligand in a surface), stereo bounds, the cost measured. Done but the cost: `GlowLightPass` and
   `GlowLightProducer` (built in, listed with the defaults, `glowLight` off, `intensity` and `radius`), the compose
   program adding `tGlowLight`. Unlike the design: the cells' size per frame, not a fixed 1/8 (a fixed grid of cells
   skips most of them where the radius covers many: blocks, missed emitters), the smallest at least as large as the
   radius on screen at the camera's target (8 to 512 pixels, `getGlowLightCellLevel`), 8x8 reads a cell; the cells
   premultiplied (the luma times the distance in alpha) and read filtered, 7x7 a cell apart relative to the pixel:
   smooth as it moves; by the cell's area in the scene over the radius's disk (later an atom's disk: step 7). The cell target sized to the cells of
   the frame, the reduction over all of it (a corner of a larger one is at the top on WebGL and the bottom on WebGPU:
   the viewport's origin top-left); the opaque emitters only; the emissive variant compiled when it is on
   (`shader-manager`). Receivers by `1 - luma` of their own emission (decided). Tests: unit (the cell size), headless
   WebGPU (`webgpu-glow-light`: the grey atom reddened beside a red emitter, the background as it was), visual
   (`glow-light/emissive`, `glow-light/bloom` on black, `stereo/glow-light`). Open: its cost (step 5) and transparent
   objects (step 6).
4. Tone mapping as an extension effect (with step 22 of modular-passes.md). Done: `ToneMappingEffect` (entry
   `ToneMapping`, in `ScreenEffects`; `color`, class `tone`, before `tint` and `grade`, on the accumulated image), AgX
   (Filament's fit of Blender's), ACES (Hill's fit) and Khronos PBR Neutral, AgX the default; the image decoded from sRGB,
   scaled, mapped, divided by the mapped white, encoded; the alpha kept. The exposure in stops from each operator's grey
   exposure (`ToneMappingGreyExposure`, by bisection over the curves: AgX -2.26, ACES -0.66, Neutral 0.16), default 0.
   Hable's filmic dropped: divided by its white it is about linear below it (no toe), so at its grey exposure it changes
   nothing and above only brightens. Tests: unit (the placement, the grey exposures), headless WebGPU (the white
   background kept, the block about as bright at 0 and brighter a stop up, per operator), visual (`tone-mapping/agx`,
   `aces`, `neutral`, `bloom`: on black with a wide bloom a stop up; the backends equal).
5. Glow light's cost, and its resolution by it. Benchmark cases in `tests/src/benchmark/passes.ts` beside `ssao`
   (2560x1440, `--gpu-timing`, WebGL2 and WebGPU): `glow-light` (`passes/spheres` with part of the structure emissive,
   bloom off), `glow-light-wide` (a radius covering many pixels: the largest cells, the cheapest reduction) and
   `glow-light-bloom` (with bloom, which draws the emitters again). Measured per pass group (`GlowLightPass.render`, the
   emissive render) against `ssao` and `ssao-multi-scale`. Then:
   - The gather at half resolution if at full it costs more than SSAO at its defaults: the gather into a half-size
     target from the half-size depth SSAO builds (or its own, where SSAO is off), upsampled in the compose program
     depth-aware as SSAO's (`getSsaoUpsampled`'s weights by view depth); full resolution kept as an option if the
     edges lose by eye (images at the default settings, `glow-light/*` and a close-up of an emitter against a surface
     behind it, before and after).
   - One emissive render for bloom and the glow light when both are on (today each draws the emitters into a target of
     its own: twice the geometry): bloom's target shared (linear, read at texel centres by the reduction), if the
     measurement shows the second render to matter.
   - Numbers recorded here (per backend, the GPU and the size), the decision taken, the open item closed.
   Tests: the half-resolution path's visual cases on the three profiles (the backends within the tolerance of today's),
   the headless WebGPU test unchanged. Done. Measured (RTX 4070 Ti, 2560x1440, every atom emissive, ms, WebGL2 /
   WebGPU): SSAO 0.29 / 0.33 to 0.38; the glow light at full resolution 0.39 / 0.47 (the gather 0.35 / 0.38, the cells
   0.05 to 0.09), at a 30 Å radius 0.22 / 0.25; the emissive render 0.38 each, so 0.77 with bloom. Taken:
   - The gather at half resolution by default (`halfResolution`, off: the full): 0.11 / 0.12, the glow light 0.16 /
     0.18, half of SSAO's. The gather's uv by its target's size (`uOutSizeInv`), the view distance in alpha (a part of
     the near to the far plane), upsampled in the compose program by the four nearest texels, bilinear and by distance
     (`getGlowLight`, as `getSsaoUpsampled`; at full resolution the one texel), not on the background. Not SSAO's
     half-size depth (the gather reads the full depth at its texels' uv: no dependency on SSAO). By eye the same as
     full at the default and at intensity 5 on black (max 33 levels at edges, mean 0.06); `glow-light/full-resolution`
     keeps the full path covered.
   - One emissive render a compose (`EmissiveRenders` in `ComposeContext`, of the compose producers): drawn by the
     first producer asking, once per kind (the opaque emitters; with the transparent ones, the same where the scene is
     opaque), the producers' own targets gone; with bloom 0.38 (was 0.77). Linear (bloom's), so the reduction's reads
     at the larger cells average 2x2 pixels (the glow light's images within 11 levels). Bloom in luminosity mode binds
     the colour in the emissive slot (unread; WebGPU binds every slot). Tested: `EmissiveRenders` (unit: once per kind
     a compose, opaque scenes one kind, the next compose draws again, resized).
   - WebGPU's timestamp of the cells pass (few fragments right after the emissive render) swings between runs (0.06 to
     2.6 ms, WebGL2 steady at 0.03 to 0.05; the frame's median does not follow): its wait on the earlier work, not its
     cost.
6. Glow light and transparent objects, both ways, under `transparency` (a boolean as bloom's, default on: off is
   today's opaque-only light). Only when the scene has transparency (`opacityAverage < 1`; the compose's
   `blendTransparency`), so opaque scenes cost what they do now.
   - **Transparent emitters**: drawn into an emissive target of their own (`renderEmissiveTransparent` alone: a third
     kind of `EmissiveRenders`), at the transparent front depth (`depthTextureTransparent`, as SSAO's transparent occlusion: an
     emitter behind another transparent surface is placed at that surface, off by the layers' spacing). The reduction
     reads both targets, each with its depth, into the same cells (the cell's light and its emission-weighted distance:
     two lights per pixel at most). Rejected: a single emissive target with a depth written by the transparent pass (its
     colour max-blended, the depth the nearest emitter's: the two disagree; and packed depth has no sampleable depth
     there).
   - **Transparent receivers**: a second gather at the transparent front depth (its normal from that depth's
     neighbours, its own emission from the transparent emissive target), into a target of its own; the compose program
     adds it to the transparent colour before the blend (premultiplied: times its alpha), as the transparent SSAO is
     applied. Every layer behind the front takes the front's light (wboit and dpoit alike), as SSAO does.
   - Its cost measured with step 5's cases (a transparent variant), the second gather at the resolution step 5 chose.
   Tests: headless WebGPU (a transparent emitter reddens a grey atom beside it; an opaque emitter reddens a transparent
   receiver; `transparency` off: both as today), visual cases (`glow-light/transparent`: a transparent emitter and a
   transparent receiver, wboit and dpoit), unit (the producer's activity by `transparency` and the scene's opacity).
   Done: `transparency` (on by default); `isGlowLightTransparent` (on, the scene transparent, its transparency
   blended in the compose: every mode, `blended` too, whose transparent layer the compose also blends). The transparent
   emitters alone the third kind of `EmissiveRenders` (`DrawPass.renderEmissiveTransparentOnly`: cleared, then the
   transparent emissive pass against the opaque depth attached, `opaqueDepth`: the depth texture, or the colour
   target's depth renderbuffer where depth is packed). The reduction reads them at the transparent front depth with
   `dTransparency`; the second gather is the gather with `dTransparentReceiver` (the packed transparent depth, the
   colour unpremultiplied, the transparent emitters as its own emission) into `transparentTarget`, its uniforms shared
   with the first; the compose program adds it to the transparent colour by its alpha before the blend
   (`tGlowLightTransparent`, `dGlowLightTransparent`; `getGlowLight` by texture). Measured (as step 5, an emissive
   cartoon in a transparent molecular surface, wboit, ms, WebGL2 / WebGPU): the glow light 0.27 / 0.31 with
   transparency, 0.13 / 0.13 without (the second gather 0.11 / 0.12). Seen: an opaque emitter behind a transparent
   receiver takes some of its own light where seen through it (its own-emission factor is `1 - luma`, red's 0.21), as
   the opaque emitters do. Tests: unit (`isGlowLightTransparent`), headless WebGPU (`webgpu-glow-light`: the transparent
   emitter and the transparent receiver, each against `transparency` off), visual (`glow-light/transparent-blended`,
   `-wboit`, `-dpoit`: transparent emitters and receivers on black), benchmark (`passes/glow-light-transparent`, `-off`).
7. From use (an emissive ligand in 3sn6, a white cartoon): the light very dim, dimmer with a larger radius, blocky.
   Done:
   - Brightness: the cells' emitting area by an atom's disk (π 1.5² Å²), not the radius's: the radius sets the reach,
     `intensity` the brightness next to an atom-sized emitter at any radius (by the radius's disk a ligand at 30 Å
     added at most 18 levels at intensity 5; now its default, 1 and 6 Å, tints the nearby helices). A large radius
     lights all within it at full strength (white on white receivers at 30 Å and intensity 1): lower the intensity.
   - Coverage: the cells built by halving (`Glow Light Down`: each the average of 2x2 below) from cells of 16 pixels
     read whole (8x8 filtered reads), not by 8x8 reads strided across a cell of up to 512 (a thin ligand's sticks a few
     percent sampled: noisy, flickering); in half-float only (8-bit rounding per level loses faint channels), 8-bit
     cells reduced at their level as before.
   - WebGL2's half-float filtering: core, but detected by `OES_texture_half_float_linear` (WebGL1's, null in WebGL2),
     so `halfFloatTextureLinear` was false on every WebGL2 context: the glow light's cells and bloom's targets (step 2)
     8-bit there; the cells' distance then coarse where the light is faint (cell-sized blocks) and a faint channel lost
     (a magenta ligand's light without green). Fixed in `getTextureHalfFloatLinear` (v6's only readers: bloom and the
     glow light).
   - Steps with zoom (the light 27% brighter where the cells doubled): each cell's light placed at the read (a grid
     relative to the pixel), up to a cell (one to two radii) off its emitters, so more receivers took it as next to
     them the larger the cells. Now each cell also holds its emission-weighted position (the reduction with `dPosition`
     into position targets, halved as the light; half-float cells only), the gather placing the light there
     (`dCellPositions`: `rg / luma`): an orthographic zoom sweep changes smoothly (29.9 to 28.9 where it jumped 30.9 to
     39.1).
   - Straight edges (past 15 Å, and zoomed in on a large emitter): the gather's reads a cell apart relative to the
     pixel, skipped outside the view, so a whole cell's light came or went where the pixel crossed a cell boundary;
     and the 7x7 window cut the light of geometry nearer the camera than its target. Now, with the positions, the
     gather reads the 7x7 cells about the pixel's own, each once at its centre (cells overlapping the view; the last
     ones partly past the image kept), each a light at its emitters' position (the cell's centre with 8-bit cells),
     faded by its distance to the pixel in cells from 2 to 3: continuous everywhere. The cells by the radius on screen
     at two radii in front of the target, up to 2048 pixels (`MaxCellLevel` 8).
   Measured (step 5's case): the glow light 0.22 / 0.27 ms (WebGL2 / WebGPU), the positions 0.05 of it; SSAO 0.29 / 0.45.
   Tests: visual `glow-light/ligand` (1cbs's REA emissive in its white cartoon, the defaults), the WGSL declarations of
   the transparent variants, the halving and the positions.
8. Shadows (the light reaching what the ligand cannot see, e.g. a surface's outer side): open, set aside. Tried: per
   light 16 steps along the line to it through the depth, blocked where the depth is in front of a step by more than
   a tolerance and less than a thickness assumed behind each surface, the emitters blocking nothing. Found: 3 Å of
   thickness let the cartoon's tubes cast their screen shapes on a clip cap behind them (1.5 Å mostly not); the
   emitters had to be skipped (the light at a thick part's emission-weighted depth was blocked by its own front: blocks
   per cell); 16 steps stripe long lines; a height field neither blocks with nor knows what the depth hides; the
   gather about ten times as costly with every cell lit (1.13 / 1.29 ms against 0.11 / 0.12, WebGL2 / WebGPU). Not
   good enough yet to keep.
9. The near plane's caps (a solid interior where the near plane cuts a closed surface, the camera inside it): no
   surface of the scene, so they neither receive the glow light nor emit it (the gather and the reduction skip a view
   distance within 0.1% of the near plane); they were lit as if a surface at the camera, the radius huge on screen
   there (the flat, blocky regions in 3sn6 seen from inside its surface). Clip caps (at a clip object) still receive
   and emit: a cut through the scene. Checked: 3sn6, the near plane 4 Å in front of P0G: the cap unlit, the pocket's
   walls lit.

## Decisions open

- To review in use: the glow light after steps 6, 7 and 9 (artefacts were reported in real scenes, e.g. 3sn6 with an
  emissive P0G, a clipped surface, the camera inside it); look again at clip caps, near-plane caps, large radii and zoom
  before calling it done. Their regression cases (1cbs's REA): `glow-light/clip-cap`, `glow-light/near-cap` (the near
  plane through the ligand: the camera's radius 0.5 Å, as `minNear` is capped by the scene's radius),
  `glow-light/emissive-surface`, `glow-light/wide-zoom`; bloom with transparent objects untested before:
  `bloom/transparent-emissive`, `bloom/transparent-luminosity`.

