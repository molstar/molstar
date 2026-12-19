# Plan: SSAO upsampling and multi-scale levels

## Status

- **Current**: done but for review (steps 1-3, 5-7; step 4 measured and dropped). Three problems: multi-scale SSAO lost
  all occlusion once the camera was further away than the largest level allowed, its levels switched on and off abruptly
  (in time while zooming, and in space across a depth gradient), and the depth-aware upsampling's range weight is
  absolute and very peaked. Whether a joint bilateral upsampling
  ([Kopf et al. 2007](https://johanneskopf.de/publications/jbu/)) helps without costing more is answered below.
  - **Measured on the ladder** (`occlusion/multi-scale-ladder`, nine cells of one cluster at 24 to 6144 from the camera,
    scaled with the distance; mean occlusion per cell against the image without occlusion): before, the far cell 1.0 %
    and 0.3 % a quarter octave further (the others 3-10 %), now 7.8 / 8.9 %; between quarter-octave zoom steps pixels
    whose occlusion changes by more than 10 %: 446 / 90 / 143 before, 18 / 24 / 10 now.
  - **The blur had to follow** (not planned): the lattice brought occlusion back far away, but grainy: the blur's taps
    beyond the nearest stopped at 0.8 Å (`BlurMaxDistance`, against over-blurring single-scale detail at larger view
    distances) and its depth bias was a fixed 0.5 Å, both narrower than a pixel there. With multi-scale the taps reach
    10 CSS pixels (`BlurMaxCssPixels`, at least 2 texels; reaching the kernel's 7 texels instead doubled the blur's
    extent on screen at half resolution: 100 instead of 17 pixels off the full-resolution image by more than 16) and the
    bias is at least twice the tap's distance in view space (slopes to about 63°); single scale unchanged.
  - **Step 4 dropped**: the relative range kernel with the nearest-depth fallback measured the same as the old weight
    against full resolution (`multi-scale`: 23 / 364 / 1596 pixels off by more than 16 / 8 / 4, the old 18 / 335 / 1658,
    RMS 1.37 both; the ladder 223 pixels apart by more than 4, none visible). `1 / (0.001 + |Δz|)` is relative in effect
    (only its ratios count) and the occlusion is blurred before it is upsampled; the camera it needed in the occlusion
    effect and a uniform in three programs were not worth it.
  - **Step 5 kept**: against full-depth sampling, pixels off by more than 8 / RMS: the screen fractions 284 / 1.68
    (ladder, 384 px), 0 / 0.47 (1536 px); 16 / 32 texels 163 / 1.30, 3 / 0.94; 32 / 64 texels 4 / 0.86, 3 / 0.55, and
    the rings where the copy changed (faint arcs in the ladder's cells) gone.
  - **Thresholds by pixel size** (after review, option 8): the near threshold derived, the far one `reach` viewport
    heights. On the ladder (spacing 3): the near threshold at 6 / 10 / 16 CSS pixels (3 / 5 / 8 texels at pixel ratio
    one): 120 / 87 / 44 pixels jumping by more than 10 % over seven zoom steps; with `reach` the cells' occlusion at
    pixel ratio 2 (384 CSS px, 768 px) within 0.3 points of ratio 1's, at 1440 px within 0.5 of 384 px's. `reach` 1
    lowers the far cells' occlusion from 7-11 % to 5-7 %. Spacing 2 is smoother (31 against 52 jumping pixels, the cells
    8.7-11.1 % against 6.3-11.0 %) but costs 0.29 ms against 0.16 at 2560x1440 (a fourth level in the window of a tall
    viewport): spacing stays 3.
  - **After the branch review**: the window at least `spacing + 2` octaves wide (with `4 * near` alone small frames and
    small `reach`es had zoom ranges without a level at full weight, or without any), the frame's height rather than a
    crop's, frames above 4000 CSS pixels with that one's far end (the level count allows no more), `spacing` at least 1
    (its param's bound); the blur's taps by `BlurMaxCssPixels` (10) again, not the near threshold (at least 8 texels,
    the whole default kernel); props missing or not finite (a state from before the lattice, a partial `setProps`, a
    snapshot's precompile) their defaults, not a NaN level count.
  - **Cost** (step 6; `render/assembly-60-spacefill-ssao-multiscale`, 2560x1440, RTX 4070 Ti, three runs of 41): WebGPU
    the SSAO pass 0.16 ms as before (0.18 with the thresholds of 10 and 1500 CSS pixels), the blur 0.03 → 0.04-0.05 ms;
    WebGL2 the SSAO pass 0.17-0.18 → 0.18-0.19 ms, the blur 0.03 → 0.06 ms; single scale unchanged. WebGL2's GPU timings
    hold for the passes; the timer of the whole SSAO group swings 0.3-2.2 ms between runs (ANGLE), as does a page's
    first case.

## Where things stand

- **Upsampling** (below the full resolution, the default 0.5): the composite (postprocessing, illumination compose) and
  the marking overlay call `getSsaoUpsampled` (`common.glsl.ts`, `packing.wgsl.ts`). It reads the **four nearest
  texels** of the SSAO target and weights each by `bilinear / (0.001 + |texelViewZ - viewZ|)`, the texel's linear depth
  taken from its BA channels (16-bit, steps of `(f - n) / 65280`). So this is already a joint bilateral upsampling with
  a 2x2 support: the spatial term is bilinear, the range term compares the guide (the full-resolution depth) at the
  pixel with the depth at the low-resolution texel, as in JBU. What differs from the paper:
  - **The range kernel** `1 / (0.001 + |Δz|)` is in Å and absolute: a texel 0.01 Å off weighs ten times one 0.1 Å off,
    although both are on the same surface. On sloped surfaces the closest depth wins over the bilinear weights, the
    result tends to the nearest-depth texel (2x2 steps at half resolution). It ignores `camera.scale` and the pixel
    footprint, so it rejects differently near and far.
  - **No fallback**: the weights never reach 0, so a pixel none of the four texels matches (a thin feature, a pixel on a
    surface the low-resolution grid missed) still takes the normalized mix, the bleeding the weight is meant to avoid.
  - **The support** is 2x2, not the paper's 5x5 Gaussian.
- **Multi-scale levels** (`ssao.frag`, `ssao.wgsl`): radii `2^radius * camera.scale` (default 4, 32, 256, 2048 Å). Per
  pixel `pixelSize` is the view size of one pixel at its depth; a level runs only if its radius in pixels
  `R / pixelSize` lies within `[nearThreshold, farThreshold]` (default 10 to 1500), the result is the **max** of the
  running levels. Both thresholds are hard `continue`s (the `TODO: smooth transition` in both shaders):
  - **Far away**: once `pixelSize > 2048 / 10` Å, no level runs and the occlusion is 1 everywhere (only the normals are
    computed). With the defaults at 2560x1440 (the SSAO at 1280x720) and a 45° field of view, from about 1.8e5 Å of
    camera distance; earlier on smaller canvases.
  - **Abrupt changes**: a level drops out the frame its pixel radius crosses a threshold; with `max` the occlusion jumps
    by that level's contribution. As `pixelSize` grows with the depth, the same jump is a seam across the image on
    surfaces receding from the camera.
  - **The thresholds count SSAO pixels** (`getPixelSize` uses `uTexSize`, the SSAO target's size): the level band moves
    by an octave with `resolutionScale` (the default 0.5 already moved it) and the drawing buffer size.
- **The depth levels** (`getMappedDepth`): samples further than 0.05 / 0.1 of the screen (in texture coordinates, so
  aspect-dependent) read the half / quarter depth copies. Also a hard switch, per sample; not visible as seams so far.

## Options

### Upsampling

1. **JBU's range kernel, same taps**: a range weight relative to the pixel footprint, `1 / (1 + (Δz / σ)²)` (or a
   Gaussian) with `σ = k * footprint(viewZ)` (`|viewZ| * 2 tan(fov / 2) / height` in perspective, constant in
   orthographic; one uniform), at least the 16-bit depth step. On a surface all four texels weigh about the same and the
   result is bilinear; across an edge the far texels drop out. Costs nothing (same four reads, a few ALU).
2. **Nearest-depth fallback**: if the largest range weight is below a threshold (no texel on the pixel's surface), take
   the texel with the closest depth instead of the normalized mix. Needed with option 1, whose weights do reach about 0.
3. **The paper's wider support** (3x3 or 5x5 low-resolution texels, Gaussian spatial weights): 9 or 25 reads per
   full-resolution pixel instead of 4, in up to three places per frame (postprocessing, compose, marking). The occlusion
   is already blurred at the low resolution (15 depth-aware taps, two passes), so the extra spatial smoothing is
   redundant; the gain is more candidates for pixels at edges. 5x5 is a regression for little; 3x3 only if 1 and 2 leave
   halos, measured.

**Recommendation**: 1 and 2 (the part of JBU that improves the result, at no cost); 3 not unless the images ask for it.

### Multi-scale: continuous and unbounded

4. **A lattice of radii sliding with the pixel size** (chosen): the levels are not a list but every radius
   `R_k = R_0 * 2^(k * s)` for integer `k` (unbounded both ways; `R_0` the anchor, `s` the spacing in octaves, default
   2^2 Å and 3: the lattice holds today's 4, 32, 256, 2048 Å). Per pixel only the radii whose size on screen
   `r_k = R_k / pixelSize` (CSS pixels, option 7) lies in `[near, far]` (option 8) run: the first is
   `k_0 = ceil((log2(near * pixelSize / R_0)) / s)`, then a fixed count `dLevels = floor(log2(far / near) / s) + 1` for
   the widest window (4 with the defaults), a constant loop bound (WebGL1). Each level fades in and out over one octave
   at the ends of the window, `w = smoothstep(near, 2 near, r) * (1 - smoothstep(far / 2, far, r))`, and
   `occlusion = max(occlusion, w * levelOcclusion)`.
   - **Continuous**: the window slides with `log2(pixelSize)`; a level enters at weight 0 and leaves at weight 0, in
     time (zoom) and in space (receding surfaces).
   - **Unbounded**: far away larger lattice radii enter (16384 Å, ...) as the smaller leave, near the camera smaller
     ones; occlusion never vanishes, and its size on screen stays within the window at any distance.
   - **Anchored in the world**: a level keeps its radius in Å while it is in the window, so occlusion does not swim with
     the zoom (it would with radii in pixels); only the weights change.
   - **Cost**: at most `dLevels` levels a pixel, as today's maximum within the band (3 of 4 with the defaults); far away
     no longer free (it computed nothing). Two `log2` and a few ALU per pixel.
   - **Params** (a v6 break of `SsaoParams.multiScale.on`, recorded in `breaking-v6-changes.md`): `levels` (the list of
     radius and bias) becomes `baseRadius` (`R_0` as 2^x), `spacing` (`s`, octaves) and one `bias`; `nearThreshold` and
     `farThreshold` become `reach` (option 8). The per-level bias goes (the defaults are all 1; a bias by `k` if needed
     later). The MVS and Prism params that mirror the list follow.
5. **Fades and a growing largest level on the fixed list** (the minimal fix): the fades of option 4 on the four levels,
   the largest level's radius `max(R, pixelSize * nearThreshold)` so it never drops out (the smallest's
   `min(R, pixelSize * farThreshold)`). Continuous and keeps the params, but beyond the largest level the occlusion is
   in pixels and swims with the zoom. The fallback if the param break is not wanted.
6. **A weighted sum instead of max**: changes the look of every multi-scale image; not needed for continuity.

**Decision**: 4.

### Units of the thresholds

7. **Pixel size in CSS pixels** (decided): `getPixelSize` from the full drawing buffer size times the pixel ratio, not
   the SSAO target's; the level choice no longer depends on `resolutionScale`, the canvas resolution or the pixel ratio.
   The default multi-scale image changes (back to how it looked at `resolutionScale` 1 and pixel ratio 1); the visual
   images are updated.
8. **The window by pixel size, one param** (decided after review): `near = max(16 CSS px, 8 SSAO texels)`, not a param:
   half of the kernel's samples lie within a third of its radius (`getSamples`), and they measure occlusion only at
   least ~2.5 texels out, beyond the pixel's own upsampling footprint and rotation tile; 16 CSS pixels are those 8
   texels at the default resolution scale and pixel ratio 1 (the same look at ratio 2), the texels bound a lower
   resolution scale. `far = reach * viewport height` (`reach` default and max 3): samples off screen clamp to its edge,
   and a level at full weight (up to `far / 2`) keeps half of its samples on screen up to 1.5 viewport heights; a fixed
   number of CSS pixels was a different reach on every viewport. The level count is for a viewport up to 4000 CSS
   pixels, so a resize does not recompile. New name, so the old states' `nearThreshold` / `farThreshold` (pixels) are
   dropped, not read as viewport heights.

## Steps

1. **Reference images**: visual cases for the problems, saved before the changes: `occlusion/multi-scale-far` (the
   camera beyond the largest level: today no occlusion), `occlusion/multi-scale-zoom` (a few camera distances around a
   threshold: the jump) and a receding surface (the seam); upsampling on `multi-scale-half-resolution` and
   `renderer/marking/dim-occlusion-half-resolution` against their full-resolution images (pixels off by more than 16 /
   8, as in [ssao-performance.md](ssao-performance.md)).
2. **CSS pixels** (option 7, GLSL and WGSL): the pixel size from the drawing buffer and the pixel ratio (one uniform);
   images updated.
3. **The lattice** (option 4, GLSL and WGSL): `k_0` from the pixel size, the fixed loop, the fades, `uBaseRadius`,
   `uSpacing`, `uBias` (scaled by `camera.scale` as now); the `TODO` and the level arrays go; the params, their MVS and
   Prism mirrors, the visual cases' `multiScale` (`tests/src/visual/cases/postprocessing.ts`). The check for the jumps:
   a zoom sweep's largest change between neighbouring frames, before and after.
4. **Upsampling** (options 1 and 2, GLSL and WGSL, `getSsaoUpsampled` and its texel helper): the footprint uniform on
   the three readers (`OcclusionUpsampleValues`), `k` and the fallback threshold picked by eye at the default level and
   against full resolution.
5. **Depth-level picking, tested**: `getMappedDepth` by the sample's level instead of a screen fraction (the level's
   pixel radius, known per level with the lattice: full depth below a radius of about 16 SSAO pixels, the half copy up
   to 32, the quarter beyond, as SAO picks a mip by the offset). Kept if it measures better: against full-depth sampling
   (every sample from the full-resolution depth) on the step 1 cases, RMS and pixels off by more than 8, and by eye for
   rings at the switch radii, both pickings; at no more cost (step 6).
6. **Measure**: `render/assembly-60-spacefill-ssao` and `render/assembly-60-spacefill-ssao-multiscale` with
   `--gpu-timing`, both backends: the SSAO pass and the composite unchanged within noise.
7. **Docs and changelog**: an entry file in `.changelogs/unreleased/` (multi-scale SSAO continuous at any distance, its params
   as a lattice, thresholds in CSS pixels; sharper upsampling), `breaking-v6-changes.md`, the params' descriptions, the
   index.

## Decisions

- **Old `levels` lists are not mapped**: the defaults are assumed never changed, so a saved `levels` list is dropped and
  the lattice's defaults (which hold the old default radii) apply; no migration code.
