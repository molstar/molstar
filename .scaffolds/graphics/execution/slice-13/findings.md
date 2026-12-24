# Findings: slice-13

Figures: differences between frames count 8-bit values (of 255); frame times are WebGPU through the headless plugin, a
spacefill of the repository's example structure at 3072², the best of 4 runs of 40 frames, run to run about ±0.05 ms.
"Before" is the tree before the item.

## Lanes and gates

| Item | Merged | What it found | Proof | Left |
|---|---|---|---|---|
| The near plane's line | `c45c22e4a` | The pass packed a linear depth into two bytes; the near plane's bytes `(0, 255)` were also those of a surface's depth just above 255/256. The blur wrote no occlusion there: a one-texel contour at a fixed fraction of near to far, so wider on a larger scene and independent of every setting past it. Not in 5.x (it packs the window depth). | The same view at two far planes: largest difference 30 before, 6 after. Interiors of clipped atoms taking occlusion: 907 of about 8,700 before, 32 after | none |
| 24 bits of depth | `51d06756b` | The blur and the upsampling compared view z at 16 bits of near to far: the occlusion degraded as the range grew. Now occlusion in 8 bits, view z in 24, the targets as they were (RGBA8, the same memory). The markers and the packing are the chunks' (`packSsaoViewZ`, `isSsaoBackground`, `isSsaoNearClip`); what the plane clips is told by the window depth. | Far plane at 50 Å against 1,000,000 Å, a 128² frame, values over 8: 2,293 before, 20 after (WebGPU); 2,309 and 41 (WebGL). At an ordinary range old and new differ by at most 4 | 20 to 40 values still depend on the far plane at 1,000,000 Å: not traced |
| The blur's exit, fewer reads | `ae1ce7ca2` | The blur's first pass ran its taps on background texels, whose result nothing reads. The normal fetched 13 depths, 9 distinct. A sample's view z needs two rows of the inverse projection. | Frames byte-identical on both backends. Surface filling the frame: about 5% faster; mostly background at full resolution: 2.21 to 1.25 ms | none |
| The sample count as a uniform | cut | A new count compiles a pipeline: 40 to 70 ms once a value. A runtime loop bound costs 2% a frame at 32 samples, 4% at 128 (emulated by a zero uniform added to the bound; WebGL not timed). | the timings | cut by the author |
| A flat surface's self-occlusion | `46563582d` | A sample's depth is read at its texel's center, up to half a texel off the sample; on a sloped surface that depth is nearer by the slope, and the fixed bias (0.025) is less once a pixel is about 1 Å. Now the depth read is taken to the sample along the pixel's tangent plane; for a pyramid level's read the plane at most 45° (steeper, the frame followed where the level's cells lie: a tile's edge). | A nearly flat surface at 4,000 Å, by tilt: 14 to 31 darker before, 0 after, both backends, single and multi-scale. Tiled image against the whole frame: 42 values past tolerance before, 1 after. Cost: 1 to 3% a frame single-scale, 5 to 7% multi-scale (a first version cost up to 12%: the read's texel center found in a second branch and by divisions a sample) | the bias's base (0.025) is in scene units, not scaled by the camera's scale |
| A kernel a multi-sample | `46563582d` | Multi-samples that draw their own occlusion drew it with one kernel: its noise did not average. Each now has its own slice of the vectors, turned. | Mean error against 256 samples, white unlit spacefill, 4 and 16 multi-samples: 2.9 and 2.7 with one kernel, 1.8 and 1.0 with one each | The canvas reuses its occlusion across samples (`reuseOcclusion`) and gains nothing; in a lit, colored view the gain measured 0.34 to 0.10–0.16 and was not seen by the author. The default stays |
| The WebGL test | `62c2bf163` | Every test of the items above drew on WebGPU. | Two tests on the native GL backend, both red on the tree before the work | the two backends' images are not compared with each other |
| The multi-scale kernel's cost | cut | At most 1.5 times the single scale's, and only where the surface fills the frame (2.96 to 3.64 ms); two or three levels run a pixel, not all. Levels at lower resolutions would recover part of 0.7 ms at 9.4 million pixels. | the timings | cut |
| The normal's neighbours | `7f97a8399` | The normal was of a pixel and its neighbours one texel of the pass away: two pixels at half the resolution. With adjacent pixels the side chosen changed with the far plane (35 of 255 in the near plane's test): the choice extrapolates through the pixel two away, also where that is the background or what the plane clips. Such a pixel is not extrapolated from; a side whose neighbour is no surface is the last choice. | Half against full resolution, mean error: 14.4 to 10.6 (WebGPU), 13.0 to 10.1 (WebGL, before the guard). Far plane 50 against 110: largest difference 11 before, 6 after | by eye the gain is small (the author saw the images) |
| The depth levels in reach | `b4ffdb1a1` | The whole pyramid was built every frame; a sample reads a level by its distance on screen, at most the kernel's radius there. The pass builds the levels in reach (`getLevelsInReach`: the radius, the near plane, the projection; all for the multi-scale kernel and where the kernel reaches the camera), and the shader's last level is the last built: a bound too low would read a finer level, never a stale one. | 48 views byte-identical, each drawn after a close-up that fills every level. Whole structure in view: 1.04 to 0.91 ms; zoomed out: 0.96 to 0.79 ms | WebGL not timed |
| The independent review | `39f7efabd` | Two reviewers who read the changes without the work's conclusions: the shaders (correctness, GLSL against WGSL function by function, every reader of the packed texel), the pass and the tests. No correctness bug in the pass; the bound of the levels in reach derived again and checked by brute force; no difference in behaviour between the two shaders; no reader on the old layout. Found and verified: the near plane's threshold (1 − 1e-6) missed the interiors of thin cylinders (drawn 2e-7 / radius off the plane: a stick under 0.2 Å) and of spheres under 0.1 Å, now 1 − 1e-5; a scene that fails in a test's setup left its plugin undisposed, the next test then without a device; the bound's test met its worst case in 2 of 12 configurations, now a corner pixel at the near plane in each, and the bound within a level of it; a doc comment left above the wrong member; thresholds without their measured value beside them. | Cut ball and stick, interior pixels taking occlusion: 8 of 126 before, 1 after. Both suites green after | see Open items |

## Open items

- **polish**: the far plane's residual at 1,000,000 Å (40 values of a 128² frame over 8), not traced. Left by the
  author. Done when: traced, or the test's bound (200) lowered with its cause.
- **polish**: the kernel's tangent is built from a dither direction in the screen plane; a normal exactly parallel to
  it divides by zero. Not seen in a render. Left by the author.
- **polish**: the two backends' shaders are alike by hand; no test compares their images.
- **polish** (the review): the near plane's test file draws 13 frames and 4 images in the quick lane, about a second
  on a device; the rule for WebGPU tests makes a test of several images medium with a quick representative. See the
  questions.
- **polish** (the review): the cap of a mesh's solid interior is drawn 1e-4 of the near plane's distance behind it, past
  the threshold: it takes occlusion, as before the work (the old marker did not reach it either). Done when: the caps
  write a depth the threshold tells, or the pass is told them another way.
- **polish** (the review): a sample clamped to the view is read far from where it is; the tangent plane is then
  extrapolated over that distance (a slope up to 8). Exact on a flat surface, a guess otherwise, as the clamp is.
- **polish** (the review): the occlusion is rounded to 8 bits three times (the pass, the blur's two): up to 1.5 of 255
  before it is composed. The price of the depth's 24 bits.
- **polish** (the review): the kernel vectors' table grows by the order sample counts are first asked in, shared by the
  files of a test worker: a noise figure differs slightly between a file run alone and in the lane. The two tests of a
  noise figure have margins of 1.2 against 1.8 and 10.6 against 12.5.
- **polish** (the review): a kernel of a multi-sample allocates its sample array each time; the first one generates the
  whole table of 256 vectors once.

## Decided by the author

- The sample count stays a pipeline constant ("Ok so no to 2").
- `reuseOcclusion` stays on for the canvas (the author: "I have a hard time seeing any difference toggling
  reuseOcclusion in the viewer").
- No resolution that follows the view ("not worth the complexity").
- No guard band on the canvas ("guard band is too expensive for realtime"); samples past the viewport stay clamped to
  the border texel ("keep it clamped").

## Questions for the next gate

0. (Not answered at the gate: carried to the package's TODO.) The near plane's test file: its three tests share one scene drawn once, in the quick lane. Recommended: leave it,
   since splitting it draws the scene on a second device for the medium tests and the file costs about a second; or
   tag all three medium and let the samples file's flat surface be the quick representative. Goes to: the last gate.
1. (Answered: the author, "write the spec section in effects.md and finalize"; `_spec/effects.md`, section 3.) The rules the code now follows (the packed texel's layout and markers, the tangent plane, the levels in reach, a
   kernel a multi-sample) are in comments and tests only. Recommended: a section of `packages/graphics/_spec/effects.md`
   at Finalize, since a later change of either shader has nothing else to follow. Goes to: Finalize.
