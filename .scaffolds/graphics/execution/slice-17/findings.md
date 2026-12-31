# Findings: slice-17

Figures: root mean square differences in 0–255 levels over the pixels on objects, unless a row says otherwise; how they
were read is in [plan.md](plan.md), Measurements. "Before" is the tree before the item.

## Lanes and gates

| Item | Commit | What it found | Proof | Left |
|---|---|---|---|---|
| The review | none | Four defects, the next four rows, all in 5.14.0 too (by reading); the ideas under "Tried and cut" | each reproduced, and its fix tried, as a patch | none |
| Surfaces occluding themselves | `4dffbb5f8` | A ray's first step is a tenth of a pixel: it read its own pixel's depth, and on a slope a depth nearer than the ray. Within four pixels of the start the depth is now taken to the ray along the tangent plane. A ray past near or far, or on the background, is a miss; it had hit a surface that is not there. | The light at a lone sphere's rim, as a share of what it should be: 0.65–0.7 before, 1.00 after, both backends. The trace at 1920 × 1080 on WebGPU: about 30% faster (cartoon), 5–7% (spacefill, surface) | light of later bounces slightly too dark: put right in `slice-18` (`069341bf4`) |
| Reflected light's color | `4dffbb5f8` | It had the color of the surface hit twice, and never that of the surface it falls on. | Pixels of a ligand brighter than with nothing around: 40% before, none after | emission: open items |
| The average | `4dffbb5f8` | Iterations of 1 to 16 rays weighed alike; under multi-sampling each iteration's image, denoised, went into the average, not each jitter sample's. | A still spacefill 2.2 to 1.4, a screenshot as cartoon 3.1 to 0.4 (both through the denoise of then, as their reference: the averaging's part alone). That screenshot, 1920 × 1080 with 1,024 iterations: 2.4 to 0.7 s | bloom and outlines: open items |
| A pause | `4dffbb5f8` | Quality follows the frame times, and a wait counted as one. | Rays a pixel after a wait of a second: 105 before, 448 after | a wait that nobody announces: the last row |
| Spread rays | `b0aac9566` | Directions from the R2 sequence over iterations and jitter samples, interleaved gradient noise between pixels; the first bounce alone, the second gained nothing. The pass works the offset out in doubles: a shader's floats leave 16 directions at the highest settings. | At rest, not denoised: spacefill 3.9 to 2.2, surface 4.7 to 3.2, cartoon 2.0 to 1.7. The trace at most 1% slower turning, 2–3% at rest (WebGPU) | WebGL not timed |
| The denoise | `7ede4afd4` | The one before filtered the image's colors: it blurred contours and creases, and at rest left the image worse than none did. Now the light alone, along surfaces, four passes of 3 × 3 taps, less the more rays there are; render passes on every backend, the compute kernel gone. Weighing by normals gained 1%: left out. | Six scenes, no denoise / before / after: turning 33.7 / 10.8 / 5.8; at rest 2.3 / 3.1 / 1.2; exported (four) 1.1 / 3.1 / 1.0. At 1920 × 1080: 0.76 to 0.19 ms (WebGPU), 1.55 to 0.19 ms (WebGL) | 8 bytes a pixel more on WebGPU, 16 on WebGL; no integrated GPU measured; fine creases smoothed while turning |
| Illumination in part of a canvas | `342a80ffd` | The trace took a pixel's place in the target for its place in the view: rays marched through a stretched scene. `getTargetProjection` gives the projection of the whole target. The orchestrator's own mistake in `7ede4afd4` too: the denoise had the viewport's y from the wrong end, and its test's view sat in the middle, where that does not show. | The left half of a canvas: spacefill 12.4 to 0.1, cartoon 3.6 to 0.0. At a canvas's top or bottom, turning: about 10 to 5. Whole canvases unchanged on WebGPU, WebGL2 and WebGL1 | elsewhere on the canvas up to 0.8: another noise pattern |
| Occlusion and outlines there | `9dc74f375` | The same mistake in both, and so in stereo, whose eyes share a canvas. | Half a canvas, spacefill: occlusion 4.5 to 0, outlines 16.8 to 0. Stereo with both: the left eye 10.1 to 0, the right 10.6 to one pixel. 36 images of whole canvases and tiles byte-identical (WebGPU); 0.503 ms a frame before and after | occlusion elsewhere on the canvas about 2: its noise goes by the target's pixels |
| The other effects there | none | Shadows, depth of field, bloom, antialiasing, sharpening and the gradient background were right; glow light not at odd offsets, as the review found. | the same comparison | glow light and bloom at odd offsets: open items |
| The line where atoms meet | `8c06c7180` | Found by the author, after the slice's record: the first of these fixes had left a dark line at every contact of two atoms, by the plane of the surface a ray leaves, laid over the other atom's depths. | `slice-18`'s [findings.md](../slice-18/findings.md) | none |
| What this scaffold asks | `bd0a542ad` | The pause's fix had taken `canvas3d.ts` two lines past its size: taken back. The tests' bounds have their figures beside them, read with one part taken out at a time, which found a test that had stopped testing: the denoise had moved the surface's color into the compose, and the test of reflected light multiplied by it itself. It reads the composed image now, and tells the reflecting surface's color once from twice. | without the surface's color in the compose a black atom is 54 (WebGPU) and 38 (WebGL) of 255 brighter, now a failure; each test fails without what it is for, on both backends | the noise test's second bound tells nothing on WebGL (random rays 0.71, the bound 0.8); its first does |
| The review, of the passes around the trace | none | Three failures, the next three rows, and four of polish: the open items marked with it. | each run again by the orchestrator | none |
| An image climbed the canvas's ladder of quality | `ade0dc811` | One step an iteration: of the 32 that a headless image has by default 23 traced one ray, 68 rays a pixel in place of 512. The ladder is older, 110 rays in 5.14.0; `slice-18`'s march had made it longer. With `targetFps` 0, as an image is drawn now, every iteration has the upper end of each setting. | 480 × 360, 32 iterations, denoised: spacefill 1.39 to 0.71, cartoon 0.86 to 0.36 | it takes longer: a headless image of 1920 × 1080 by default 0.1 to 0.6 s (spacefill, WebGPU) |
| A param changed its meaning and kept its name | `ade0dc811` | `denoiseThreshold`, against section 1 of the spec: a session saved with the old default kept it and stayed blurred however long it traced. It is `denoiseTolerance` now, the old key dropped. | after 256 iterations with such a session: spacefill 1.94, now 0.84, cartoon 1.61, now 0.66 | none |
| A wait that nobody announces | `ade0dc811` | A hidden tab or a second's work on the main thread counted as a slow frame. Slow is a frame that follows a slow one now. | In Chrome, on WebGPU and WebGL2, the page busy or hidden for a second: steps, refinements and rays fell from 32, 4 and 16 to about 22, 1 and 1 before, none of them now | from a view far too heavy the quality falls 0.1 s later (WebGPU), 0.4 to 1.3 s (WebGL2) |
| Struct\*'s image export, found on the way | `0e3e4e372` | Its form's option, extra iterations, multiplies the iterations by the canvas's rays an iteration, as the classic viewer's does, but kept those rays: 16 times as many as asked for, in every image from the form with illumination on. One ray an iteration now, as in the classic viewer. | 1CBS at 1920 × 1080 through Struct\*, WebGPU: 5.8 to 0.7 s, the images 0.4 apart. With the engine alone, larger on screen: spacefill 24 to 1.8 s, cartoon 12 to 1.1 s | none |

## Tried and cut

- The march clipped to near and far: 24–34% slower, nearer only on the spacefill.
- Steps in clip space: 3% faster.
- No texture reads after a miss: two to three times slower, the cause not found.
- Russian roulette from a later bounce: 2–3% less noise.
- Rays spread by a lattice over the pixels (a weave shows) or in a scrambled Sobol' order (integers, which WebGL1 has
  not; no gain).
- Bounced rays started on the surface they hit: close views twice too bright (0.47 of the shading, 0.23 by light cast
  exactly). Built after all in `slice-18` (`069341bf4`): there two such views, tried again, were not too bright.

## Open items

At the close: the docs' sentence on the `sample` phase corrected, section 5 of the spec names the coarser grids of glow
light and bloom; everything else carried to `packages/graphics/TODO.md`.

- **defect, older**: ambient occlusion takes a wrong surface direction at a canvas's left edge, a strip of about 8
  pixels, at most 41 levels off. A fix tried in WGSL lowers the error there from 2.6 to 1.7 and changes images of whole
  canvases. Done when: decided (question 1).
- **defect, older**: emission counts twice, in the shaded input and again in the compose: a sphere with emissive 0.25 is
  at 191 in red without illumination, at 223 with it. Done when: decided (question 2).
- **defect, older**: on WebGPU a molecular surface has other colors in every run, at most 39 levels off: their smoothing
  samples every second or third vertex, and the order of the vertices is the GPU's. With every vertex sampled, or
  without smoothing, runs are the same to the bit. Its shape is always.
- **polish**: bloom and outlines are drawn again every iteration, their inputs unchanged: 0.2 of 2.3 ms at 1920 × 1080.
- **polish** (the review): in a view at an odd offset in the canvas, glow light is up to 31 levels off at some 50 pixels
  (43 on WebGL1) and bloom up to 6: by reading, their half resolution grid is the target's. At an offset of 192 and 64
  pixels both are right. No test covers it.
- **polish, older** (the review): marking in a view of part of a canvas is off at some 15 pixels of its bottom edge.
- **polish** (the review): the docs say of the `sample` phase that each multi-sample runs once its iterations are
  traced. On a canvas the first one runs in every iteration, to show.
- **polish, older** (the review): the trace's fog uniforms are read by no shader.
- **polish, older**: `illumination.ts` (1,230 lines, 1,219 before) and `ssao.ts` (1,128, 1,127 before) are past the 800
  lines the size check notes, which it says now that they are in its scope.
- **polish, older**: the bundle of a viewer with WebGL alone holds 122 KB of WGSL (`pnpm check:backend-bundles` fails;
  CI does not run it).

## Decided by the author

- All four defects, "in both shaders and the passes; nothing else".
- The failures that the review found, `slice-18`'s too: "fix all six". Struct\*'s image export after them: "Fix here".
- The denoise is replaced, on the image comparisons ("commit, then build the denoiser", "commit the denoiser").
- Views of part of a canvas: illumination ("Fix it"), then ambient occlusion and outlines ("Commit then fix").
- This record ("we should make this work a slice if not already").
- The last gate ("close slice-17 and slice-18").

## Questions for the last gate

Neither is answered: both are carried to the TODO as undecided, with what is recommended here.

1. Ambient occlusion at the canvas's left edge. Recommended: fix it, on both backends and with pictures, since the edge
   shows in every image without a guard band; or leave it, and no image of a whole canvas changes.
2. Emission counted twice. Recommended: count it once, so that switching illumination on leaves an emissive object as
   bright as it was; or keep it, if the glow is meant.
