# Checklist: slice-17

<!-- Stage 1: the review -->
- [x] The code read; each suspicion reproduced and each idea tried, as patches outside the repository
- [x] GATE 1: which defects (the author: "Fix all four / The four defects, in both shaders and the passes; nothing
      else")

<!-- Stage 2: the four defects -->
- [x] Surfaces no longer occlude themselves; a ray past near or far, or on the background, is a miss (`4dffbb5f8`)
- [x] Reflected light in the color of the surface it falls on (`4dffbb5f8`)
- [x] The average weighs rays; each jitter sample is averaged alone and composed once (`4dffbb5f8`)
- [x] A pause is no slow frame (`4dffbb5f8`)

<!-- Stage 3: less noise from as many rays -->
- [x] The first bounce's rays in evenly spread directions (`b0aac9566`)
- [x] The denoise on the light alone, along surfaces, the same passes on every backend (`7ede4afd4`)
- [x] GATE 2: images turning, at rest and exported (the author: "commit the denoiser")

<!-- Stage 4: views of part of a canvas -->
- [x] Illumination in a view of part of a canvas, and the denoise's eye (`342a80ffd`)
- [x] Ambient occlusion and outlines in such views, stereo's eyes among them (`9dc74f375`)
- [x] Shadows, depth of field, bloom, antialiasing, sharpening and the gradient background there: measured, right

<!-- Stage 5: the close -->
- [x] The figures beside the tests' bounds; `canvas3d.ts` back within its size (`bd0a542ad`)
- [x] The dark line that the first fix left where atoms meet (`8c06c7180`, with `slice-18`'s stage 1)
- [x] The independent review: its findings verified and listed ([findings.md](findings.md), `slice-18`'s too)
- [x] The failures it found, fixed (`ade0dc811`; the author: "fix all six", `slice-18`'s among them)
- [x] As many rays in Struct\*'s image export as asked for, found on the way (`0e3e4e372`; the author: "Fix here")
- [x] GATE: last (the author: "close slice-17 and slice-18")
- [x] FINALIZE: the open items to `packages/graphics/TODO.md`; the fold-back with the author's decision; the record;
      `state.md`'s closing line
