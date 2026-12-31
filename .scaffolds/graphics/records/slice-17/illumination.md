# slice-17: illumination that lights right, and views of part of a canvas

## Asked

1. "review ssgi code, suggest performance and quality improvments". Of what the review found: "Fix all four / The four
   defects, in both shaders and the passes; nothing else".
2. Then, each picked after the one before: less noise from as many rays ("Ok go on"); "commit, then build the
   denoiser"; illumination in a view of part of a canvas ("Fix it"); ambient occlusion and outlines there ("Commit then
   fix").
3. "we should make this work a slice if not already": its work folder, written after the work.
4. With `slice-18`: "run the independent review", then "fix all six"; Struct\*'s image export, found on the way ("Fix
   here").
5. "close slice-17 and slice-18".

## Decided

- Which defects, and nothing else with them: the author.
- The denoise replaced, not tuned: as recommended, on pictures ("commit, then build the denoiser", "commit the
  denoiser"). It averages the light alone, so its param has another meaning and, since the review, another name:
  `denoiseTolerance` for `denoiseThreshold`, breaking, with a migration note. In `_spec/effects.md`, section 4.
- Images are traced at full quality, though they take longer: the author ("fix all six"). In section 4.
- Not taken, on figures: the march clipped to near and far, steps in clip space, rays spread by a lattice or a scrambled
  Sobol' order, the denoise weighed by normals too.
- Not decided: ambient occlusion at a canvas's left edge, emission that counts twice. Both were asked for the last gate,
  which passed without an answer to them.

## Delivered

Errors are root mean square differences in 0–255 levels, against an image traced long.

| Item | What | Commits | Verified by |
|---|---|---|---|
| Surfaces do not occlude themselves | near a ray's start a depth is taken to the ray along the plane of the surface it left; past near or far, or on the background, a ray has left the scene | `4dffbb5f8`; the line it left where atoms meet: `8c06c7180` | the light at a lone sphere's rim: 0.65–0.7 of what it should be, now 1.00, both backends |
| Reflected light's color | that of the surface it falls on | `4dffbb5f8` | tests on both backends that fail without it |
| The average | weighs rays, not iterations; each jitter sample averaged alone and composed once | `4dffbb5f8` | a screenshot of 1,024 iterations: 2.4 to 0.7 s |
| Waits | neither a pause nor a single long wait lowers the quality | `4dffbb5f8`, `ade0dc811` | rays a pixel after a wait of a second: 105 to 448; in Chrome, the page busy or hidden: none lost |
| Rays | the first bounce's directions evenly spread, by the sequence R2 | `b0aac9566` | at rest, not denoised: spacefill 3.9 to 2.2, surface 4.7 to 3.2, cartoon 2.0 to 1.7 |
| The denoise | the light alone, along surfaces, less the more rays there are; the same passes on every backend | `7ede4afd4` | six scenes: turning 10.8 to 5.8, at rest 3.1 to 1.2; at 1920 × 1080 0.76 to 0.19 ms (WebGPU), 1.55 to 0.19 ms (WebGL) |
| Views of part of a canvas | the view's projection carried onto its target: illumination, ambient occlusion, outlines, stereo | `342a80ffd`, `9dc74f375` | half a canvas against a canvas of that size: 12.4 to 0.1, 4.5 to 0, 16.8 to 0; images of whole canvases as before |
| Images | at full quality; from Struct\* with the rays its form asks for | `ade0dc811`, `0e3e4e372` | spacefill 1.39 to 0.71; an export through Struct\* 5.8 to 0.7 s, the images 0.4 apart |

## Cost

About 5 hours of the session at work, waits for the author not counted (read from its log): the review of the code and
the four defects 1.9, the rays and the denoise 1.9, views of part of a canvas 0.6, the work folder 0.4. For this work
and `slice-18` together another 2: the independent review, two read-only agents at once for 45 minutes, and the fixes of
what it found. No lanes.

Outside the scaffold 40 files, 2,094 lines added and 581 deleted, over half of the added ones tests; the fixes after the
review, both works', 29 files, 549 and 273; Struct\*'s export 3 files, 24 and 17.

The close ran every test of the workspace on Windows, with both native backends: 5 minutes for the quick and medium
lanes in six parts, 11 for the heavy one. 18 tests failed, none by this work: 13 by paths with backslashes, 3 that pass
alone, and 2 bounds of time that fail alone too, in code it does not touch (Struct\*'s selection of a million atoms,
Seq\*'s field theme).

## Learned

- A reference that went through what is judged hides its fault: against a denoised one the denoise's blur did not show,
  and figures were reported that had to be read again. Now a clause of the instance.
- A test that does a shader's step itself does not test it: the one of reflected color had stopped testing when the
  denoise moved that step into the compose. Reading what each bound measures with and without the change found it.
- A view in the middle of a canvas does not show from which end its y is counted: the tests' views are off it now.
- One pass with the mistake means others: the view's own projection was wrong in three.
- The independent reviewers looked where the work had not: at an image's first iterations, a param's old values in a
  saved session, a page that is hidden.
- The fold-back: merged, one clause, and one of `slice-18`'s (the author: "Merge both first").

## Left open

In `packages/graphics/TODO.md`: "Illumination", "Effects", the last items of "Surfaces" and "Tests"; the two undecided
questions are among them. The commits are on the work's branch alone and have not run in CI.
