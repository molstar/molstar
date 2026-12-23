# Thread NOVICE: a scene's levels set and read from the specs alone

A fresh agent ([its brief](../briefs/novice.md)): a sheet of 100,000 particles and 6,000 copies of three made-up molecules as
Gaussian surfaces, headless on WebGPU. Each finding looked at again before it is placed.

| Finding | Verdict | Fix proposed |
|---|---|---|
| No copies by level to read: `stats.instanceCount` the same at every distance | true: a cull on the GPU is not in it | a debug readback: copies by level and kind, their sum the copies in view (the promise checked by a call) |
| No helper nor example for a list made by hand | true: the fields filled from the declarations, private ones among them (`_propertyData`) | `ParticleList` made from targets and coordinates (`@molstar/model`), and the recipe in the spec |
| Two places for the options, nothing says which draws what | true: `lodPixelSize` is spheres' alone, `lodTolerance` and `lodFarPixels` surfaces' and cartoons' | a table in the spec: option, place, kinds, unit, default, off |
| `lod` described as "Level of detail." | true | its description: the object's own range, min, max and overlap in Å |
| The tint's colors not found | half: in the option's description, not in the spec | the spec names the option and its colors |
| No settled view to wait for | half: an image waits by itself (§5), frames of a canvas have no public wait | the spec says so; a wait on the canvas with the readback |
| Levels stuck coarse after a change; a view "as the one before" | not a bug: its script kept each step's options for the next (tolerance 8, 16 pixels) | — |
| `lodPixelSize` changes nothing | not a bug: the sheet was drawn as surfaces too, one type for every target of a list | in the table; the brief asked for what one representation cannot do (its error) |
| The far view covers less at first | not a bug: the camera's radius another | — |

**The tasks**: the scene done, by guesses; the levels read by tint alone, no counts; the options: no levels, coarser as
expected, the octahedra and the dither not judged; the promise by eye over 20 views, no hole.

**The images**: no copy missing in those looked at; the octahedra, the coarse and the fine surfaces each where the options put
them.

## What was built of it

`Particle.create` (`@molstar/model`), `Canvas3D.readDrawnLevels` and `Canvas3D.whenLevelsMade`, the spec's §9 (options,
counts, the wait, an example a test runs), the options' descriptions. Found on the way:

- **The example stayed at octahedra near**: a target thinner than its quality's grid had its one grid never made
  (`paged-surface-levels.ts`, `finest`). Fixed; not for blobs, whose grids are by their size.
- **The author: the wait to settle the same way always.** A view come to by other ways was drawn the same for spheres and, to
  within 10 pixels, surfaces made on the GPU; not for surfaces made on the CPU (7,285 pixel values of a view): made from
  the finest level wanted so far on. `anew` lets go of what earlier views had made first: the same image and counts by each
  way tried, for spheres, Gaussian, molecular and blob surfaces, on the store and off it, and a structure's cartoon and
  surface.
- **The counts were by a list's first target**: now by each target's own level. The tint still is by the list's.

## The second pass

The same tasks, the sheet and the molecules two representations (the brief corrected), another fresh agent.

| Finding | Verdict | Done |
|---|---|---|
| `lodFarPixels` does nothing for surfaces made on the GPU | half: it acts (64 pixels: all octahedra at 100 Å), also on an update; its made-up sparse molecules are octahedra before it, where a coarse grid loses parts of them | said in the spec; followup |
| `lodFade` changes nothing there | not looked at again: no band to see where the octahedra stand in; the bands have tests | — |
| The example clips all but 10 Å about the target (`getFocus`'s radius) | true | the example sets the radius |
| Kinds and level counts differ between GPU and CPU surfaces | true, by design | said in the spec |
| `lodPixelSize` reads two ways | true | "larger: coarser" in the table |
| The tint hard to tell by eye; none without levels | by design | — |
| Counts have no triangles or spheres | by design: a check of copies | — |
| Nothing in `apps/docs` | true | not done |

**The tasks**: the scene, the levels read by numbers, no levels, coarser, and the promise over 20 steps (never fewer drawn
than in view) done from the docs alone; the octahedra at twice the distance and the dither only for CPU surfaces.

## Sparse targets

Found by the test that no copy is left out of a frame: loose atoms' molecular surfaces lost at the coarser grids, up to all of
a copy (5 of 25 in view), their grids by the extent of their box alone. Now by how full the atoms' surroundings are too, of
Gaussian and molecular surfaces, GPU and CPU. At 8 Å compact targets of five models are mostly 0.4 to 0.7 full, chains of beads 0.1. In
the 3×3×3 yeast model about 570 of 3,216 targets are such chains: a patch of them, mostly gone in a far view, is drawn.

| View (1280×800, `lodTolerance` 2) | Gaussian, before | after | Molecular, before | after |
|---|---|---|---|---|
| 300 Å | 12.6 ms | 14.5 | 12.3 | 15.9 |
| 1,000 Å | 12.6 ms | 16.0 | 13.2 | 15.9 |
| 3,000 Å | 2.3 ms | 6.2 | 2.6 | 7.3 |

The load the same (1.5 s, about 50 ms of it more).
