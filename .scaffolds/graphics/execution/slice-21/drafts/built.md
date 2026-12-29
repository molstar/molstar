# What was built, and what it showed

The rule and its reasons are in `packages/graphics/_spec/levels-of-detail.md`, the store's part in `particle-store.md`.

## Decided on the way

- **A pack with templates keeps its spheres**: flattened for surfaces and cartoons it is up to billions of atoms. In
  the package's TODO.
- **The hierarchy colors are the list's own theme**, given to every layer: whatever the list is colored by stays.
- **What the action removes**: the list's other target representations, once the layers show; spacefill of particles
  without a target stays, without those the layers draw.

## Found by measuring

| Finding | Cause | Fix | Proof |
|---|---|---|---|
| 450 MB more on the card for the cell, off the store | a cartoon's layer made first: its tubes and its spheres have no copies in common, so each took a set of positions of its own, then the others too | a set grows up to a position a particle of the list (`pose-sets.ts`) | quick test, fails without; 3,030 to 2,530 MB |
| 4 ms more a frame of the whole cell on the store, 2 close up | a cartoon and its stand-ins have two ranges, each object culled the store again by its own | one cull by the objects' ranges together (`getBandsUnion`), records by each one's | GPU test counts 3 culls a view, 4 without; 20.2 to 16.3 ms |
| the same: a cartoon could go missing close up on the store | the last object's range decided what all drew; the pictures were right as the cartoon came last | the same | by reading; the order was the lucky one |
| Packs on WebGL2 take 26 s (`isg_mature`) and 83 s (`MG_1184`) to open, as with the test action | cartoons without a tube program are meshes, a ring's frame and profiles made again for each vertex (24 of 28 s) | once a ring (`tube-mesh.ts`) | the same bits in 13.6 M vertices of random points and flags, 14.7 for 46.9 s |

## Found by the review

One, independent; nothing wrong in what a pack opens with. Fixed: `VisualBands.without` left holes between bands of
unlike overlaps (random test over 1,200 cases); a list with a transform on it got its layers twice; an endless overlay
was of another unit than the layers over it; a store's object could hold targets of two ranges (balls at the beads'
size, or meshes); the two measuring scripts no longer set the canvas a pack opens with, and timed a tolerance of 8. In
the package's TODO: beads over the cartoon of a target without atoms, a material's one size factor.

A second one, of those fixes alone. One fault they made: the action threw on a list whose transform failed. Cases they
missed: a band never drawn among the others (`VisualBands.Never`), an overlap in Å left by a changed unit, a layer given
`Always` by hand, templates of two ranges. Fixed, a test each; not reviewed again. Left: a change of one layer's range
makes the store's members of a layer whose fallbacks it moves again (by the action's `sticksUntil`: the cartoon's too).

## Milliseconds a frame, 1,200 × 800

By distance to what is looked at; store off, on. Before the review's fixes (`MG_1184` again after them: the same).

| Pack | 60 Å | 120 Å | 200 Å | 400 Å | whole | GPU at most, MB |
| --- | --- | --- | --- | --- | --- | --- |
| `MG_1184` | 8.7, 8.0 | 7.6, 6.9 | 6.6, 5.8 | 5.1, – | 2.9, 2.9 | 935, 1,144 |
| `isg_mature` | 16.6, 15.3 | 15.5, 14.6 | 15.2, 14.0 | 22.9, 14.4 | 1.9, 2.3 | |
| yeast slab | 4.8, 6.2 | | 4.6, 6.3 | | 11.1, 11.0 | 1,506, 2,369 |
| yeast cell | 15.3, 11.6 | | 15.3, 10.4 | | 17.4, 16.3 | 3,102, 3,962 |

- `isg_mature` is from inside. At 400 Å off the store 22.9, on it 14.4: so in the trials too (21.8), not explained. Open.
  From outside: 6.2, 5.1 at 60 Å; 5.1, 4.1 at 400 Å.
- The canvas settings (temporal multi-sampling, optical depth 12) cost nothing on the cell.
- WebGL2, seconds until a pack is open: `isg_mature` 26 → 11, `MG_1184` 83 → 39 (one run each).

## The first frame after a jump, on a page just loaded

`MG_1184` and the cell, whole ↔ close: no copy missing, on the store nor off it (background pixels within 60 of
700,000 between the two). What fills in later (600 to 4,200 pixels) is the still view's edge smoothing: 97% beside
something drawn, the same number on both.

## The last gate

On `fac031cf3`. Types, workspace and release checks pass. Quick: 25,485 pass, the 13 that fail on Windows alone. Medium
1,938 pass. WebGPU 1,112 pass, one fails. Pictures, all seven profiles: 485, 479, 404, 403, 233, 490 and 433 pass, none
fail.

The one (`webgpu-particle-target-levels`, "keeps a copy drawn in every frame …") wants 75% of the final pixels while a
surface is made again; 1,475 of 1,967 is 74.99%. In 3 of 110 repeats the frame shows the new surface at its second
coarsest level, all copies there (seen in the image), in the others at its coarsest, which covers more. So its limit was
wrong, not what is drawn. It counts the copy it is about alone now, over half of its pixels: 67% in that frame, 0 were
it missing. The file passes three times.
