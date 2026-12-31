# slice-21: what a particle pack opens with

## Asked

- "ball and stick should start closer, around 100 and cartoon around 300 and stay on. Simple coloring: particle
  hierarchy and element colors close up for ball and stick. See if we can afford more than a lod tolerance of 8."
- "Spacefill as fallback for lipids or so is fine. Maybe with a scale of0.7"; "Maybe fallbacks only show if there is not
  another layer active?"
- "Build it", to all that was recommended.

## Decided

- A layer's fallback for a molecule shows only where no other layer draws the molecule itself (the author's rule).
  `levels-of-detail.md` §1.
- A tolerance of 4 pixels, not 8 nor 2: rounder for 0 to 2.5 ms a frame, 4 to 12 within a dense pack.
- In the engine, a function and an action; no registry of presets. Every app that opens packs has it.
- The canvas (occlusion at many scales, no far clipping, an occluder's optical depth of 12) is the viewer's, set as a
  pack opens.
- Left out: packs with templates, which stay spheres (flattened up to billions of atoms).

## Delivered

| What | Commits | Verified by |
|---|---|---|
| The preset, its action, packs opening with it; the test action removed | `fac031cf3` | pictures of four packs on both paths, three on WebGL2; two reviews |
| The rule for fallbacks | `fac031cf3` | random sets of ranges; 10 tests on WebGPU; a picture case on each backend |
| A layer of two ranges culled once on the store | `fac031cf3` | the whole cell 20.2 to 16.3 ms a frame |
| Poses once whichever layer is first | `fac031cf3` | 3,030 to 2,530 MB for the cell |
| Cartoons as meshes made three times as fast | `fac031cf3` | the same bits in 13.6 M vertices; packs on WebGL2 open in 11 and 39 s, 26 and 83 before |

## Cost

44 files outside the scaffold, 1,628 lines added and 560 deleted. Hours were not counted.

## Learned

- A thing drawn over another says nothing of what stands in for it: the rule came from asking what a lipid shows.
- The last gate found one test that fails about once in 35 runs, its limit the very share a coarser surface covers; it
  looks at the one copy now.
- The fold-back: merged, its one rule (the author: "Add and commit").

## Left open

- `isg_mature` from inside, slower off the store (400 Å 24 ms, 500 Å 43; 14 on it): explained and fixed after the close.
  The CPU culled the few copies of the longest chains by a grid's cell; the GPU culls tubes at any count now (16, 16).
- Packs still open slowly without WebGPU. `packages/graphics/TODO.md` has these and what the reviews left.
- Nothing is pushed.
