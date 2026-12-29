# slice-14: levels for structures' ball & stick

## Asked

- "For spacefill, surfaces and cartoon we have lod levels for non particle repr. It would be nice to have something
  similar to allow scaling for ball and stick".
- "1 px looks better. How would it be set"; "Should change particle target defaults".
- "do other pixel settings take pixel scale into account and we forgot it here"; "Add the limit".

## Decided

- On by default from 30,000 residues, an option below; bond orders not changed with distance; bonds between units
  without levels; WebGL too (GATE 0, as recommended). `levels-of-detail.md` §8.
- Sticks until 0.7 Å a pixel and one pixel wide at least (`stickMinPixels`, a param), for structures and particle targets
  (the author, by pictures). Never under a pixel of the target drawn, as lines.
- Sticks made as views come near: left out ("Leave it").

## Delivered

| What | Commits | Verified by |
|---|---|---|
| The levels, the least width, bounds and grids by the sizes drawn | `f11fd60e6` | 1M4X's assembly (16.3M atoms, WebGPU) whole 9.5 to 1.7 ms a frame, close up 2.3 to 2.5; `isg_mature` close up 14.4 to 10.5; four reviews; a visual case on three backends |
| The last gate | | every quick, medium and WebGPU file; the visual suite on seven profiles |

## Cost

30 files outside the scaffold, 827 lines added and 76 deleted. A size theme's change on 3J3Q (2.4M atoms): spacefill 70 to
245 ms. Hours were not counted.

## Learned

- An updated object is to equal one made at once: most defects were that, found one a round.
- A width right for packs was wrong for structures, and then for packs too.
- The fold-back: merged, all three (the author: "Merge all three").

## Left open

- `packages/graphics/TODO.md`: ball & stick and cylinders, levels of detail, tests.
- The switch from sticks to spheres not looked at in motion, nor in a headset; clip ghosts of a structure with levels.
- Nothing is pushed.

## Self-check

Checked in the fold-back. Integrated: three clauses of the instance's manifest. Carried: no check holds any of them.
