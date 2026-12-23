# Thread FULL-SIZE: the plan's measurements

On `6568f22d1`, RTX 4070 Ti. One run each where not said otherwise; the times of one run after another, the machine idle.

## The plan's table

| What | Measured | Budget |
|---|---|---|
| A sheet of 2.1 M sites beside 36 compact targets, 1024², one store against two (two rounds) | near 1.6 and 1.8 ms against 2.6 and 1.9; mid 1.5 and 2.9 against 5.5 and 3.0; whole 1.4 and 1.7 against 2.2 and 1.8 | under the two stores': met |
| The cull, its members' own ranges against four shared ones (`webgpu-paged-stages-time`) | 1.70 ms with a mesh's, 1.79 with spheres', against 1.77; two kinds 1.77 | within 10 %: met |
| Popping along the scenes' paths (`webgpu-ladder`) | templates 14.0, as recorded by [LADDER](ladder.md); every bound of the test held | not above the parent's: met |
| A coarse surface's projected area | its quick tests pass | within 5 %: met |
| Far octahedra of every kind | the yeast cell, below | not above the meshes' and tubes': met but for sparse targets |

The sheet is one copy, at its coarsest level in each view.

## The yeast cell in Chrome

31.5 M copies of 5,639 targets, installed Chrome, 1280×800, low quality, tolerance 8, solid interior off. Frame: from the
camera moved to the GPU done, the median of 40, not capped by the display. "Before": the same build without the fill
([NOVICE](novice.md), Sparse targets).

| Scale | Spheres | Blobs | Cartoon | Gaussian, before | Gaussian | Molecular, before | Molecular |
|---|---|---|---|---|---|---|---|
| 1 | 12.9 ms | 11.6 | 11.6 | 12.8 | 28.1 | 13.0 | 22.7 |
| 0.5 | 10.5 ms | 10.9 | 34.0 | 10.5 | 49.1 | 11.0 | 46.1 |
| 0.25 | 12.9 ms | 8.3 | 30.0 | 9.0 | 33.4 | 9.5 | 52.9 |
| 0.08 | 14.5 ms | 6.5 | 23.5 | 8.4 | 20.4 | 7.6 | 29.2 |

- **Cartoon against [FAR](far.md)'s**: turning at 58, 37, 56 and 55 frames/s; 2 to 8, 11, 28 and 45 before its octahedra.
- **Blobs against FAR's** (made on the CPU then): 55 to 59 frames/s; 5 to 6 near before.
- **Sparse targets kept at fine grids cost two to five times the frame here**, and the view at 0.5 did not settle in 20 s
  (Gaussian; at the default quality not in 60 s), against 1.1 s before. The images differ by 7 % of the pixels at 0.5,
  0.8 % at 1. `yeast_atoms_3x3x3` did not show it: 8 to 18 ms against 4 to 6.5. Made better since, below.
- **At the default quality, before** (Gaussian): 14.6, 11.5, 44.5 and 52.4 ms, of the last two 31 and 37 on the CPU, 1.3 to
  1.9 further off. Not profiled.

## Sparse targets by their radii

The fill is now by the radii the surface is made with (the size theme's, a Gaussian's `radiusOffset`), and looks at one
atom in 32 at least. Frame, and frames/s turning:

| Scale | Gaussian | Gaussian, offset 1 Å | Molecular |
|---|---|---|---|
| 1 | 13.0 ms, 58 | 12.9, 58 | 12.6, 58 |
| 0.5 | 31.8 ms, 37 | 15.0, 56 | 33.9, 32 |
| 0.25 | 26.0 ms, 57 | 10.4, 58 | 44.5, 29 |
| 0.08 | 17.2 ms, 58 | 9.0, 58 | 24.5, 39 |

- **Every view settles**: in 4 s at most, molecular at 0.5 in 8.
- **The largest, T2753, was no loose beads**: 1.7 M atoms packed as a protein's. 512 of them looked at had no neighbor
  within a cell; it was kept at 2 Å, all of the cost with the whole cell in view.
- **The rest are chains of Cα** (569 of the 3×3×3 model's targets; 3.8 Å apart, radius 1.7, drawn at the size theme's):
  2 Å is what holds them. A Gaussian chain keeps at 2, 3, 4 and 6 Å 95, 70, 37 and 35 % of its projected area, a
  molecular one 83, 37, 13 and 3 %; with an offset of 1 Å a Gaussian's 100 % to 4 Å. The probe, 1.4 or 3 Å: the same
  within 6 %.

## Coarse levels offset

A coarse level's radii offset by what its grid needs (`lodRadiusOffset`: a fill of 0.3 within a cell, molecular 0.5; a
quarter of the grid at most, a grid that needs more not used), no target held at fine grids for being sparse:

| Scale | Gaussian | Molecular |
|---|---|---|
| 1 | 12.8 ms, 58 | 13.0 ms, 58 |
| 0.5 | 10.4 ms, 58 | 10.5 ms, 57 |
| 0.25 | 9.0 ms, 58 | 9.5 ms, 41 |
| 0.08 | 8.0 ms, 58 | 8.0 ms, 58 |

- **As before the sparse rule, every view settled** (in 3.4 s at most). No copy drawn at 1 or 2 Å at 0.5, 30 to 80 at
  0.25 and 0.08.
- **A chain's pixels against its surface at 2 Å** (16 copies of 150 beads, tolerance 8, 600² at three distances):
  Gaussian 87, 90 and 82 % (65, 62 and 58 % without the offset), molecular 126, 125 and 113 % (32, 29 and 31 %: at the
  far octahedron, its finer grids empty). At 4000 Å, the far octahedron, 28 %: of the chain's volume, compact.
- **The members' bounds** now reach past the points' spheres by the radii as drawn, the offsets and a level's along its
  normals (`getSurfaceLevelsReach`): before, a size theme scale or a `radiusOffset` was outside them.

