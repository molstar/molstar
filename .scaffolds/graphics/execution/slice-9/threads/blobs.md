# Thread BLOBS: a particle list's blob surfaces made on the GPU

**Started from**: the author, "On the gpu", after [FAR](far.md)'s measures in Chrome: the yeast cell's blob surfaces
turn at 5 to 6 frames a second from half the distance on and block the page up to 7.4 s, its Gaussian ones at 58 and not
at all. **Status**: closed.
**Base**: `f8501ef1e`. **Lane id**: BLOBS.

## Question

Can a target's blob surface take the path of the Gaussian and molecular ones (one resident object, copies on the GPU,
levels picked by the cull and read back, finer ones made as wanted), so that none of the CPU path is left in a frame?

## What there is

- **The surface**: `computeArenaBlobSurface` (structures') groups, fits, fills the field and extracts into the vertex
  arena, several surfaces stacked in a batch, by `clustering`, `emeans` or `grid`, ellipsoids or spherical harmonics. No
  blob kernel is missing.
- **The atoms**: every target of the yeast packs is quantized (5,639 targets, 20.3 M atoms, the largest 1.7 M);
  `atoms-gather` writes such atoms as `vec4<f32>` for the other two surfaces, and the list keeps the packed ones on the
  GPU once (`PackedAtomStore`). The blobs take the same `vec4<f32>`, uploaded from the CPU so far.
- **The levels**: `resident-levels.ts` and `paged-surface-levels.ts` hold them by target whatever the surface, but read
  one table of grids (`GaussianSurfaceTargetGpuLevelGrids`: 1 to 32 Å) in some ten places.
- **Timed before** ([ATOMS](atoms.md), follow-ups): 0.06 to 0.1 s for 536 targets of 1.7 M atoms in batches of 256,
  without gathering on the CPU; about a second for all of the yeast cell's, and a view wants a part of them.

## Steps

Each is measured and committed alone; 1 and 2 are the use, 3 and 4 complete it.

1. **The blobs read packed atoms.** `BlobSurfaceRequest.atoms` either as now or packed (`PackedAtoms`, box, largest
   radius, store); a stack of packed ones written by `atoms-gather` into the blobs' atom buffer (origin and z 0: a
   segment's box places it), its groups the atoms' indices. A batch is of one kind, as the Gaussian's. The vertex
   estimate's bins counted over the quantized positions once a target and blob size, not once a level.
   *Gate*: the same counts and images from packed and plain atoms, alone and in a batch.
2. **Blob targets on the GPU, off the page store.** The choice `blob-surface-gpu` (`getTargetGeometryChoice`,
   `isGpuSurfaceChoice`), for structures and sites; `tryUseGpu` shown for blobs too, on as for the others. The grids of
   the levels by the surface, not one table: a blob's from its size (`adjustBlobSurfaceResolution` of 1 Å, doubled, to
   20 Å: 5.2, 10.4 and 20 at a size of 30; built from 0.5 Å, see Decisions), the same for every target of a list, so that they merge; with
   `adjustResolution` off from its resolution. The far octahedron as the others'.
   *Gate*: the yeast cell in Chrome as in FAR's table: turning at the display's rate at every distance, no block past
   the load's, settled about as the Gaussian.
3. **The CPU where the GPU cannot**: no compute (WebGL), spherical harmonics past the degree or not regularized, a
   surface past the device's limits (`BlobSurfaceGpuLimitError`): marked by target and props as the molecular's
   (`gpuUnfit`), made on the CPU from then on, the copies drawn by their octahedron meanwhile, none missing.
   *Gate*: a test with the limit forced.
4. **The page store's lists**: the same choice in `paged-targets.ts` and the store's levels, its coarsest grid and
   octahedron as a Gaussian's. *Gate*: the store's images against the flat list's.

## Risks

- **Not the same blobs**: the GPU's clusters differ from the CPU's to the atom, so a picture changes slightly; judged by
  eye, at the default level.
- **Each level fits its blobs again**: the same blobs at three grids. Measured in step 2; kept only if it shows.
- **The largest target** (1.7 M atoms): its clustering in one buffer; alone in its batch, else step 3.

## Not in it

The CPU path's own costs (the search of every copy, the near objects merged as the region moves): they stay for WebGL
and what step 3 leaves. Color smoothing of blobs, sites not quantized (gathered on the CPU as now).

## Decisions

- **The estimate stays** (step 1): what ATOMS took for an estimate 12 times too high at 20 Å is the arena's least range
  (`MinTriangleCapacity`, 1,024 triangles, 12 KB a surface), not the estimate.
- **A target too small for a grid has no surface there** (2 of 235 at 20 Å): its levels end at the grid that holds it,
  as the Gaussian's (`capSurfaceLevels`); step 2.
- **The finest grid 2.6 Å, not 5.2** (step 2, at a `blobSize` of 30): at 5.2 Å a protein, a few blobs, is angular close
  up, on the CPU as on the GPU; the CPU's had looked rounder as its quality by a target's size was finer. Judged by eye
  (isg_mature, defaults). A structure's (`BlobAutoFinestResolution`) stays.
- **The grids of the levels** are `getSurfaceTargetGpuLevelGrids` (`target/surface-gpu-levels.ts`), by the surface.
- **Past the limits** (step 3), told before a surface is made, by the target's box and count
  (`getBlobSurfaceGpuResolution`): a grid with too many bricks made at the next that fits, on the GPU, since what draws
  the levels draws no mesh of the CPU's (one made instead was never drawn: the octahedron stayed, near too); the atoms'
  grouping past them, which no grid helps: the CPU's path from the start, with its octahedra till its surfaces are made.
  Without levels the grid asked for is kept: the CPU's. Forced in a test (1 MB, 4 KB), the first frame after a jump too.
  No target of the yeast cell is past the limits of a 2 GB binding.
- **The page store** (step 4) needed no code of its own beyond its kind (`getStoreKind`).
- **The other surfaces past the limits**, forced in a test:
  - Molecular (64 KB): a level's field that did not fit gave a CPU's mesh there, held but never drawn, and the whole
    target to the CPU from its next update on. A level is made at the next coarser grid that fits now
    (`getMolecularSurfaceTargetCoarser`), unfit kept by grid. Found by trying, not told before: a try past the GPU's
    field costs the CPU's field. Where no grid fits, the octahedron stays till the next update, the CPU's from then on.
  - Gaussian (4 KB): never a CPU's mesh, but a level with more triangles than a buffer holds was drawn with parts
    missing. A surface read back incomplete is not drawn in levels, a coarser one in its place
    (`LevelsOnDemandKind.isWhole`): every surface's, a structure's units' too. Alone, without levels, it is drawn as far
    as it holds and reported, as before.

## Measures

Step 2, the yeast cell in Chrome (1280x800, quality low, tolerance 8, solid interior off), one run:

| distance | turning now / CPU (frames/s) | settled now / CPU (s) | longest block now |
| -------- | ---------------------------- | --------------------- | ----------------- |
| 1        | 60 / 50                      | 1.0 / 1.0             | 385 ms (load)     |
| 0.5      | 60 / 6                       | 1.0 / 8.1             | none              |
| 0.25     | 60 / 5                       | 0.5 / 4.3             | none              |
| 0.08     | 60 / 5                       | 0.5 / 2.0             | none              |

At the defaults (solid interior on) a block of 2.9 s at 0.25 and 25 to 29 frames/s near; the Gaussian surface the same
(2.8 s, 23 to 28), the blobs 60 and no block with solid interior off: the interior's, not the blobs'.

Step 1, every 8th target of the yeast cell below 400,000 atoms (705 targets, 2.3 M atoms), WebGPU headless, kernels
compiled and atoms uploaded, batches of 256, `blobSize` 30: 58, 56 and 156 ms at 5.2, 10.4 and 20 Å, the estimate's
bins 18 ms once (the first level made, with both, 0.66 s). One run each. For comparison ATOMS's 536 targets, their
atoms gathered on the CPU: 380 to 510 ms.

The estimate against the real counts (every 24th target, 235):

| `blobSize` | grid (Å) | estimate / real, all | real / estimate, 2 % to 98 % | past its range |
| ---------- | -------- | -------------------- | ---------------------------- | -------------- |
| 30         | 5.2      | 1.05                 | 0.64 to 1.33                 | 0              |
| 30         | 10.4     | 1.12                 | 0.54 to 1.29                 | 0              |
| 30         | 20       | 1.34                 | 0.19 to 1.36                 | 0              |
| 15         | 2.8      | 1.02                 | 0.84 to 1.24                 | 0              |
| 15         | 5.6      | 1.06                 | 0.79 to 1.20                 | 0              |
| 15         | 11.2     | 1.18                 | 0.59 to 1.11                 | 0              |
| 15         | 20       | 1.45                 | 0.23 to 1.02                 | 0              |

Steps 3 and 4. The largest target (1.7 M atoms, 1250x1250x531 Å) alone, headless: 1.3 s, 244, 64 and 35 ms at 2.6, 5.2,
10.4 and 20 Å; the next largest (200,000 atoms) 54 ms at 2.6 Å. The page store against the flat list in Chrome, one
camera and color, pixels off by more than 64 of 255: yeast cell 0.3 % and 0.6 % (distance 0.4, 0.16), isg_mature 0.1 %
and 0.0 %, none of them holes. The store loads the yeast cell in 24 s against 2.5 s off it, its Gaussian surfaces the
same.

## Close

**The question's answer**: yes. A list's blob surfaces take the other surfaces' path, none of the CPU path left in a
frame but past the GPU's limits at every grid.

1. **Lanes**: CLOSE-BLOBS ([its brief](../briefs/close-blobs.md)): the options, the specs, the tests, the review's fixes.
2. **Tests reached**: quick 7,094 (the stylesheet tests of struct's viewer failing, not this thread's), medium 108,
   WebGPU 349. Not run: the heavy lane, native GL, Chrome since the fixes.
3. **The options across their range**: a sweep of twelve sets (the clusterings, harmonics, `blobSize` 4 and 200, the
   resolution not adjusted, quality lowest and highest, radius offset, smoothness), a structure off the store and sites
   on it, each held against the CPU's. No bug found.
4. **Measures**: above.
5. **A fresh review** ([its brief](../briefs/review-blobs.md)): nothing blocking. Fixed, each with a test failing
   without it: surfaces let go while members still drew them where the count of levels changed (the finer ones went one
   target after another: every target at its octahedron first now); a level with parts missing held for good (made again,
   ever more seldom, none finer over it); an empty level drawn for a coarser one that has triangles; one failure at a
   fine grid the CPU's at every grid; a surface whose extraction again failed taken as whole. Tested with fakes or by
   the level tables, not in drawn frames.
6. **Records**: the findings row, the followups, the specs' bullets on levels and targets' surfaces.
