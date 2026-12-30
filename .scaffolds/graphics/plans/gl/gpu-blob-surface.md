# Plan: Blob surfaces on the GPU

## Status

All steps done. Decided: C (step 2); steps 3.1 (the surfaces' kernels bundled only where used), 3.2 (grid seeds), 3.3
(Lloyd passes), 3.4 (the fits), 3.5 (`emeans`, 8 batches an epoch on both) the field of 3.6 (in bricks, the CPU's grid
on the world lattice), the structure visual's extraction, the batched units, the selection (step 7), the needs across
props (step 8) and spherical harmonics (step 9) done. Step 1 done (`blob-emeans` merged, the props copy removed,
measured again: below).
Follows the Gaussian and molecular surfaces' WebGPU paths ([gpu-molecular-surface.md](gpu-molecular-surface.md),
[sparse-band-grid.md](sparse-band-grid.md), [merged-arena-surfaces.md](merged-arena-surfaces.md)).

## Why

- A blob surface is built on the CPU alone: the atoms grouped into blobs, an ellipsoid or a spherical-harmonics shape
  fitted to each, their density filled into a dense grid, the CPU marching cubes, a `Mesh` per unit. The Gaussian and
  molecular surfaces have a WebGPU path (the field in bricks, the compute marching cubes into the vertex arena, many
  units batched and merged); the blob surface has none.
- Blob surfaces are for large systems (one large structure, or many units: the NPC, cellPACK scenes), and their props
  (`blobSize`, `smoothness`) are changed interactively: each change computes the surface again.

## Measured against the Gaussian and molecular surfaces

`merging/3j3q-surfaces-*` (3j3q, a unit each; WebGPU, Chrome): the representation's build and its first frame (the
molecular surface's first frame 230-420 ms, the others' under 25 ms), the paths as chosen and on the CPU (`-cpu`), and
the CPU meshes' triangles (the GPU's within 1 % of them). The defaults (`quality` auto): the Gaussian and molecular
surfaces at 8 Å, the blob's coarsened to its `blobSize` 30 (20 Å, the cap).

| Setting        | Blob GPU / CPU / triangles | Gaussian GPU / CPU / triangles | Molecular GPU / CPU / triangles |
| -------------- | -------------------------- | ------------------------------ | ------------------------------- |
| Defaults       | 205 ms / 0.55 s / 60 k     | 321 ms / 0.69 s / 499 k        | 755 ms / 87 s / 465 k           |
| All at 8 Å     | 222 ms / 0.63 s / 489 k    | 310 ms / 0.67 s / 499 k        | 732 ms / 89 s / 465 k           |
| All at 3 Å     | 232 ms / 1.41 s / 3.65 M   | 329 ms / 2.10 s / 5.76 M       | 525 ms / 107 s / 5.06 M         |

- At the same resolution the blob surface is the cheapest on the GPU (0.7× the Gaussian's, 0.3-0.45× the molecular
  surface's), with 35-40 % fewer triangles at 3 Å (its blobs smooth the atoms' detail); its defaults far coarser.
- On the GPU the build barely grows with the resolution (the atoms gathered and the units' visuals most of it); on the
  CPU it does. The times end at the first frame: GPU work queued past it is not in them.

## Measured after `blob-emeans`

`merging/*-blob-surface-*` (WebGPU, Chrome, three runs; the defaults: `clustering`, one iteration), the
representations' build, before → after `blob-emeans` and the props copy:

| Case                            | Before | After      |
| ------------------------------- | ------ | ---------- |
| The NPC, ellipsoids             | 2.7 s  | 2.5-2.75 s |
| The NPC, spherical harmonics 6  | 88 s   | 21 s       |
| 3j3q a unit each, ellipsoids    | 0.95 s | 0.61 s     |
| 3j3q a unit each, harmonics 6   | 14.3 s | 4.1 s      |
| 3j3q as one structure grid      | 1.2 s  | 0.51-0.62 s |

CPU profiles (inflated, overlapping; the shares count):

- The NPC, ellipsoids: the surfaces' meshes about a third (`fitBlobs` 0.5 s of it: grouping and fits; the fill and
  the marching cubes about 0.2 s each); the merged visual's segments and objects the rest (`createSegmentValues`,
  `createMemberValues`, `sharesMergeKey`), kept by any path. The props copy no longer shows.
- 3j3q as one grid: the grouping and fits nearly all (`fitBlobs`, the clustering's `nearest` queries most of it); the
  fill and marching cubes small.

So for step 2: A or B gain at most the fill and marching cubes (about 0.4 s of the NPC's 2.5 s, little on 3j3q); C
gains those and the grouping and fits (most of 3j3q's 0.5 s, its interactive changes to tens of ms; about 0.9 s of
the NPC's). Spherical harmonics stay on the CPU (their tables and fits, 21 s for the NPC).

## Measured before `blob-emeans`

`merging/*-blob-surface-*` (WebGPU, the CPU code before `blob-emeans`), the build, and its split by a CPU profile
(inflated, overlapping; the shares are what counts):

- The NPC (94 k units), ellipsoids: 2.7 s. The marching cubes about 0.2 s, the fill about 0.15 s; the grouping and fits
  about 0.6 s; the props copied per unit (`ensureReasonableResolution`: the visual's whole props spread, 94 k times)
  0.35 s (measured: 2.69 → 2.35 s with `getReasonableResolution`); the merged visual's members about 1.5 s (kept by a
  GPU path: arena surfaces are merged per member too). The NPC as Gaussian surfaces, GPU paths against all on the
  CPU: 4.9 against 5.6 s.
- The NPC, spherical harmonics of degree 6: 88 s; 3j3q (1356 units): 14.3 s. Nearly all the radius tables
  (`buildRadiusLUT`, about two thirds) and the fits; the marching cubes about 10 ms. `blob-emeans` builds the tables
  separably and fits faster (its `emeans`, degree 6, 1M atoms: 7.3 → 2.6 s).
- 3j3q as one structure grid: 1.2 s, the clustering's nearest queries most of it.
- 3j3q, ellipsoids: 0.95 s.

## Estimated: grouping, fit and splat on the GPU (ellipsoids)

From `blob-emeans`' own timings (1M atoms at the defaults, one clustering iteration: the grouping, fits and fill
0.30-0.32 s, about 0.3 µs an atom), not measured here. `blobSize` 30 gives about 1300 atoms a blob (800 blobs a
million atoms); the adjusted resolution 10-20 Å a cell (grids about 100³).

| Stage, 1M atoms                                                                      | CPU (`blob-emeans`) | GPU (estimated)      |
| ------------------------------------------------------------------------------------ | ------------------- | -------------------- |
| positions and radii uploaded (16 B an atom)                                          | none                | 1-2 ms               |
| clustering: nearest centre in the neighbouring cells; the centres' sums reduced      | most of 0.3 s       | under 1 ms each pass |
| ellipsoid fits: covariances reduced the same way, 800 3×3 eigen solves               | part of it          | about 1 ms           |
| splat: per cell over its brick's blobs (about 10M evaluations)                       | tens of ms          | under 1 ms           |
| all, with the marching cubes on the GPU too (nothing read back, a frame's latency)   | about 0.3 s         | 5-10 ms              |

- One large structure (3j3q as one grid, about 2.3M atoms): about 0.7 s after `blob-emeans` to tens of ms; the same
  for every interactive change of its props. The gain that matters.
- Many small units (the NPC, 525 k beads): about 0.2-0.3 s of a 2.35 s build (after the props copy), batched across
  units; the rest per-unit visual work and merging, kept by any path.
- Spherical harmonics left out here (their tables and fits; measured again after `blob-emeans`).
- Uncertain: the per-cluster reductions (800 clusters, 1M threads) need a reduction per workgroup first; global
  atomics alone could be ten times slower. The clustering on the GPU is a second implementation of `blob-emeans`'
  (nearest centre, its seeds and iterations), its clusters to agree with the CPU's closely enough that the surfaces do.

## Today

- `computeBlobSurface` (`core/math/geometry/blob-surface.ts`): `fitBlobs` (grouping: `grid`, `clustering`; with
  `blob-emeans` also `emeans`; the shapes fitted), the grid box (the union of each blob's cutoff box, padded by a
  cell, its points on the world lattice of the resolution: `getBlobGridLayout`), the fill (per blob its box's cells: `exp(−α q)` summed, the atom of the largest kept as the cell's group;
  `q` by the ellipsoid's axes or, for spherical harmonics, the radius from the blob's table `buildRadiusLUT`).
- `getBlobDensityData` (`repr/structure/visual/util/blob-surface.ts`): the props, the resolution adjusted to the blob
  size. `BlobSurfaceMeshVisual`, `StructureBlobSurfaceMeshVisual` (`blob-surface-mesh.ts`): the CPU marching cubes at
  `exp(−smoothness)`, a mesh. The wireframe and the particles' sites target (`computePositionBlobSurface`) the same.

## Design: C, the grouping, fits and splat on the GPU

Ellipsoids, and spherical harmonics up to the device's degree (step 9: 6 in the guaranteed 16 KiB of workgroup memory, 8 in 32 KiB); nothing read back between the atoms and the triangles. Per unit, units batched as the Gaussian surface's (a segment per unit, its atoms, centres and bricks
offset per segment); the structure visual a batch of one.

1. **Upload**: the atoms' positions and radii (16 B an atom), as the Gaussian surface uploads them.
2. **Grid seeds** (`grid`, and the seeds of `clustering`): each atom's bin of `blobSize` (`GridLookup3D`'s cells, its
   cap on the cell count as the CPU's), the occupied bins numbered (a mark, a scan), each bin's mean the seed: the
   atoms sorted by bin (count, scan, scatter: the scan kernels there are) and a workgroup per bin reducing its atoms in
   f32, in their order. No float atomics: the sums the same at every run.
3. **Lloyd passes** (`clustering`, `iterations`): the centres binned into the segment's grid of 2 (counting sort as
   2); per atom its nearest centre by rings of cells around its own until the ring holds every centre within the
   nearest's distance (exact, as `NearestGrid3D`; a tie the atom's cluster, else the lower); the atoms sorted by their
   cluster and the means reduced as 2. No reseeding (decision 9): an emptied cluster keeps its centre. Every pass runs
   (no readback): the CPU's early stop is a fixed point the passes past it keep.
4. **The fits**: per cluster (a workgroup, its sorted atoms) the mean, the mean radius, the covariance (centred, f32 as
   the CPU's `fround`), the atom nearest the centre (its group; a tie the lower atom); the 3×3 eigen solve per
   cluster (its workgroup's first thread, cyclic Jacobi), the axes as `momentsAxesOfCovariance` scales them, inflated
   by the mean radius; written as 5 `vec4`s a blob (the centre and its largest axis, each axis's direction over its
   length and the length, the padded box's half sizes) and its group (none for an empty cluster). A degenerate axis
   (collinear or coplanar atoms) completes the frame orthonormally, on the CPU too (decision 10).
5. **The field** (decision 12): each unit's grid on the world lattice, laid out ahead (its slab of the stacked bricks,
   as the Gaussian batch's); per blob the bricks of its cells (its cell range as the CPU's, grown by two as `gd-mark`)
   flagged, scanned and given slots per segment (`writeSegmentSlots`, `ses-brick-segments`); per cell of a kept brick
   the sum over the blobs whose centres lie within the segment's largest pad (the clustering's centre bins) and the
   group of the largest (B's gather, decision 2); per segment a record of its kept and marked bricks, its blobs' cell
   range and largest pad.
6. **Extraction**: the compute marching cubes into the vertex arena at `exp(−smoothness)`, a segment per unit; the
   merged arena surfaces, smoothing and picking as the Gaussian's (decision 3).

`emeans` (decision 11): per epoch the atoms' batches by a hash (as the CPU's), sorted by batch; per batch the
centres binned, the batch's atoms assigned, counted and sorted by cluster, and a workgroup a cluster updates its
running average from their mean (sorted by index, a fixed reduction); after the last epoch the atoms grouped by their
clusters as a Lloyd pass does.

## Decisions

1. **After `blob-emeans`**: its CPU code is the baseline and the reference the GPU's must agree with; B and C touch
   its core code.
2. **B gathers over per-brick lists**, not the Gaussian's scatter with fixed-point atomics: a blob covers 10³-10⁵
   cells (a thread a blob unbalanced, an atom's footprint is a few hundred), and the group of the largest would need a
   second pass. Gathered, a cell's sum and group are exact and deterministic.
3. **The Gaussian batches' bricks, records and extraction** (`GaussianDensityBricks`' shape): the merged arena
   surfaces, smoothing and picking reused, not a third layout.
4. **Tolerance as the molecular surface's**: the GPU's `exp` against the CPU's `fasterExp`; the triangles within 1 % of
   the CPU's, a group for every vertex.
5. **C** (step 2): the gain is in the grouping and fits (3j3q as one grid nearly all of its build, interactive changes
   of `blobSize` and `smoothness` with it); B alone gains the fill and marching cubes, about a sixth of the NPC's.
6. **Reductions by sorting, not float atomics**: the atoms sorted by their bin or cluster (counting sort), a workgroup a
   cluster summing in order: deterministic, no fixed-point scale to choose (blobs of 10-10⁴ atoms).
7. **Kernels bundled only where used**: the blob kernels' WGSL in the GPU blob module (`KernelCode`'s `sources`, or
   registered by that module), not in the built-in table (`gl/webgpu/shader/kernels.ts`, imported by every WebGPU
   context); the other surfaces' kernels moved the same way (step 3.1): the Gaussian density's (`gd-*`) to
   `gl/compute/gaussian-density.ts`, the molecular surface's (`ses-*`) to `gl/compute/molecular-surface.ts`, the
   compute marching cubes' (`mc-*`, of every GPU isosurface) to `gl/compute/marching-cubes/compute.ts`. An app without
   a GPU surface bundles none of them. Why: each feature's kernels add to every bundle today.
8. **The clusters equal the CPU's** but for atoms within 1e-4 Å of a tie (the GPU's distances in f32, the CPU's in
   f64); the surfaces within 1 % (decision 4).
9. **No reseeding of empty clusters**, on the CPU too (`kMeans3D`'s `reseedEmpty` off for blobs; the palettes keep
   it): the CPU's reseed takes the globally farthest atoms (a top-E selection, a sort on the GPU), for little. Grid
   seeds empty few clusters (3j3q, 4v6x, 1m4x: none at `blobSize` 30, under 0.05 % from 8, 0.6 % at 4), and without
   reseeding the mean squared distance to the centres is under 0.1 % higher from 8, 0.7-1.6 % at 4 (a Lloyd pass more
   gains about 10 %).
10. **Degenerate ellipsoid axes complete the frame orthonormally** (`fitEllipsoidBlobFromGroup`): the CPU took a
    fixed world axis for an axis of no extent (two atoms, a planar group), not orthogonal to the others, so the blob
    was sheared; the degenerate axes share the mean radius, so any orthonormal completion gives the same shape and
    the GPU's eigenvectors need not match the CPU's. The fits agree within 5e-3 Å: a near-zero eigenvalue's f32
    noise (both sides) is about 2e-3 Å after its square root.
11. **`emeans` with 8 batches an epoch, on the GPU and the CPU** (step 3.5): the paper's case for GPUs is large
    batches (a batch costs about a Lloyd pass whatever its size: dispatches and the centres' work); `eMeans3D`'s 32
    made an epoch 6-24 Lloyd passes. The blob surface takes 8 (`BlobEMeansBatches`), no revival
    (`reviveFraction` 0: under 0.1 % from `blobSize` 8, 0.6-1.5 % at 4, as decision 9), batches drawn by a hash of
    the atom's place, the epoch and the seed (core's `eMeansBatch`, the same in WGSL), not clamped to the atom count.
    Measured as one grid (3j3q, 4v6x, 1m4x), in mean squared distance to the centres: two epochs of 8 batches match
    about 8 Lloyd passes at `blobSize` 30 and 10 at 8, three better than Lloyd run to convergence at 8 (32 batches:
    18 and 3 at two). On Dawn an epoch costs 4-5 Lloyd passes on 3j3q (5 ms at 30, 11 ms at 8), 5-9 on 4v6x (2.4-2.8
    ms), about 2 ms on 1m4x (bound by its dispatches): at the same quality 0.8-1.2× Lloyd's time on 3j3q, 1.7-2.5×
    on 4v6x, 0.2-0.4× at three epochs at 8. The CPU's two epochs take 0.8-1.8 s on 3j3q.
12. **The grid laid out ahead, on the world lattice, nothing read back first** (step 3.6): the blobs' boxes are
    known only on the GPU, and a readback before the field costs a frame's latency on every change (a trajectory's
    every frame). So the grid's points are on the world lattice of the resolution (`getBlobGridLayout`, the CPU's
    too: a grid that grows keeps its points, the CPU's field a part of the GPU's), and a unit's grid is its atoms'
    box padded by a bound of a blob's pad at first (about 6 `blobSize` and the radii), then by the padding its last
    record showed (read with the extraction's, after it, as the Gaussian batch's), so a grid holds what it needs and
    not much more. A unit whose blobs' cell range leaves its grid, or whose slots fall short, is extracted again with
    the grid its record asks for (as the Gaussian batch's short units). The arena's vertices are quantized in the
    unit's grid box: a padded box only coarsens them (16 bits, about 0.025 Å on 3j3q).
13. **The bounding sphere by the atoms and props**, not the blobs or the grid, the same on the CPU and the GPU
    (`getBlobSurfaceBoundingSphere`): the unit's or structure's boundary sphere grown by the atoms' largest radius and
    `radiusOffset` times the reach of overlapping blobs (`min(2, sqrt(1 + ln 8 / smoothness))`: k blobs overlapping
    evenly put the surface at `q = 1 + ln k / smoothness`; at `radiusOffset` 10 and `blobSize` 8 without it, 8 Å past
    at `smoothness` 1), and by the larger of a cell and 0.2 `blobSize` (blobs of a few atoms overshoot them: two at ±L
    a semi-axis of √3 L). Measured over 7 k CPU surfaces (1crn to 4v6x and 3j3q, the methods and shapes, `blobSize` 4
    to 60, `smoothness` 1 to 3, fine and coarse grids): one past it, by 0.01 Å, and a 6000-atom ball at `radiusOffset`
    0 to 10 inside; a heuristic, logged in debug mode where a CPU surface leaves it. The GPU knows no blob before it
    draws (its grid's sphere was about 100 Å too large at `blobSize` 30), and the largest semi-axis on the atoms'
    sphere (the CPU's before) counted a unit of one blob twice.

## Alternatives

- **The CPU field into a 3d texture**, extracted by the dense texture marching cubes: simpler, but no arena (a
  texture and a mesh per unit), so not merged. Rejected for the many-unit case.

## Questions

None open (spherical harmonics: decided in step 9).

## Steps

1. **After `blob-emeans` is merged** (done): the props copy (`getReasonableResolution` in `getBlobDensityData`); the
   benchmarks again (`merging/*-blob-surface-*`), the build split by a CPU profile (Measured after `blob-emeans`).
2. **Decide** (done): C (decision 5).
3. **Build C**, each tested on Dawn against the CPU's:
   1. **Kernels where used** (decision 7, done): the `gd-*`, `ses-*` and `mc-*` kernels' WGSL registered by
      `gl/extend/{gaussian-density,molecular-surface,marching-cubes}.wgsl-programs.ts` (the way into the backend that
      neutral code may import), out of the built-in table: the Gaussian's and the molecular surface's imported by their
      compute modules, the marching cubes' by what extracts (`geo/geometry/texture-mesh/compute-isosurface.ts`: the vertex
      arenas, `marching-cubes/arena.ts` and `compute.ts`, are in every bundle, their stats and the updates' announced
      surfaces); the arena's vertex readers (`iso_vertex_wgsl`, `iso_local_index_wgsl`) the render programs share in
      `shader/chunks/iso-vertex.wgsl.ts`, apart from the kernels; the marching cubes' kernel declarations and
      `isComputeIsosurfaceSupported` in `marching-cubes/kernels.ts`, without WGSL, for what only asks (unsupported
      where nothing extracts: the surfaces' other paths). Checked by the slim bundle (`slim-exclusions.json`, GPU
      surface kernels: `pnpm check:workspace`). The blob kernels go the same way.
   2. **Grid seeds** (Design 2, done): `createBlobClustering` (`gl/compute/blob-surface.ts`, its WGSL registered by
      `gl/extend/blob-surface.wgsl-programs.ts`), units batched (a segment each, its grid as `GridLookup3D`'s: core's
      `getGridLookup3DLayout`); the cell's atoms ranked by an atomic, so a workgroup a bin sorts its atoms by index
      (bitonic, in place) before their mean: the bins, their atoms in the CPU's order and the means the same at every
      run. Tested on Dawn
      (`webgpu-blob-clustering.test.ts`): the bins and atoms equal `GridLookup3D`'s buckets, the means within 1e-3 Å of
      `clusterMeans` (f32), bins of more than a thousand atoms.
   3. **Lloyd passes** (Design 3, done): `createBlobClustering`'s `iterations` (the grid seeds its first part), four
      kernels more (`blob-centre-bin`, `blob-assign`, `blob-count`, `blob-ranges`), the seeds' scatter and reduction
      reused for the clusters. Tested on Dawn (`webgpu-blob-clustering.test.ts`): the assignment against
      `kMeans3DSync` without reseeding (decision 8), the groups' atoms and means, emptied clusters, the same at every
      run.
   4. **The fits** (Design 4, done): `BlobClustering.fit` (the `blob-fit` kernel, dispatched over the last run's
      clusters), core's `fitBlobs` exported for the comparison. Tested on Dawn (`webgpu-blob-clustering.test.ts`, the
      grid seeds and two Lloyd passes, radii by atom): each blob against `fitBlobs`, the centre within 1e-3 Å, the
      shape along each CPU axis and the padded box within 5e-3 Å (decision 10), the group equal or a tie within 1e-4 Å.
   5. **`emeans`** (done, decision 11): `run`'s `method` `emeans`, six kernels more (`blob-batch-key`,
      `blob-batch-args`, `blob-batch-assign`, `blob-batch-count`, `blob-batch-scatter`, `blob-batch-update`), the
      CPU's batches 8 and drawn by a hash. Tested on Dawn (`webgpu-blob-clustering.test.ts`, one and two epochs):
      the assignment against `eMeans3D` as the blob grouping runs it (under 1e-3 of the atoms apart, a tie's flip
      moving its centres), the groups' means, the same at every run.
   6. **The field and extraction** (Design 5, 6):
      1. **The field** (done, decision 12): `BlobClustering.field` (three kernels: `blob-field-mark`,
         `blob-field-fill`, `blob-field-records`; the Gaussian batch's bricks, `BlobDensityBricks`), the CPU's grid on
         the world lattice. Tested on Dawn (`webgpu-blob-clustering.test.ts`, a padded layout and then the one its
         records ask for): per cell the GPU blobs' sum within 1e-6 and the group of the largest, the cells two away
         from any with a value kept, every marked brick kept, `computeBlobSurface`'s cells on the same lattice and in
         kept bricks.
      2. **Extraction** (done): `StructureBlobSurfaceTextureMeshVisual` (`createStructureBlobSurfaceTextureMesh`,
         `computeArenaBlobSurface` in `repr/structure/visual/util/blob-surface-gpu.ts`): a context's clustering shared,
         one surface at a time; the field's groups the visual's (`blob-field-groups`: the atoms' ids where not their
         places); the grid of the geometry's last record, the surface extracted again where its blobs left the grid or
         its bricks fell short (decision 12). Tested on Dawn (`webgpu-blob-surface.test.ts`, 1cbs at `blobSize` 8:
         `grid`, `clustering`, `emeans`, a trace): the triangles within 1 % of the CPU mesh's (0.1-0.3 % apart), the
         vertices 0.014 cells from the CPU's on average and within a cell, the groups the CPU's but at ties; extracted
         again into its geometry, and past its grid (moved). The atoms (positions, radii, ids) kept in the geometry's
         meta for the structure, size theme and atom filters they were gathered of, released with it: a change of the
         blobs' props the GPU's work alone (tested: kept across `smoothness` and `blobSize`, gathered again for a moved
         structure and for `traceOnly`). The bricks' slots up to the device's storage buffer limit (Dawn: 2 GB, 524,288
         bricks), the field's buffers scratch (released when idle): nearly every marked brick holds the surface (3j3q
         at `blobSize` 8, about 150 triangles a marked brick), so keeping only those straddling the level would gain
         little; a grid past the limit is drawn incomplete until the CPU takes it (step 7). 3j3q as one grid (2.44 M atoms):
         at `blobSize` 30 the triangles 0.1-0.2 % fewer than the CPU's, the clustering, fits and field 27-50 ms on Dawn,
         a first surface about 0.4 s (nearly all the atoms gathered on the CPU, `getStructureConformationAndRadius`, the
         CPU path's too), a change of the blobs' props 47-80 ms; at `blobSize` 8 (46,905 marked bricks) 0.13 % fewer
         triangles than the CPU's, 171-423 ms.
      3. **Batched units** (done): `BlobSurfaceTextureMeshVisual` (`createBlobSurfaceTextureMesh`, `batched`: a
         window's units in a compute batch, as the Gaussian's), its units' surfaces stacked: those of the same props a
         segment each of one clustering, fit and field, their grids stacked along z (a unit's slab its grid's bricks,
         split where a stack passes 16,384 cells along z, the bricks' limit or the device's slots), extracted together;
         each unit's grid from its record, a unit past its grid or short of slots extracted again alone (decision 12).
         A unit's surface of its model's coordinates (its instances the structure's transforms), its atoms kept as the
         structure visual's; a unit of no atoms (`traceOnly`, a ligand) an empty geometry. Tested on Dawn
         (`webgpu-blob-surface.test.ts`, three chains of 450-1200 atoms): each unit as the CPU's unit surface and as
         alone, in one stack (fewer submits), a trace's atoms mapped to the unit's elements, again into their
         geometries, and a chain spread past its grid. The NPC measured with the selection (step 7).
   7. **Selection** (done): `BlobSurfaceVisual`, `StructureBlobSurfaceVisual` (`selectVisual`, the blob representation's
      mesh visuals; `getBlobSurfaceGpuFallbackReason`, logged as the Gaussian's): the CPU's for `tryUseGpu` off, no
      graphics or compute kernels, spherical harmonics, `includeParent`; a first grid past the bricks' flags or the
      device's slots (its box padded by a bound of the blobs' reach, radii up to 3 Å), or its clustering's buffers past
      a storage buffer (`getBlobClusteringBytes`: the atoms, the cells, the blobs of the shape); a surface found past
      the limits computing it (its gathered radii, a stack) marked unfit and recreated as the CPU's by its
      representation (`BlobSurfaceGpuLimitError`), at its element count or more; a surface of fewer than 5 k
      atoms unless its units are batched (`isBatchedSurfaceScale`): on Dawn 1cbs (1.2 k atoms) 4.3 ms on the CPU, 4.6 ms
      on the GPU with its wait; balls of 1.5 k and 5 k atoms 6 and 14 ms on the CPU, the GPU path's CPU work 3-9 ms
      (most the atoms gathered) and its GPU's 25-35 ms besides; by the atoms, the padded grid's cells far more than a
      surface's. Tested on Dawn (`webgpu-blob-surface.test.ts`): the reasons, the representation's units visual on the
      GPU where chosen. Visual cases (`geometry/texture-mesh/blob-surface-gpu`: a ball of 12 k atoms, units of 6 k;
      `-structure`: of 6 k; the GPU's against WebGL's CPU surface). The benchmarks (`merging/*-blob-surface-*`,
      WebGPU, Chrome, the paths as chosen against `-cpu`): 3j3q a unit each 283 ms against 631 ms; as one structure
      230 ms against 851 ms, its `blobSize` changed per frame (30, 26: `-blob-size`) 136 ms against 697 ms; the NPC
      2.74 s against 2.76 s (its units small and past the batched scale: all on the CPU, as the Gaussian's).
8. **Needs across props** (done): a geometry keeps the needs of its last 4 props in Å (`blob-surface-gpu.ts`,
   `getNeeds`): its props' own where kept (a slider going back and forth), else the last props' grown by the change of
   the reach bound (`2 · (1.5 · blobSize + radiusOffset)`, never shrunk), the marked bricks scaled by the grown range's
   area and the resolution; the margin and headroom as before, a grid short extracted again by its record. Tested on
   Dawn (1cbs, `blobSize` 8 to 10 and radii 4 Å larger): the derived grid in one pass, under half the padded one; back
   at 8 its own grid; a smaller `blobSize` in one pass (mutations of the growth, the own needs and the needs caught).
   Measured (WebGPU, Chrome, back to back): `-blob-size` 87 ms against 86 ms before, a `smoothness` change at the same
   grid 80 ms: 3j3q's grid at 20 Å is coarse, its padding cheap; the gain is the small surfaces' (1cbs: a grid a third
   of the padded one).
9. **Spherical harmonics**, profiled (Chrome, degree 6, the profile's shares; setup unprofiled 3j3q a unit each 4.2 s,
   the NPC 22.8 s against 2.76 s for ellipsoids): 3j3q the fits' normal matrix 30 %, their Cholesky solve 8 %, the basis
   values 8 %, the radius tables 20 %, the fill 10 %, marching cubes 11 %; the NPC the normal matrix 4 %, the solve
   13 %, the basis 3 %, the tables 35 %, the fill 17 %, marching cubes 14 %, garbage collection 8 %. The per-blob costs
   rule the NPC: a table of 43 × 84 entries a blob whatever its size (a small blob's few hundred cells), its cos and sin
   table and scratch per call, the solve's factor per call. The NPC's units, small, are the CPU's for ellipsoids too
   (past the batched scale): a GPU path does not reach them. Decided: (D) first, the CPU's per-blob costs, done: a
   blob's table sized by its reach in cells (a row a cell along its widest arc, at least `2L + 1` rows, at most
   `6(L + 1)` as before, its columns twice its rows), the tables' columns (`cos`, `sin` of `m phi`) kept by size, the
   fits' and tables' scratch reused, and a regularized fit of fewer samples than terms solved in the samples' space
   (`(Phi D^-1 Phi^T + I) y = r`, `D^-1 Phi^T y`: the normal equations' coefficients up to round-off, an n × n solve for
   the 49 × 49; the NPC's groups about 4 atoms). Measured (setup, back to back): the NPC 21.8 s to 12.7 s (the tables)
   to 10.1 s (the solve), 3j3q a unit each 4.15 s to 2.92 s; the NPC's profile now the field 9.0 s (its tables 3.4 s),
   marching cubes 6.3 s, garbage collection 3.3 s, the fits 1.4 s (from 9.6 s). The field against the tables of before
   (a 3000-atom chain, degree 6, `blobSize` 20 and 8 at 1 Å, 4 at 0.5 Å): at most 0.046 apart, at most 67 cells of 94 k
   inside crossing the iso level. Then (A), done: the fits on the GPU (`blob-fit-sh`, a workgroup a blob: the samples'
   terms a tile of 32 at a time in workgroup memory, the normal equations' triangle and right-hand side a few entries a
   thread, the regularized Cholesky in place, a column at a time over the threads), up to degree 6 (its triangle within
   a workgroup's 16 KB; past it, or unregularized, the CPU's: their SVD); later the device's degree
   (`getBlobShMaxDegree`, the layout in `compute/blob-sh-layout.ts`): kernels compiled per degree past 6 up to the
   params' 12, registered with the others, compiled on first use (1cbs at degree 8 as the CPU's, on Dawn); the coefficients after the blob's five `vec4`
   (the fill's eight storage buffers taken), the fill's radius from them per cell (the terms by the powers of
   `(x + i y) / r`: no angles; the CPU's a table), nothing read back. Tested on Dawn: the fits against `fitBlobs` (their
   radii within 4e-3 of the largest: the CPU's sample azimuths by `fastAtan2`, 1e-3 apart at every degree), the field
   against its coefficients' in f64 (within 1e-4), 1cbs's surfaces as the CPU's (degree 6 grid, degree 4 clustering: the
   groups within 0.95, ties of two blobs' densities), mutations of the bands, the Legendre sign, the azimuth's
   recurrence, the stride, the cutoff and the coefficients' offset caught; visual case `blob-surface-gpu-sh6`. Measured
   (setup): 3j3q a unit each 2.92 s on the CPU, 0.37 s on the GPU (ellipsoids 285 ms); the NPC on the CPU (its units
   small), 10.1 to 11.5 s.

## Not in scope

- The wireframe (CPU, as the other surfaces').
- The particles' sites target (`computePositionBlobSurface`): after step 3, by the same visual where it fits.
- The other built-in kernels moved into their features' modules (culling, the sphere raster, the color smoothing
  and layer sampling, the scans), so that a bundle holds only the kernels it uses: as the surfaces' (decision
  7); a plan of its own.
