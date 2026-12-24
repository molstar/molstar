# Plan: follow-ups from the review of the GPU surfaces

## Status

- **Current**: all done. From the review of the GPU surfaces (the exact molecular surface, sparse band grids,
  isosurface wireframes, blob surfaces on WebGPU), after the merge: no wrong geometry or holes found; failure handling,
  memory and CPU performance. Each item was checked against the code; corrections to the review are noted. Paths are
  relative to `packages/graphics/src` unless they start with `packages/`.
- **1**: a field still incomplete after the extractions again reported on its own (`reportIncompleteSurface`'s
  `inputIncomplete`), no unfit marking (the next update sizes the field by its needs).
- **2**: a representation checks its visuals' choice again once an update settles or fails (`selectVisual`),
  recreating a visual once as the other variant; `gpuUnfit` keeps the element count that failed.
- **3**: the margin's atom radius and `radiusOffset` times `min(2, sqrt(1 + ln 8 / smoothness))`; a 6000-atom ball at
  `blobSize` 8 to 30, `radiusOffset` 0 to 10, `smoothness` 1 to 3 inside by 0.85 Å or more.
- **4**: the clustering's buffers released once idle (`ScratchIdleMs`), a fallback reason and the stacks' chunks by
  their size (`getBlobClusteringBytes`), the first grid checked again with the gathered radii, a surface past the
  limits marked unfit (`BlobSurfaceGpuLimitError`) and recreated as the CPU's.
- **5**: the GPU field skips a blob with a zero semi-axis (ellipsoids: the CPU's triangles exactly) or a zero radius
  (spherical harmonics). Spherical harmonics of radii 0 a few triangles apart from the CPU's (1cbs: 3068 against
  3000): the CPU's radius table (`buildRadiusLUT`, rows by the blob's reach in cells, 9 at the smallest), not the GPU
  (its radius from the coefficients per cell): the table at 30 rows 3056, at 120 and 480 3060, the rest the CPU's
  `fastAcos` / `fastAtan2`; radii near the `1e-3` clamp make `q` steep. Kept: the table's size is the CPU's speed.
- **6**: a units, complex or particles visual disposes a geometry made after its `destroy`;
  `UnitsRepresentation.destroy` during an update destroys the visuals it places afterwards and ends it before merging
  again; a merged visual destroyed during its update resets once the update ends (its segments then the update's, each
  disposed once). Tested by geometries held past the destroy, per group and merged.
- **7**: the covered intervals merged as they are found (`insertSegment`: a sorted insert, merged with its
  neighbours), not sorted and folded per circle; the arcs' and points' indices in `Int32Array`s, their angles and
  directions kept in f64 (32 and 40 B, was 48 and 64; f32 angles would change the field). The field bit-identical. A
  20k-atom globule (ms, the sampled field at 36 / the exact before / now): probe 1.4 at 8: 986 / 1282 / 1187; at 3:
  1123 / 1506 / 1427; at 1.3: 1869 / 2144 / 2036; at 0.5: 3855 / 5198 / 5021; probe 0 at 1: 640 / 338 / 331; probe 5
  at 1: 17020 / 14313 / 12132. What remains at coarse resolutions is the circles' exact classification; at fine ones
  `scatterArc` (3.1 s at 0.5): the cost of the exact field. A field kept whole on the CPU (the Gaussian density, a
  floodfilled molecular surface) at most 1e8 cells (`getDenseFieldResolution`, at any quality, the grid's padding
  counted, a coarsened resolution logged in debug mode): a sparse structure's box at auto quality's resolution no longer
  takes GBs; the GPU Gaussian textures stay bounded by the device's limits.
- **8**: a plain unstrided field (floodfilled, a custom `get`) read through `get` directly again (`getRow`,
  `interpolate`), `value` / `load` for bricked fields only; a 160³ gyroid through a custom `get` (ms, the base / before
  / now): 200 / 248 / 205, with ids 199 / 255 / 211; a banded 10k-atom surface 368 / 364, the same mesh.
- **9**: the spherical-harmonics fit's sizes derived from its largest degree and workgroup size
  (`getBlobShFitLayout`; the same WGSL), a test of both bounds (degree 6: 14,572 B, degree 7 past 16,384); the blob
  surfaces in the changelog's id fix with 1 to 5; the merged changed slots' list not taken (not measured as a cost).
- **10**: the review of these follow-ups, all four notes answered: 2 and 3 changed, 1 and 4 in the plan.
- **After them, the spherical harmonics' degree from the device**: the fit's layout in a neutral module
  (`compute/blob-sh-layout.ts`), `getBlobShMaxDegree` from `ComputeContext.maxWorkgroupStorageSize` (8 in 32 KiB, 10
  in 48 KiB), kernels compiled per degree past 6 registered with the others (the default ones' WGSL unchanged); 1cbs
  at degree 8 as the CPU's on Dawn. Measured on Dawn (its adapter's 32 KiB: degree 8), 4v6x as one surface, after the
  first: ellipsoids and degree 2 about 3 ms, 4 15 ms, 6 45 ms, 7 85 ms, 8 160 ms (about twice a degree past 6); 3j3q
  as one surface: ellipsoids 35 ms, degree 2 50 ms, 4 93 ms, 6 345 ms, 8 past the device's brick slots (its blobs'
  reach larger: the CPU's then, by the limit error). Not taken: kernels compiled for each degree up to 6 (degree 2 and
  4 as fast as with the default ones, only their compiles added), a smaller tile for degree 9 in 32 KiB (twice degree
  8's time, its grids past the slots sooner).

## 1. An incomplete input field drawn silently

- **Now**: `compute-isosurface.ts` re-extracts while `missingPages > 0 || inputIncomplete`, at most
  `MaxReextractions = 2`, then reports `missingPages` alone. A field still short of a capacity (the batches' check
  readbacks: `molecular-surface-batch.ts`, `gaussian-surface-batch.ts`, `blob-surface-gpu.ts`) is drawn with gaps,
  without an `outOfMemory` message or a CPU fallback.
- **Change**: report when `missingPages > 0 || inputIncomplete`; `reportIncompleteSurface` says "field incomplete" for
  the latter (no byte count). The visual marks its target unfit, as a missing page does (item 2's marking).
- **Test**: `compute-isosurface.test.ts`, a stub extraction always `inputIncomplete`: the report fires (fake timers).

## 2. A molecular surface too large for the GPU stays empty

- **Now**: `molecular-surface-mesh.ts` (the first draw past the limits) draws empty bricks, calls `setGpuUnfit` and says
  the surface is computed on the CPU from its next update; nothing requests that update: the CPU path is taken only by
  `mustRecreate` in the next `createOrUpdateVisual` (`units-representation.ts`), on a change of props. `gpuUnfit` is a
  `WeakMap<owner, Set<key>>` that only grows; its key (hierarchy, `structure` or the unit's invariant id, probe,
  resolution) is the same for a smaller selection (auto quality takes the resolution from the root), so that stays on
  the CPU. The review's `lastNeeds.overflowed` / `bandTooLarge` do not stick: a change of selection rescales the needs
  and a recreated visual gets a fresh field key.
- **Change**: `createOrUpdateVisual` checks `mustRecreate` again after the update resolves and, when it turned true,
  recreates the visual once (the CPU path). `gpuUnfit` keeps the element count that failed (`Map<key, number>`); a
  target is unfit only at that count or more.
- **Test**: a representation test with a stub visual whose `mustRecreate` turns true after its first update: one
  recreate, no loop; a smaller selection of an unfit target goes to the GPU.

## 3. Blob surface bounding sphere too small at large offsets or low smoothness

- **Now**: `getBlobSurfaceBoundingSphere` grows the boundary sphere by `maxAtomRadius + radiusOffset +
  max(resolution, 0.2 · blobSize)`, without `smoothness`. Where k blobs overlap equally the isosurface sits at
  `sqrt(1 + ln k / smoothness)` times the semi-axis (at most 2, the cutoff `q ≤ 4`), and the semi-axes include
  `r + radiusOffset`. Measured (6000 atoms, grid, ellipsoids), vertices past the sphere: `blobSize` 8, offset 10: 8.0,
  5.4, 1.6 Å at smoothness 1, 1.5, 3; `blobSize` 30, offset 10: 4.6 Å at 1; offset 3: up to 1.6 Å at 1; offset 0:
  inside everywhere. Worse than the review says (it had `blobSize` 30 and offsets to 3 inside). Culled at screen edges.
- **Change**: `margin = f · (maxAtomRadius + radiusOffset) + max(resolution, 0.2 · blobSize)`, with
  `f = min(2, sqrt(1 + ln 8 / smoothness))`: bounds every measured case (`blobSize` 8, offset 10, smoothness 1:
  22.1 Å against 19.6), +0.9 Å at the defaults; still from the props alone, the same on CPU and GPU.
- **Open**: a true bound instead, `max_i(|c_i − C| + 2 a_i) + resolution` from the blobs' centres and largest
  semi-axes (CPU: in `computeBlobSurface`; GPU: from the field records' ranges, or the grid's vertex box). Sound, but
  known only after the fit (the GPU's after a readback), looser, and no longer one sphere for both. Recommended: the
  smoothness factor; the debug check stays and tells if it is passed.
- **Test**: `blob-surface-bounds.test.ts`, 2000 atoms, grid, `blobSize` 8, offset 10, smoothness 1 and 1.5 (quick).

## 4. Blob GPU buffers and limits

- **Buffers kept**: `createBlobClustering`'s `buffer()` (`gl/compute/blob-surface.ts`) and `upload()`
  (`blob-surface-gpu.ts`) only grow, held in `getShared`'s WeakMap per compute context; `destroy()` is never called.
  About 40 B an atom plus 80–288 B a group, until the context goes. Change: through `getScratchBuffer` (`blob
  clustering …` keys), released after the idle delay as the other surfaces' scratch. Test: fake timers, the context's
  storage bytes drop after `IdleMs`.
- **Unchecked sizes**: `maxGroupCount = min(Σ cells, Σ atoms)` sizes `blobs` (80 B a group for ellipsoids, 288 B at
  degree 6); only the field's bricks are checked against `maxStorageBufferSize`, and `chunkStacks` chunks by z, bricks
  and slots, not atoms. The device takes the adapter's limits (2–4 GB usually, not the 128 MiB default the review
  assumed), so this hits core limits, weak adapters, or degree 6 on large batches (2.4M groups: 690 MB), as a
  validation error, not a fallback. Change: a fallback reason bounding the clustering's buffers
  (`min(cells, atoms) · getBlobVec4s(degree) · 16`, `cells · 4`) against the limits, and `chunkStacks` by the same.
  Test: a stub context with a small `maxStorageBufferSize` gives the reason.
- **The limits' throws**: `blob-surface-gpu.ts` throws `blob surface grid exceeds the GPU limits` (and two more nearby)
  with no catch: the visual fails. The fit check (`blob-surface-mesh.ts`) assumes `MaxRadiusBound = 3`; the real radius
  is known after gathering, and `chunkStacks` pushes a first entry even past the limits. In practice larger beads
  more often cap a capacity (drawn incomplete, item 1) than throw. Change: `computeGathered` re-checks the fit with
  the atoms' `maxRadius`; past it, the batch is computed on the CPU instead of thrown. Test: beads of radius 10 with
  small stub limits give the CPU's surface.

## 5. Zero semi-axes in the GPU blob field

- **Now**: reachable (the uniform size and `radiusOffset` have min 0; uncertainty and particle size can be 0). The GPU
  fit divides by a zero axis for one-atom, collinear or coplanar groups; `qd` is NaN, `if (qd > 4.0)` lets it through
  (`blob-surface.wgsl.ts`), the field sum turns NaN. The CPU's `q <= cutoffSq` skips such a blob.
- **Change**: `if (!(qd <= 4.0)) continue`, as the CPU's test.
- **Test**: Dawn, uniform size 0, offset 0, a few atoms: a finite field, the CPU's vertex count.

## 6. A visual destroyed while its geometry computes

- **Now**: `UnitsVisual.destroy` disposes the current geometry only; a pending `withPreparedGeometry(...).then(update)`
  (`visual.ts`) still runs after it, and nothing disposes the new geometry: an `ArenaSurface` keeps its pages. Only
  by a direct `repr.destroy()` or an aborted task (state transactions serialize updates and removals). The first
  extraction's missing `isCurrent` guard in `compute-isosurface.ts` is by design (it tells the first from later ones).
- **Change**: a `destroyed` flag in `UnitsVisual` and `ComplexVisual`; the update callback disposes a geometry that
  arrives after it.
- **Test**: destroy before the geometry resolves; the arena's page count returns to its value before.

## 7. Molecular surface on the CPU: time and memory

- **Coarse resolutions slower**: `projectCirclesRange` (`packages/core/src/math/geometry/molecular-surface.ts`) tests
  every circle pair, independent of resolution, as the sampled code did; per-circle early exits exist. The added cost
  is the interval folding and `writeCircles`; a per-atom skip is not cheap (burial is this pass's output). Review
  timings (20k atoms, resolution 8: 915 → 1416 ms; probe 0 at 1: 513 → 957 ms) not yet reproduced. Change: measure
  with `tests/src/benchmark/molecular-surface.ts` first; then profile the folding and `writeCircles` for that case.
- **Arc and point lists**: 6 and 8 Float64 each (48 and 64 B), doubling; peaks near 100 MB per 1M atoms at probe
  1.4 and 1 GB at probe 0. Writing per chunk does not fit (the bricks need all arcs and points first). Change: indices
  in `Int32Array`, `t0, span, dx, dy` in `Float32Array` (about 24 and 32 B). Test: the CPU field's tests hold.
- **Floodfill with auto quality**: the resolution clamp uses the atoms' dense volume, so for a sparse structure only
  `getReasonableResolution` (5e8 cells) bounds it; floodfill takes the dense path (two `Float32Array`s and a visited
  array: the NPC box at 3 Å about 2.7 GB). Change: on a dense path (floodfill on), clamp by the box volume as before,
  or a smaller `maxCells`. Check the CPU Gaussian density of a whole structure too. Test: `getFieldGrid` for a sparse
  box with floodfill.

## 8. Unstrided marching cubes

- **Now**: `getRow` calls `this.value()` per corner (branching on `bricked`) and `interpolate` goes through `load` /
  `loadId` (14 stores), for the bricked fields; plain unstrided fields (floodfilled, custom `get`) pay for it: 64–69
  against 46–56 ms (review, not reproduced). The strided path is unchanged.
- **Change**: the base's code for plain unstrided fields (a local `get`, direct calls), the `value` / `load` path for
  bricked ones only.
- **Test**: the marching-cubes tests; `tests/src/benchmark/marching-cubes.ts` before and after.

## 9. Small items

- **SH fit workgroup memory**: 14,572 of 16,384 B, `PerThread · 256 = 1280` against 1274 entries at degree 6;
  `MaxDegree`, `MaxTerms`, `MaxTriangle`, `PerThread` are hard-coded apart from `BlobShMaxDegree`. Change: derive them
  from it (`PerThread = ceil((T + K) / 256)`); a quick test of both bounds.
- **Changed-slot rescans**: `Scene.updateChangedMembers` puts unmerged changed slots back, so each frame rescans them
  (and makes the filter closure) until the marking or a commit takes them. Bounded and cheap. Change, if measured: a
  list of merged changed slots filled in `markChanged`.
- **Changelog**: the marching-cubes id fix also moves the group boundaries of blob surfaces (same marching cubes with
  an id field); `CHANGELOG.md` and the v6 entry name molecular and Gaussian surfaces only. Add blob surfaces.
- **Not taken**: f32 positions. The molecular surface's field alone (`computeAlone`, `computeMolecularSurfaceField`)
  takes the atoms' absolute positions and `uGridMin` in f32, where a batch's (`computeStacked`) are relative to the
  unit's grid: about 1e-4 Å at 1000 Å from the origin, a thousandth of the finest resolution. Not worth a copy of the
  positions.

## 10. The review of these follow-ups

- **An incomplete field drawn until something updates it**: the review asked for an update through the representation
  (`selectVisual`'s route) once the needs are recorded, and the message only when that pass is incomplete too. Not
  taken: the extractions again are those passes. Each runs the field again (the `extract` of `computeArenaIsosurface`:
  `computeBatchedMolecularSurface`, `computeBatchedGaussianSurface`, the blob surface's request) with the capacities
  the last one recorded (`lastNeeds`, a short capacity's needs scaled by how short it was), at the same props; an update
  would be a third. A field still incomplete after two is one whose needs pass what the device gives (a band beyond a
  storage buffer, the batch's slots), where a coarser resolution is the answer the message gives.
- **The dense-field cap**: at any quality kept (a fine explicit resolution of a sparse box takes the GBs too), logged
  in debug mode when it coarsens a resolution, once per resolution (`getDenseFieldResolution`), as the GPU fallbacks
  are. Its cells counted on the grid as the CPU fields pad it: twice the largest radius (with `radiusOffset`) for the
  Gaussian density, the largest radius for the molecular surface, and a cell; a thin box no longer passes 1e8. Test:
  a box within 1e8 cells only without its padding.
- **A reused geometry disposed twice**: idempotent today (`ArenaSurface.destroy`, `TextureMesh.destroy`, the textures').
  The builders' `dispose` (units, complex, particles visuals) documented as idempotent, with why.
- **The f32 positions note**: about the molecular surface's field alone, not the blob path; item 9's note corrected.

## Order

2, 3 and 4 first (an empty surface, culling, a visual that fails where the CPU would do), then 1 and 5 (small), 6,
then 7 and 8 (measure first), 9 any time. 1 and 2 share the unfit marking; 4's throws lean on 1's report.
