## Graphics: blob surface clustering

- Blob surfaces' `clustering` no longer reseeds clusters that a pass leaves empty (they keep their centre and make no
  blob), as the GPU's passes compute them: under 0.1% more mean squared atom-to-centre distance from `blobSize` 8,
  where clusters seldom empty (none at the default 30), 0.7–1.6% at 4 (3j3q, 4v6x, 1m4x)
- Ellipsoid blobs of collinear or coplanar atoms (two atoms, a flat group) are no longer sheared: an axis of no extent
  completes the frame orthonormally instead of taking a fixed world axis
- Blob surfaces' `emeans` takes 8 batches an epoch (was 32) and no longer revives empty clusters, as the GPU computes
  it: two epochs about as good as 8 Lloyd passes at `blobSize` 30 (32 batches: 18), 10 at 8 (32 batches: 3), three
  at 8 better than Lloyd run to convergence
- `eMeans3D` draws its batches by a hash of each point's place, the epoch and the seed (`eMeansBatch`, also on the
  GPU), and no longer clamps `batches` to the point count; `pcgHash` added to `hash-functions`
- `kMeans3D` and `kMeans3DSync` take `reseedEmpty` (default `true`, the color palettes' clustering)
- Blob surfaces' grid has its points on the world lattice of the resolution (`getBlobGridLayout`), so a structure that
  moves or grows keeps its grid's points (its mesh shifts by less than a cell against before)
- Blob surfaces (ellipsoids, and spherical harmonics up to degree 6) on the GPU with WebGPU: the grouping, fits, field
  and marching cubes in compute kernels, nothing read back before the surface is drawn; a unit each batched with the
  others of a window, or the structure's as one surface. Chosen where supported (`tryUseGpu`, on by default) for
  surfaces of 5 k atoms or more, or units at the batched scale (32 to 10 k symmetry groups); spherical harmonics past
  degree 6 or unregularized, `includeParent` and grids past the device's storage stay on the CPU. 3j3q a unit each:
  631 → 283 ms; as one surface: 851 → 230 ms, a change of `blobSize` 697 → 136 ms; spherical harmonics of degree 6, 3j3q
  a unit each: 2.92 → 0.37 s
- Spherical-harmonics blob surfaces on the CPU faster: each blob's radius table sized by its reach in cells, a fit of
  fewer atoms than terms solved in the atoms' space (the same coefficients). Degree 6: the NPC 21.8 → 10.1 s, 3j3q a
  unit each 4.15 → 2.92 s
