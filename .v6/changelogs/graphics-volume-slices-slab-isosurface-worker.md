## Graphics: volume slices, a slab, half floats and an isosurface worker

- Volume slices: drawn from the volume's grid texture on the GPU (`tryUseGpu`, on by default; a periodic volume and a
  theme without a direct color take the image of texels), so moving the plane, the level or the slab rewrites no image
  (256³: 0.04–0.06 ms where the image took 6–48 ms). A grid's texture is one for every visual that draws it.
- Volume slices: `slab`, values aggregated about the plane (`mean`, `max`, `min`; `SlabAggregation`), by slices or by Å.
- Volume slices: each cell drawn whole and centred on its grid point in every mode; `nearest` draws, cuts and picks the
  nearest cell; overpaint and its kin by cell up to `MaxLayerEntries` cell-instances, by instance past it.
- Volume textures as half floats: converted a layer at a time (`toHalfFloatArray` in `@molstar/core/util/number-conversion`),
  256³ in 132–174 ms where it took 825–905.
- Core: `computeIsosurface`, an isosurface from a plain array, and `isosurface-worker` (`serveIsosurface` in a worker,
  `IsosurfaceClient` on the page, computing here when no worker serves); `transformPositionArray` and `transformDirectionArray` in
  `@molstar/core/math/linear-algebra/transform-array`; `Tensor.createWrapped`.
- App builds: `molstar.workers`, a worker's script built beside the app from the app's own options.
