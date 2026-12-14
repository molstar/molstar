## Core: geometry queries and keyed draws

- Add `keyedUniform` (`data/util/hash-functions`) and `Quat.fromKeyedUniform`: uniform random draws by a seed and a key,
  with no state.
- Add `SphereGrid` (`math/geometry/lookup3d/sphere-grid`): a grid of spheres that takes inserts, with overlap queries.
- Add `polylineLength`, `simplifyPolyline` and `resamplePolyline` (`math/geometry/polyline`), in 2D and 3D.
- Add `intersectMesh` and `MeshRayLookup` (`math/geometry/mesh-ray`): the nearest triangle a ray hits.
- Add `intersectDistanceField` (`math/geometry/distance-field-ray`): where a ray first crosses a sampled distance grid.
