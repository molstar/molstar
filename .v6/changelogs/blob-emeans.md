## Graphics: blob surface clustering

- Fix: blob surfaces' `clustering` assigns each atom to its nearest cluster centre. It took the nearest centre in the
  first non-empty grid cell within `blobSize / 3`, and none beyond, so most atoms stayed in their grid bin: 2 iterations
  were 34–49% above the best clustering (mean squared atom-to-centre distance), 1 now is 18–29%
- The `clustering` default is 1 iteration (was 2), and the nearest centre is found by a grid scan of its own (same
  clusters, 1.4–2.2× faster blob surfaces with `clustering` or `emeans`), started from the atom's previous centre, with
  the atoms read without `OrderedSet.getAt` (a further 1.16–1.44× at 1M atoms). 1M atoms, blobSize 30, whole blob
  surface at the default: 1.26–1.38 → 0.73–0.76 s, then 0.60 → 0.47 s in a second run
- `PrincipalAxes.calculateMomentsAxes` accumulates the covariance directly instead of through `Matrix` copies (the same
  axes, to the bit): 1.7× on 6 points (ring normals), 2.5× on 50, 6× on 100k (loci principal axes, camera orientation);
  `PrincipalAxes.momentsAxesOfCovariance` takes a covariance accumulated by the caller. The blob ellipsoid fit uses it,
  reading each group through its indices: `grid` blob surfaces 1.8–2.4× faster, `clustering` (default) 1.2–1.6×,
  `emeans` 1.2–1.3×; 1M atoms at the default: 0.47 → 0.30–0.32 s
- Spherical-harmonics blob surfaces 2.1–3.5× faster, same field: the radius table is built separably (O(L) an entry,
  was O(L²)), and the density fill visits only voxels within the cutoff times the table's largest radius (about a sixth
  of the padded box; ~3% of it was inside). 1M atoms, `grid`, degree 2: 1.82 → 0.63 s; `emeans`, degree 6: 7.3 → 3.2 s
- The spherical-harmonics fit builds its normal matrix as dot products over the samples, four entries a load (same
  coefficients): degree 4–6 blob surfaces a further 1.2–1.3×; 1M atoms, `emeans`, degree 6: 3.4 → 2.6 s
- The ellipsoid density fill scans each row only between the roots of its ellipsoid quadratic (same field): `grid` blob
  surfaces 1.2–1.3× faster
- `emeans` blob method (`epochs`, default 2): mini-batch e-means (arXiv 2611.09501), within 1–3% of the best
  clustering in 2 passes, where k-means takes 5 iterations to be 5–7% above it; an epoch costs about 1.3× an iteration
  (1M atoms, whole blob surface: 1.12–1.23 s)
- Fix generated distinct color palettes (`distinctColors`, "Generate Distinct") repeating colors from about 30 colors
  on: the clustering is plain k-means over the samples (`kMeans3DSync`); palettes of 2–8, 11 and 12 colors change
  little, larger ones change (also in the root `CHANGELOG.md`, a 5.x fix)
- Core: `kMeans3D`, `kMeans3DSync` and `eMeans3D` (`math/geometry/kmeans`), the blob surface's clustering on any points
  from given seed centres; `NearestGrid3D` (`math/geometry/lookup3d/nearest-grid`), exact nearest-point queries over a small set of
  points that moves often, with an optional starting guess; `clusterMeans`, seed centres from a binning;
  `bucketsByLabel` (`data/util/buckets`), a counting sort of indices by dense integer label
