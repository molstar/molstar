## Graphics

- [Breaking] The molecular surface (SES) field is exact: the circle pass finds each circle's exposed arcs and the
  exposed SAS intersection points from the angular intervals its neighbours cover (Quan & Stamm, JCP 2016), instead of
  testing `probePositions` samples a circle. Concave regions no longer bulge (with 36 samples: up to 0.3 Å, 0.3–0.6 %
  of the voxels near the surface off by more than 0.1 Å) and short exposed arcs no longer lose their probe positions
  (crevices filled). `probePositions` is removed from `MolecularSurfaceCalculationParams`, the molecular surface
  representation's params and `QualityProps`; stored values are ignored. About as fast on the CPU as the sampled field
  at 36 samples (7qpd, resolution 0.5: 1.2 s, the sampled field about 1.4 s, estimated): the circles found first, the
  faces of buried atoms skipped, the voxels written only where an arc or a point can be a voxel's nearest
- The molecular surface is computed with compute kernels on WebGPU: the exact field (`computeMolecularSurfaceField`) and
  its isosurface by the compute marching cubes, the same triangles as on the CPU. `tryUseGpu` (default on) in the
  molecular surface params; WebGL, `includeParent`, `floodfill`, and small units stay on the CPU; any probe radius computes on the GPU.
  7qpd, resolution 0.5: 1.2 s → 21 ms; resolution 1: 746 → 17 ms; 1cbs: 123 → 10 ms (the exact field on the CPU
  against WebGPU; Chrome on an RTX 4070 Ti, field and marching cubes). Playing a trajectory recomputes it per frame: a 10 k atom
  globule at resolution 0.5 in 18 ms a frame (nothing read back before the surface is drawn). The field is kept only in bricks of 8³ cells along the surface, where
  the marching cubes read: 7qpd at resolution 0.25 in about 400 MiB of GPU memory instead of 2.5 GB, a quarter of the
  memory at 0.5
- The CPU molecular surface (WebGL, small units, and what the GPU can't compute) keeps its field only in bricks of 8³
  cells along the surface (`calcMolecularSurface`'s `bricks` option, `FieldBricks`), its marching cubes visiting only
  those (`MarchingCubesParams` `bricks`): 7qpd at resolution 0.25 in 178 MiB instead of 836 MiB, the marching cubes
  1.06 → 0.65 s; the same mesh. A floodfilled surface keeps the whole field
- The molecular surface, Gaussian surface and volume isosurface wireframes are computed on WebGPU as their surfaces
  are: the field, density or volume values on the GPU, the lines by the compute marching cubes (the same lines as on
  the CPU), drawn from the GPU's memory. `tryUseGpu` (default on) in the wireframe params; they fall back to the CPU
  where their surfaces do, and with WebGL. 7qpd's molecular surface wireframe at resolution 0.5: 1.3 s → 12 ms; a
  trajectory frame of a 10 k atom globule: 903 → 11 ms (Chrome on an RTX 4070 Ti)
- Fix the CPU and WebGL marching cubes giving a vertex the id of its edge's lower end instead of the nearer one, as the
  compute marching cubes do: the groups of the surfaces and wireframes now change halfway between grid points, the same
  on every backend
- Fix auto quality's resolution of sparse structures: the resolution clamped by the structure's volume (its cell, or
  its boundary) now takes at most the volume its elements fill densely, so a simulation box of molecules with its
  solvent removed is no longer drawn at the coarsest resolution (an NPC of 525 k beads in a box of 2022 Å: 20 Å → 3 Å,
  its `lower` quality's); the cell or boundary volume is looked up only where that bound could clamp.
