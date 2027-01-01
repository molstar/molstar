## Graphics

- Particle lists with volumes as targets have levels of detail as those with structures: isosurfaces of coarser grids by
  each copy's size on screen, one octahedron for a far one. With WebGPU they are made on the GPU as a view comes near,
  else on the CPU. Options in the target representation's `volume` props: `lodTolerance` (4, 0 for none),
  `lodFarPixels`, `lodFade`, `isosurfaceLodMemory`, `lodNearMemory`, `tryUseGpu`
- Dots of large volume targets thin to about 700 a copy far away, not to every 343rd
- Volume targets are drawn by the page store, where their list is
- Direct volumes have levels of detail: seen small, rays read the opacity averaged over the cells a pixel covers, which
  leaves far less speckle and moiré of noisy ones. Made on the GPU, again with the transfer function. Option
  `lodTolerance` (1 pixel, 0 for none)
- Isosurfaces of volumes have levels of detail: option `lodTolerance`, the pixels a coarser grid's surface may be off
  (0, none, by default)
- Dots of volumes with levels of detail (`lodPixelSize`) cover as much far away as near, also where they are apart
- Large direct volumes are drawn from their first frame, by a coarse grid until theirs is filled
- [5.x] An isosurface made on the CPU is no longer cut off at the edge of the view after its iso value made it larger:
  it was culled by the bounds of the surface before
- [5.x] Direct volumes of a part of the unit cell, or of several, are as opaque as the same map of one cell, and are
  marched at the steps `stepsPerCell` asks for: their cells' size was taken from the whole unit cell
