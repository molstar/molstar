## Graphics: levels of detail for meshes

- [Breaking] `PolymerTraceParams` and `PolymerTraceVisual` are exported by
  `@molstar/graphics/repr/structure/visual/polymer-trace` (were `.../visual/polymer-trace-mesh`'s): the visual is the
  mesh (`PolymerTraceMeshVisual`) or, with `tryUseGpu` on WebGPU, the tube drawn from the trace's control points.
- Cartoon: `lodTolerance` (pixels; 0, the default: off) draws a polymer trace at coarser levels of detail, each from
  the distance where it is off by at most that many pixels. 3j3q at the default segments, the whole of it turning
  (WebGPU): 5.5 ms → 0.7 ms a frame; a third more geometry memory.
- Cartoon: `lodOnDemand` (off by default; with `lodTolerance`) builds a polymer trace's coarsest level alone at first
  and the finer ones as a view wants them, a few milliseconds between frames. 3j3q at the default segments (WebGPU):
  the representation in 0.4 s instead of 4 s, 62 MB instead of 2.5 GB of geometry on the GPU at first.
- Cartoon: `lodMemory` (MiB, 128 by default; 0: all kept; with `lodOnDemand`) is the geometry kept for finer levels
  than the coarsest: over it, the levels no view drew for a while are let go, the longest unused first, and made
  again where wanted. 3j3q looked around from inside (WebGPU), about 160 MiB of finer levels kept: 6.8 M vertices
  held instead of 16.3 M.
- Cartoon: `tryUseGpu` (off by default, experimental; WebGPU, else the built mesh) draws a polymer's trace from a
  control point a residue, its surface made in the vertex stage: the helices', sheets' and nucleic strands' profiles,
  caps (round ones of tubular helices with `roundCap`), sheet arrows and tubular helices as the built trace's, wiggled
  as it is, with no mesh to build or hold. Its
  detail is its quality's, finer than the built trace's (`tubeLevel`, 0 to 4, with a custom quality), and with
  `lodTolerance` each chain, a long chain's pieces each, is at a level from it on by its distance, without a build.
  3j3q (WebGPU): the frame as the built trace's at the same segments, 20 MB instead of 1.8 GB of geometry on the
  GPU, made in 0.1 s instead of 4 s. A geometry export builds its surface (at a grid by the export's quality).
- Gaussian surface: `lodTolerance` (pixels; 0, the default: off) draws a unit's surface at coarser grids (from the
  quality's grid to 8 Å, four at most) from the distances where each is off by at most that many pixels (WebGPU).
  With the automatic quality the finest grid is 0.5 Å (where the structure's own is at least twice as coarse) and the coarsest the structure's own:
  a large structure is as fine close up as a small one.
  The coarsest grid is made of every unit, the finer ones of the units a view is near as it draws them, a coarser one
  in their place meanwhile; `lodMemory` (MiB, 256 by default; 0: all kept) is what is kept of them. 3j3q at 1 Å: the
  whole of it 0.47 ms instead of 4.4 ms a frame, from inside 1.4 ms instead of 2.0 ms, about 0.4 GB instead of
  2 GB of GPU buffers after looking half around from inside.
- Molecular surface: `lodTolerance` and `lodMemory`, as the Gaussian surface's (WebGPU). 3j3q at 1 Å: the whole of it
  0.42 ms instead of 3.6 ms a frame, about 0.4 GB instead of 1.9 GB of GPU buffers after looking half around from
  inside.
- Blob surface: `lodTolerance` and `lodMemory`, as the Gaussian surface's (WebGPU), its grids coarsened to the blobs'
  size. 3j3q at the defaults: the chains a view is near at a grid of 5.2 Å instead of 20 Å (round blobs where they
  were faceted), the frame as before, about 160 MB instead of 30 MB of GPU buffers.
- Particle targets drawn as blob surfaces: `lodTolerance` (in the targets' structure params, 4 by default; 0: off),
  a copy drawn at a coarser grid of its target's surface by its distance.
- Particle targets can be drawn as Gaussian surfaces (`type: 'gaussian-surface'` of the targets' structure params), with levels of detail by a copy's distance (`lodTolerance`) as the blob surface's.
- Particle targets as Gaussian surfaces: `tryUseGpu` (on by default, experimental) makes a target's surface on the GPU (WebGPU). With `lodTolerance` its levels of detail are surfaces of their own: a coarse grid (8 Å) for every target and finer ones (to 2 Å with the quality by size, else to the quality's grid, 1 Å at the finest) for the targets a view has a copy near, made as it draws them and let go over `lodMemory` (MiB of the finer levels kept, 256 by default).
- Particle targets with a structure can be drawn as cartoons (`type: 'cartoon'` of the targets' structure params; WebGPU, else spacefill): a target's polymer traces drawn from control points, a copy at a coarser grid by its distance with `lodTolerance`. Sites targets are drawn by the trace kept with their sites (`ParticleSites.trace`, a particle pack's `site.trace` block), spacefill without one. A cartoon target is drawn without the solid interior's caps. Meant as a near entry (the representation's `lod` range, another representation beyond it): far copies are not cheap enough for a model of hundreds of thousands of copies.
- Particle pack CLI: `--traces` writes the targets' polymer traces from mmCIF (the secondary structure the file's or computed); the mmCIF particle reader's `traces` option makes them.
- Canvas: `stats` (off by default; for development) shows frame times and the memory in use on screen. Struct\* has it as a device setting. The Viewer's and Struct\*'s pages turn it on with `stats=1` (`ViewerOptions.stats`, Struct\*'s `StructHostOptions.stats`).
- Particle targets can be drawn as molecular surfaces (`type: 'molecular-surface'` of the targets' structure params, with `probeRadius`): a target's surface made on the GPU with `tryUseGpu` (WebGPU, the default; else a mesh on the CPU), with levels of detail by a copy's distance (`lodTolerance`), the finer ones made as a view comes near a copy as the Gaussian surface's.
- Cartoon traces drawn from control points (WebGPU): with `lodTolerance` a far level after the grids, a chain drawn as strips across the view from every fourth residue to the next such, a pixel wide at least (`tubeLevel` 5 draws it alone).
- A particle target representation's levels of detail can be held by a host (`setLevelsHeld`): while held none is made, made again about a view or let go, and what is made draws on.
- A pick on a particle target drawn as a cartoon names the residue's trace atom (a point's group), as its spheres and surfaces name an atom.
- Particle targets drawn as a cartoon where the backend draws no tubes (WebGL2): the trace's mesh with levels of detail by a copy's distance, in place of spacefill.
- A view of particle tiles (pages that come and go) draws targets asked for as surfaces: as meshes made on the CPU with their levels of detail (`lodTolerance`), where they were not drawn; shape targets' meshes too, with the levels a host gave them.
- A view of particle tiles draws targets asked for as cartoons on WebGPU: their traces as tubes at the level of detail of a copy's distance, a target's chains of any length. `cartoonLodMemory` (MiB, 32 by default; 0: no limit) limits a cartoon target's shared indices: a target of more points is drawn from a coarser grid on. A particle target's surfaces keep their finer levels by `gaussianLodMemory` and `molecularLodMemory` (256 each), a type its own.
- A view of particle tiles draws targets of several kinds together (spheres, meshes, a cartoon's tubes), and cartoons of several qualities each at its own grid (`cartoonLodMemory` applies): an object a kind and grid over the same pages, as a list read whole draws them.
- A view of particle tiles draws targets asked for as Gaussian or molecular surfaces made on the GPU (`tryUseGpu`, on WebGPU): with levels of detail (`lodTolerance`) the coarsest level for every target and finer ones made for the targets with copies near a view.
