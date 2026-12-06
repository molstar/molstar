# Merged smoothing: what is left of its cost

Status: items 1 to 3 done, item 4 deferred. Follows [merged-smoothed-colors-gpu.md](merged-smoothed-colors-gpu.md)
and [merged-smoothed-layers-gpu.md](merged-smoothed-layers-gpu.md): the items of the efficiency review of that work not
done yet. Done from it: a layer written once a geometry (`layersWritten`), a rebuild keeping the geometries, the regroup
only where a layer may smooth, the layers' kernels alone prepared, a layer's input reused (`DataArray.spare`); not
done: a split's objects made again (measured: no time, `merging/assembly-gaussian-smooth-layer-move` 2.89 against 3.08
ms).

## Items

### 1. GPU objects made and destroyed by every write (done)

- **What**: a splat (`smooth`, `gl/compute/color-smoothing.ts`) makes two kernels and three buffers and destroys them; a
  sampling write (`computeLayerSampling`) a kernel and its own compute pass; a layer's data (`createGpuLayerData`) its
  transforms and reached buffers. A texture mesh's splat loads its colors into one scratch texture shared by every
  surface (`loadLayerTexture`): of the same size, a load submits first (`allocateForWrite`), so a submit a surface.
- **First measured** (a CPU profile of `merging/assembly-gaussian-smooth-layer-one`, WebGPU, 48 updates): a frame 3.3
  ms, of it the update 0.74 ms on the CPU and the GPU's 1.81 ms; under `setState` the kernels' and buffers' creation,
  destruction and bind groups about 0.16 ms an update (5% of the frame), the input's upload (`load`) as much, the
  reached instances (`getSplatInstances`) 0.09 ms. Dropped then: few large objects.
- **Measured again** (many surfaces, since smoothed GPU surfaces merge): a CPU profile of
  `merging/chains-10k-50-molecular-surface-arena-smooth-colors-smooth` (10 k surfaces): representations 2663 against
  1229 ms not smoothed; under the merged builder's window (`flush`) 894 against 211 ms, the smoothing 591 ms of it: the
  kernels' creation 225 ms (their keys built each call), their bind groups 148 ms (new every kernel), buffers 132 ms,
  the colors' loads 127 ms and their submits 106 ms, the sampling 98 ms; the arithmetic about 40 ms. The garbage
  collector 593 against 326 ms, idle 1625 against 1355 ms. About 0.14 ms a surface, nearly all set-up; the GPU's work
  a surface tiny (about 14 k cells, a few hundred samples). The smoothing runs as each member is made (`processValues`
  in the window's `flush`), after the window's batch (the extraction's) is closed: not batched.
- **Design**, in order, measured after each:
  1. **No submit a surface** (done): the colors loaded into a texture of their own a splat, destroyed once the splat
     is recorded (`destroy`: after the submit that reads it), not the shared scratch; texture meshes
     (`loadLayerTexture`, where splatted on the GPU) and CPU meshes (`calcMeshColorSmoothing`'s GPU splat) alike.
     Measured (Chrome, WebGPU): 10 k surfaces' representations 2125 to 1585 ms; 1000 chains 623 to 600 ms, 3j3q 1456
     to 1429 ms (larger surfaces, fewer submits: within the noise). More than estimated (150 to 200 ms): a submit's
     cost in the GPU process too. Tested (Dawn): a surface's smoothing holds its grid alone until its first write.
  2. **Kernels and buffers kept** (done): the splat's, the normalize's and the sampling's kernels kept by the context
     (`getKeptKernel`, a kernel a variant: its values set each call, its uniforms a ring slot each dispatch that changed
     them, its bind groups by its resources); the sums a buffer kept and grown up to 16 MB (larger grids' made and
     destroyed), zeroed before each slab; the transforms, the splat's instances and the sampling's reached flags written
     for each dispatch into ranges of buffers shared by a submission (`ComputeContext.writeTransient`: a write runs
     before the commands recorded, so one buffer per input would hold the last dispatch's for all), read at their
     offsets (`uTransformOffset`, `uRowOffset`, `uReachedOffset`); a layer's data no buffers of its own (its transforms
     copied, written at each write). The colors still a texture a splat (step 1), the grid one a surface: the splat's
     and the normalize's bind groups new a surface, the sampling's too. Measured (Chrome, WebGPU, representations): 10 k
     surfaces 1585 to 1140 ms (722 not smoothed), 3j3q 1429 to 903 ms (340), its Gaussian surfaces 625 to 470 ms (343);
     1000 chains of 200 595 ms as before (148). These builds timed cold: the first case of a page compiled the surfaces'
     pipelines (about 370 ms), the first of a structure's paid its lazy data, and the smoothed cases ran first (the 1000
     chains' gap, 3j3q's most of it). Timed warm (the benchmark builds a setup case's scene once untimed, then releases
     its vertex arenas and scratch buffers, `releaseIdleVertexArenas`, `releaseScratchBuffers`, so the timed build
     allocates its own), two pages: 1000 chains 173 to 182 against 135 to 141 ms, 10 k 1195 to 1199 against 834 to 839,
     3j3q 528 to 536 against 410 to 438 and its Gaussian surfaces 511 to 531 against 447 to 473; the 1000 chains'
     smoothing GPU passes 18 ms of the build's 70 (`--gpu-timing`'s build note). Tested (Dawn): the transient ranges of
     a submission each their own data, aligned, a write larger than a ring buffer, the ranges reused from the next
     submission; the smoothing tests as before.
  3. **The splat at each write, no texture a surface** (done): profiled after step 2, the cost of 10 k surfaces was
     the bind groups (about 250 ms over two builds), new a surface for its colors' texture and its grid's, not the
     GPU's work nor its batching. Where sampled per vertex on the GPU (`createGpuLayerData`), the build makes no grid:
     each write splats (`splat`, the run's inputs) and samples. The colors written for the submission
     (`writeSmoothingColors`, `writeTransient`), the normalize into a storage buffer kept by the context
     (`color-smoothing-normalize-buffer`, `getSmoothingGridScratch`, a word a texel in the atlas' layout; the grid
     coarsened until the atlas fits the storage buffer limit too, `fitsSmoothingGridScratch`), the sampling
     reading it with its own bilinear filter clamped to the edges: one grid scratch serves every write of a submission
     (the commands run in the order recorded, storage writes visible to the next dispatch). Textures stay where a grid
     is drawn (per group, WebGL). Build, relayout and export one path, no grid held. Measured (Chrome, WebGPU, timed
     warm, three runs each, representations plus add and commit plus first frame, against before): 10 k surfaces 1172
     to 1183 against 1346 to 1394 ms (representations 765, as flat), 1000 chains 171 to 176 against 178 to 196, 3j3q
     784 to 793 against 793 to 799; its Gaussian surfaces 551 to 609 against 518 to 534: their splats' GPU work (one a
     surface a build) no longer overlaps the CPU's build, the first frame 20 to 120 ms. Tested (Dawn): the sampling
     from a grid at an offset of a buffer as the mesh shaders sample a texture; a surface's data read twice the same, no
     texture made; the smoothed images within 2 levels of the textures' (the layers' the same).

### 2. A trajectory frame writes the layers twice (done)

- **What**: a new structure (a frame) remakes the geometry; the merged visual smooths its layers again (`resmooth`)
  with its state's loci, of the previous structure; the layers' nodes then set them remapped to the new one
  (`SyncStructureRepresentation3DState`), which are not equal to what was written (`Loci.areEqual`: another structure),
  so written again (`layersWritten` skips only equal ones).
- **Design**: the update smooths the layers remapped to its structure (`Overpaint.remap`, ..., as `setState` remaps
  them) and keeps those as written and as its state: the nodes' set then equal, skipped.
- **Test**: a new structure and geometry with a smoothed layer, then the layer set as a node sets it (its loci of the
  new structure): its cells not written again (without the remap: written twice). **Measured**: the saving one layer
  write a frame (with a layer on all units of 60 copies of 7qpd about 33 ms on WebGPU, seconds on the CPU); no
  trajectory case (no benchmark structure has frames, an alternating structure would measure its surfaces' remaking).

### 3. The grids span every instance (done)

- **What**: a smoothed layer's or color's grid covers the box of all instances (the per-group shaders read it without
  a bounds check), its texture kept by the segment's writer (`createGpuLayerData`) for its writes again; the normalize
  writes zeros to every cell outside the splat's region, into a new texture already zero. Measured: the merged colors'
  textures 99 to 132 MB (60 copies of 7qpd), a layer on one of 60 copies a grid for all.
- **Done**: where sampled per vertex on the GPU (`perVertexOnGpu`, the option `regionGrid`), the grid is the full
  grid's cells over the splat's region and one more each side (`getRegionGrid`), its corner a whole number of cells on;
  `layer-sample-vertices` reads 0 where a point's trilinear cells are not all in the grid (outside the region they are
  0 anyway). The normalize unchanged: outside the region of the smaller grid only its margin. The per-group grids as
  they were.
- **Tested**: the region's grid the full grid's cells (the CPU's and the GPU's splat), a layer on one copy per vertex
  from it as the CPU's from the full grid; the sampling's points past the grid 0 (without the check they read another
  slice). **Measured** (WebGPU): `merging/assembly-gaussian-smooth-layer-one` textures 75.6 to 72.1 MB, frames the same
  (2.9 ms); the merged colors 132 MB as before (colored by element, every instance reached: the region the whole grid).

### 4. Data per vertex for every instance (deferred)

- **What**: a smoothed layer's data per vertex and instance is `vertexCount × instanceCount` elements a segment, the
  unreached instances zeros in the data pages (a layer on one of 60 copies: a segment's 60 instances stored, one used,
  about 5 MB of 60 copies of 7qpd).
- **Design**: the data of the reached instances alone, through a base a instance (none: no layer) read by the merged
  shaders where they read `vertexInstance` layers; the colors keep every instance (all reached).
- **Why last**: the merged shaders' layer reads change (WGSL and GLSL, the records' tables), for memory alone; done
  where the memory measured matters (a layer on few copies of many).

## Steps

1. **Item 1** (done): 5% of a frame of a few large objects, but about 0.6 s of 10 k surfaces' build; its design's three
   steps in order.
2. **Item 2** (done): the remap in the update.
3. **Item 3** (done): the region-sized grid for the per-vertex sampling, 3.5 MB of a layer on one copy.
4. **Item 4** (deferred): about 5 MB of a layer on one of 60 copies after item 3, not worth changing the merged
   shaders' layer reads; designed in detail when a case of a layer on few copies of many needs the memory.
