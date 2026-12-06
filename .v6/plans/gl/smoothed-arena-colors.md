# Plan: Smoothed colors per vertex of arena surfaces

## Status

- **Done**: steps 1 to 6, the data sized by the estimate's pages (step 6); open: a relayout's splats (step 6). Follows
  [merged-arena-surfaces.md](merged-arena-surfaces.md) decision 8 and step 5 (smoothed colors as parts of merged
  objects, "later") and reuses what fits of [merged-smoothed-layers-gpu.md](merged-smoothed-layers-gpu.md) (the CPU
  meshes' smoothing per vertex on the GPU).

## Why

A GPU surface (a texture mesh in the vertex arena, WebGPU) whose colors smooth (`smoothColors: 'auto'` with a theme
that prefers it: element symbol, element index, secondary structure, sequence id, residue name, hydrophobicity,
illustrative, and more; or `'on'`) keeps a grid of its own, sampled by the fragments; a merged object can't bind a
grid a member, so such surfaces don't merge (`maySmooth`, `UnitsRepresentation`): a render object a unit. Since
`maySmooth` follows the resolution (no smoothing at 3 or coarser) only finer surfaces are affected.

Measured (`merging/*-smooth-colors-*`, WebGPU, Chrome, RTX 4070 Ti; element-index; smoothed against not, merged):

| Case                           | Still frame     | Build (representations, add and commit) | Smoothing textures | JS heap       |
| ------------------------------ | --------------- | --------------------------------------- | ------------------ | ------------- |
| 1000 chains of 200, molecular  | 0.65 vs 0.45 ms | 786 vs 180 ms                           | 153 vs 66 MB       | 94 vs 47 MB   |
| 10 k chains of 50, molecular   | 5.47 vs 2.13 ms | 3549 vs 769 ms                          | 343 vs 68 MB       | 718 vs 290 MB |
| 3j3q, molecular, low quality   | 2.38 vs 2.58 ms | 1833 vs 418 ms                          | 1050 vs 76 MB      | 295 vs 201 MB |
| 3j3q, Gaussian, low quality    | 2.72 vs 2.62 ms | 778 vs 347 ms                           | 1050 vs 76 MB      | 253 vs 184 MB |

- **The build**: an object a unit, not the smoothing: 3j3q not smoothed but an object a unit (`-flat-per-group`)
  builds in 1725 + 268 ms, as smoothed (1556 + 277).
- **The memory**: the grids, about 0.7 MB a unit on 3j3q (1 GB): merging alone keeps them.
- **The frame**: only at 10 k units (the draws).

## What exists

The CPU meshes smooth per vertex on the GPU where merged (`applyMeshColorSmoothing` with `perVertexOnGpu`,
[merged-smoothed-layers-gpu.md](merged-smoothed-layers-gpu.md)): the colors splatted into a grid
(`color-smoothing-accumulate-mesh`, the splat shared with the texture meshes' `color-smoothing-accumulate`), the grid
sampled at every vertex (`layer-sample-vertices`, as the mesh shaders sample it: `texture3dFrom2dLinear`, the cells'
corners), the result `vertex` or `vertexInstance` data written by the GPU alone (`DataArray.gpu`,
`createGpuLayerData`), held by the merged object as a segment's part (`SegmentedArray.Part.gpu`). Layers (overpaint,
transparency, emissive, substance) alike. Before step 5 the grid was kept (a texture a mesh, until its data was
disposed): the writer sampled it again where the merged object laid its parts out again, and for a read (the export).

Not as is for arena surfaces:

- **Vertices by slot**: a surface's vertex in the shader is its slot in the arena's pages (the indexed draw's index),
  not its index in the surface; the merged parts are by index (a segment's offset plus the vertex's index). From a
  slot back to an index needs the table inverted.
- **The count on the GPU**: a surface's vertex count is known on the CPU only once read back (after its first draw);
  a merged part's range is sized when the object is laid out.

## Design

- **A page's index in its surface**: an arena gets a word a page (`VertexArena.pageIndex`), that page's place in its
  surface's table, written where the allocation (`mc-arena-allocate`, of a batch alike) assigns it; grown and released
  with the arena (4 bytes a page: 1/3072 of its vertices at large pages). The shader's local index of a slot:
  `pageIndex[slot >> shift] << shift | slot & mask`, the inverse of the emit's slot lookup. No table inverted, nothing
  read back.
- **The CPU meshes' path, whole**: with a local index the arena surfaces' per-vertex data is as the CPU meshes'
  (`vertex`, `vertexInstance` colors and the smoothed layers, `DataArray.gpu` written by `layer-sample-vertices`, a
  merged object's segment parts, `SegmentedArray.Part.gpu`); the shader reads them at the local index where the
  geometry is in the arena, at the vertex index otherwise. No storage by slot, no new color type; instances and layers
  included.
- **Sized by the estimate's pages**: a surface's part holds its estimate's vertex pages (`dataPages`, known on the CPU
  when placed), not its count and not its table's (twice them and a slack: room for a count above the estimate). A
  vertex's index in the surface is its index in the extraction, so the count's pages hold every vertex; read back
  larger than the estimate's (within the table, not extracted again), the part grows to them and is sampled again
  (`fitDataPages`), as a surface extracted again or a CPU mesh whose vertex count changed.
- **Sampling**: `layer-sample-vertices` gains the arena as a second vertex source (its positions through the surface's
  table, the count on the GPU checked in the kernel; the splat already has both, `color-smoothing-accumulate` and
  `-mesh`). A surface extracted again (`setReextractionHandler`) sampled again.
- **The grids, a step of their own**: reused as they are, the CPU meshes' writer keeps a grid a surface, so merging
  alone takes the draws and the build but not the memory (3j3q: 1 GB). Dropped after merging (step 5): a writer keeps
  how to make its grid, not the grid, and makes it again where its data is needed again (a merged object laid out
  again, an object of its own moved, the export), released once the write is submitted. Not a copy from where the data
  is drawn: that needs fresh ranges on a relayout, a flush before moving data not yet submitted, the data handed back
  to its writer where its range is freed (an object not drawn still read by the export), and the single-byte layers of
  the CPU meshes are not 4-byte aligned for a buffer copy. Recomputing costs a splat a part where a merged object is
  laid out again (step 6 measures it); a copy of the moved parts can come later where it shows. Not a copy of its own
  a writer either: the data twice (about a tenth of the grids), and the same alignment.
- **All GPU surfaces**: per group and merged alike; the per-surface grids (`colorTexture` of the meta) go. Merging
  then needs no exclusion (`maySmooth` for texture meshes as for meshes).
- **Readers**: the geometry export (`readArenaVertices`) reads colors at the local index; picking unchanged (groups).
- **WebGL**: unchanged (texture meshes from textures, never merged; their grids sampled by the fragments).
- **Per vertex, not per fragment**: the colors interpolated across a triangle; the grid's cells (`resolutionFactor`
  times the surface's resolution) about the vertices' spacing, as the merged CPU meshes already draw them. Checked by
  eye on the visual cases.

## Other smoothing paths

None with this gap: CPU meshes merged smooth per vertex (on the GPU on WebGPU; on the CPU on WebGL, slow but merged);
per-group objects keep grids by design; WebGL texture meshes never merge; per-instance layers are never smoothed.

## Steps

1. **The page index** (done): `VertexArena.pageIndex`, written by both allocation kernels (`allocateTable`), grown
   (copied) and released with the arena; `iso_local_index_wgsl` for a slot's local index (first used, and tested on
   the GPU, by the shader's read of step 3). Tested (Dawn): each table's pages map back to their places, through an
   update shrinking one surface and growing another (pages interleaved) and a growth of the arena.
2. **The sampling kernel** (done): `layer-sample-arena-vertices`, the sampling of `layer-sample-vertices` with the
   positions of an arena surface by index (its table's pages in order, as the emit wrote them); `LayerSamplingInput`'s
   `arena` source. Tested (Dawn): a sphere over several pages, two instances, against the CPU model of the shaders
   (`texture3dFrom2dLinear`); the elements past its count zero.
3. **Per vertex for all GPU surfaces**: texture meshes on WebGPU smooth through the CPU meshes' path (colors, then the
   layers), parts sized by the reserved pages, the shader's read at the local index. In order:
   1. **The capacity on the CPU** (done): a texture mesh's `uVertexCount` is its drawn count (3 a triangle, indexed),
      not its vertices; `uIsoVertexCapacity` (`ArenaSurface.vertexCapacity`: `dataPages << pageShift` of its
      allocation, set by `bind`/`rebind`, grown by `fitDataPages`) is the stride of its `vertexInstance` data and the
      size of its parts (`getDataVertexCount` in the merged layout, its changes a new layout). A surface placed without
      an estimate has its arena's pages as its capacity (262 k vertices of the first arena): its data that large; see
      3.4.
   2. **The shader's read** (done): the arena's `pageIndex` a `ValueCell` (rebound on growth, as `vertices`; a merged
      part binds its arena's, `bindArena`), bound as `sIsoPageIndex` with `dIsoArena` (7 of the core's 8 storage
      buffers in the vertex stage held); `vertexId` of an arena surface `isoLocalIndex(slot)`, the data's stride
      `uIsoVertexCapacity`. Merged: a segment's first vertex of the data by vertex (`segmentIsoVertexBase`, the
      segment's texel 2 zw) for `vertex` data, its vertex-instance offset without the `vertexTotal` term. Tested
      (Dawn): two surfaces over several pages, two instances each, colored by `vertex` and `vertexInstance` data by
      their groups drawn as by group, alone and merged (a read by slot fails it).
   3. **Unmerged objects write `DataArray.gpu`** (done): the WebGPU render item's layer path of an object of its own
      calls the writer for the whole layer where its version changed or it moved (only merged parts did: an unmerged
      object drew zeros); needed by the per-group surfaces. Tested (Dawn): the surfaces' data by vertex written on the
      GPU drawn as from the CPU, alone and merged.
   4. **The smoothing** (done): `applyTextureMeshColorSmoothing` with compute (`isSmoothedPerVertex`: from the arena,
      compute smoothing and layer sampling): the splat as before (`computeColorSmoothing`, the arena's vertices, a grid
      of its own each run), then `createGpuLayerData` with the arena source (`GpuLayerArenaVertices`: the capacity's
      count, the surface's table and the arena's vertices as they are at a write); `vertex` / `vertexInstance`, no
      `tColorGrid`. The layers alike, one helper (`applyLayerSmoothing`): `vertexInstance`, every instance sampled (the
      grid spans them all: those not reached read its zeros, no reached flags needed). A surface extracted again samples
      again (its handler, while the data is the one it wrote). The grid kept by the writer (dropped in step 5). The
      capacity checked: the structure surfaces' extractions estimate (the volume isosurfaces don't, and never smooth).
      Per-group objects release their data's writers when destroyed or replaced (`releaseGpuDataArrays`). Tested
      (Dawn): colors (element index) and an overpaint per vertex near the CPU mesh's grid (34 and 37 to 134 pixels
      against the colors by group's 363 and 239), drawn while extracting then settled; the instances not reached
      sampled zero. The precompile derivation missed these objects until step 4 (their signature that of surfaces not
      smoothed, which merge).
   5. **Extracted again** (done, as 3.4 left it): the capacity cell of the values is the surface's
      (`ArenaSurface.vertexCapacity`), updated by `rebind` before the re-extraction handlers run, so a surface extracted
      into more pages is sampled again into data of its new capacity, the former writer released. Between the two (the
      count's readback) the object draws the former data at the new stride: a frame or two of wrong colors, as the
      first extraction's. A merged part resized by its new capacity (`getDataVertexCount`, a new layout) is step 4's.
      Tested (Dawn): a surface extracted again past its first, too small, capacity: its data of the new count, every
      vertex sampled (beyond the first capacity too), none past its count; with the handler not run it fails.
   6. **The signatures** (done, with step 4): `getGeometrySignatures` gives texture meshes in the vertex arena that
      sample per vertex (`isArenaSmoothingPerVertex`) the `vertex` / `vertexInstance` color types and `vertexInstance`
      layers (define `texture`, as the surfaces not smoothed: the merged variant theirs), not grids.

   Tested (Dawn): the local index in the shader (a surface over several pages drawn with `vertex` data by index: the
   image as the data); the image against the per-fragment grid's (within the interpolation's difference); a surface
   extracted again, larger, with its data resized; an unmerged object's GPU data written. The visual cases
   (`molecular-surface-gpu-smooth-colors`, `gaussian-surface-gpu-smooth-colors`) by eye.
4. **Merged** (done): `UnitsRepresentation` merges smoothed texture meshes where the context samples per vertex
   (`isArenaSmoothingPerVertex`; the exclusion kept otherwise, grids per surface); the merged visual smooths their
   layers per vertex as the meshes' (`isSmoothedType`: `smoothsOn`, `writeLayers`' parts by smoothed layers, the
   resmoothing and the sampling's kernels ahead), their colors by the builders' `processValues` (3.4). The signatures
   (3.6): `webgpu-precompile-derive` passes again. Tested (Dawn): smoothed surfaces merged drawn as per group (0 or 1
   of 415 pixels apart), their members' colors `vertexInstance`, the coarse ones (resolution 3) `groupInstance`; an
   overpaint on one chain merged (the reached chain's segment a part of its own) near the CPU mesh's grid as per group.
   The texture meshes' test images now take the scene's update of merged objects (`scene.updateChanged`, as a viewer
   frame): without, a merged object drew its members before their counts and tables were taken, which an earlier
   baseline (the surfaces not smoothed, merged) had measured as their difference.
5. **The grids dropped, made again where needed** (done): `createGpuLayerData` takes the grid its run made and a
   function making it again (`remake`: the splat of the run's inputs; for an arena surface the layer's data loaded
   again into the shared scratch texture and the arena's vertices as they are then, on the GPU, where alone its
   positions are, `remakeArenaGrid`; for a CPU mesh its positions, splatted on the GPU where it computes, else on the
   CPU, `remakeMeshGrid`). The first write or read samples the run's grid, every later one a grid made again; each
   released once sampled (the context's deferred release: destroyed after the submission of the commands reading it).
   Nothing kept between writes but the inputs, which the values hold anyway. The grids released within one submission
   are bounded (`GridReleaseBudget`, 64 MB a compute context: past it the writer submits), so a merged object laid out
   again does not hold a grid a part at once. A surface extracted again runs anew (its handler, as before). CPU meshes
   and arena surfaces alike. The splat's sums are fixed-point: a grid made again is the same, and so is its data.
   Tested (Dawn): a surface never drawn read twice, the second through a grid made again, the same bytes, no grid held
   after the first read nor released with the writer; merged smoothed surfaces drawn again in new render items (every
   part written again) the same image, no texture more; the regrouped parts, the export's reads and the device loss of
   the CPU meshes' merged layers as before.
   Since then the run makes no grid where sampled per vertex on the GPU: every write splats into the context's grid
   scratch, a storage buffer (`merged-smoothing-efficiency.md`, item 1 step 3); no grid released, no budget.

   Risks left for step 6: a merged object laid out again splats every member again (a member added, a surface past
   its capacity); many surfaces outgrowing their estimates one after another while loading lay out again each time.
   Where measured costly, the parts that only moved are copied (4-byte aligned: the arena surfaces' always), the rest
   made again.
6. **Measured** (done): `merging/*-smooth-colors-*` as the table above, smoothed now merged (WebGPU, Chrome, RTX 4070
   Ti; "textures" counts the theme layers' storage pages too, `render-item.ts`):

   | Case                          | Still frame     | Build (representations, add and commit) | Textures and layer pages | JS heap       |
   | ----------------------------- | --------------- | --------------------------------------- | ------------------------ | ------------- |
   | 1000 chains of 200, molecular | 0.46 vs 0.45 ms | 673 vs 157 ms                           | 127 vs 66 MB             | 31 vs 43 MB   |
   | 10 k chains of 50, molecular  | 1.60 vs 1.43 ms | 2288 vs 763 ms                          | 457 vs 68 MB             | 419 vs 290 MB |
   | 3j3q, molecular, low quality  | 2.65 vs 2.62 ms | 1485 vs 354 ms                          | 660 vs 76 MB             | 226 vs 201 MB |
   | 3j3q, Gaussian, low quality   | 2.77 vs 2.81 ms | 629 vs 355 ms                           | 660 vs 76 MB             | 189 vs 184 MB |
   - **The frame**: as not smoothed (10 k units: 1.60 against 5.47 ms before merging).
   - **The build**: down by 14 to 36% (10 k: 2288 against 3549 ms, 3j3q 1485 against 1833); what is left is the
     smoothing of every surface (about 0.15 ms a surface at 10 k, 0.8 ms on 3j3q's larger ones), nearly all the set-up
     of its GPU work, not the work: see [merged-smoothing-efficiency.md](merged-smoothing-efficiency.md) item 1. The
     builds here timed cold, the smoothed cases first: the 1000 chains' paid the pipelines' compilation, 3j3q's its
     structure's lazy data; timed warm, after item 1's step 2, smoothing adds about 360 ms at 10 k chains, 100 on 3j3q
     and 40 at 1000 chains (the numbers there).
   - **The memory**: no grid held after the commit (the writers' counters: every grid taken by its first write); until
     then, from the build, every member's first grid. What smoothing adds is
     its data, `vertexInstance` colors in the layer pages, 4 bytes a vertex of the surface's data pages. Sized by its
     table's pages first (twice the estimate's and a slack of 64 K vertices, 8 K on small pages: 20 pages of 512 for
     a chain of 50 atoms drawing about 570 vertices), 584 MB on 3j3q, 389 MB at 10 k chains of 50; by the estimate's
     pages (done, grown to the count's where read back larger), 75 and 37 MB (WebGPU, Chrome; after the tighter
     estimates, `gpu-surface-buffers.md`, 499 and 389 MB by the table's), builds as before (10 k chains 1109 against
     1101 ms, 3j3q molecular 761 against 770). Tested (Dawn): a surface's data of its estimate's pages, not its
     table's; its count's pages more, within its table: not extracted again, its data grown to them and sampled again
     (without the growth its data short of its vertices). Sizing by the count itself (below the estimate) would take
     a new layout (its splats) once the counts are known: not worth it now.
   - **A relayout** (Dawn, 60 chains of 300, every part written again in new render items, five times): 1.3 to 1.7
     against 1.0 to 1.2 ms not smoothed, as with the grids kept (1.2 to 2.0 ms): small surfaces splat in little time.
     At 10 k members it costs about what their build's smoothing does (about 1.5 s, the same splats): open, the copy
     of the parts that only moved where it shows.
   - **The export's reads** (Dawn, 60 members): 29 to 32 against 17 ms with the grids kept (a splat a read), 0.8 ms
     not smoothed.
