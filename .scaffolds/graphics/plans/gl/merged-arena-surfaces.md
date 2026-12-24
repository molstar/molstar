# Plan: Merged arena surfaces

## Status

- **Proposed**: a design to review; step 0 measured (below); small pages per arena built (below); A's fixed cost per
  unit measured (step 6: the latency of dispatches that fill a fraction of the GPU); A's batched fields built by
  stacking (6b), their extraction together (7): 1000 chains of 50 atoms 35 ms a frame against 313, 3j3q at 8 Å 479
  against 972; the Gaussian surface's too (step 9, into bricks): 3j3q at 1.3 Å 173 ms a frame against 391, 1000
  chains of 50 atoms 31 ms against 312 on the CPU. The target scale is
  10 k units: beyond it the JS heap a unit retains is the limit (30 k units of 50 atoms 2.5 GB, about 85 KB a unit,
  the CPU meshes' path about 66 KB; 100 k ran a page out of memory), the visuals' and render objects' per member
  ([merged-render-objects.md](merged-render-objects.md)), not the surfaces'. Follows
  [arena-geometry.md](arena-geometry.md) (`ArenaSurface`), [gpu-molecular-surface.md](gpu-molecular-surface.md) step 5
  (a frame of many units) and [merged-render-objects.md](merged-render-objects.md) (segments, per-segment indirect
  draws). WebGPU only.
- **Step 0's answers** (Chrome, RTX 4070 Ti, `--gpu-timing`):
  - **Drawing (B)**: a still frame of 1000 chains of 200 atoms at resolution 1
    (`merging/chains-1000-molecular-surface-*`): arena surfaces 0.93 ms (the opaque pass 0.73 ms on the GPU), the CPU
    meshes merged 0.46 ms (0.29 ms): about 0.5 µs a unit. At 10 k chains of 50 atoms
    (`merging/chains-10k-50-molecular-surface-*`): 5.68 ms against 1.07 ms (5.4 ms of it the CPU's submission), built in
    5.1 s against 18 s; worth B where units are many (10 k to 100 k).
  - **Memory**: a surface takes at least a page of vertices and one of triangles (4 K each, 96 KB) where a 50-atom
    unit's surface is about 21 KB: 10 k units 1026 MB of arena storage (the arenas' 256 MB blocks; the CPU meshes
    merged about 240 MB), 100 k beyond a GPU. The extraction and the drawing hold at any page size; the first arena,
    the free pages' headroom and the tables' slack were counted in pages (now in vertices).
  - **Small pages per arena (built)**: a table carries its arena's page size (`IsosurfaceTablePageShift`, written by
    the allocation, read by the kernels and the vertex fetch: one pipeline for both, the opaque pass of 1000 surfaces
    0.76 against 0.73 ms); an arena has a page size (`VertexArena.pageShift`: 512 or 4 K), a surface of at most 32 K
    vertices and triangles takes small pages (`getArenaPageShift`), reservations by size (`ArenaSize`), the first
    arena of a page size small and growing. 10 k units of 50 atoms: arena storage 518 MB against 1026 (its capacity,
    256 MB blocks; about 6 small pages a unit, 36 KB), the still frame 4.9 against 5.7 ms, the build as before.
  - **Many small units in practice**: the NPC (`merging/npc-molecular-surface-*`: 94 k molecules, 92 k of 4 beads):
    its 4-bead units cost about 0.1 ms each on the CPU, against 0.27 ms on the GPU even queued, so the cutoff holds
    (batched too: its 92 k units are above `isBatchedSurfaceScale`'s 10 k groups);
    its build (7.6 s at resolution 3: step 8) is per unit: the CPU fields, the CPU marching cubes, the
    visuals' machinery, GC. Only A (the fixed cost paid once a batch) would take it to the GPU.
  - **Computing (A)**: 1000 chains of 50, 200, 800 atoms (`frames/molecular-surface/chains-1000x*`): 270, 296, 406 ms
    on the GPU a frame, about 0.26 ms a unit fixed and 0.18 µs an atom. 3j3q at its auto quality (resolution 8,
    `frames/molecular-surface/3j3q-res8`): 972 ms a frame, 905 ms on the GPU, by pass 309 circles, 217 field, 202
    neighbours, 60 bricks, 36 emit; its chains of about 1.7 k atoms spend most of it per atom, the fixed part about
    360 ms (40%). A would take at most that: 3j3q's frame about 1.6 times faster.
  - **Also seen**: the exact field's work per atom (neighbours, circles) does not shrink with a coarse grid: at 8 Å
    3j3q's surfaces have 466 k triangles, and most of the frame is the circles and neighbours of atoms the grid can't
    resolve.

## Why

Surfaces in the vertex arena are the one GPU-resident geometry that never merges, and the one whose cost per unit is
mostly fixed:

- **Computing**: a unit's molecular surface is its own field (about ten passes, a dozen dispatches) and its own
  extraction. After step 5 of the surface plan the CPU side is cheap; the GPU's fixed cost per unit is left: chains of
  200 atoms about 0.3 ms each, 1000 chains 296 ms of a 350 ms frame (`frames/molecular-surface/chains-*`). 3j3q (1356
  chains) at about 0.45 s a frame.
- **Drawing**: each unit's surface is a render object of its own (`dIsoArena` never merges: `canMergeValues`, the
  units builder's `arena: true`), walked, culled and drawn as unmerged units were before merging (`units-1000`
  unmerged 2.4 ms a frame against 0.43 ms merged, spacefill). Not measured for arena surfaces yet.

## Today

- **A unit's surface**: `computeArenaMolecularSurface` runs its field (`computeMolecularSurfaceField`, bricks of the
  band) and its extraction (`extractArenaIsosurface`) in the per-context queue (`runMolecularSurfaceExclusive`),
  into its `ArenaSurface`: a page table of its own (header: counts, the box of its quantized positions; then its page
  ids), draw arguments written by the extraction, one readback (the counts and the field's check).
- **Its render object**: a texture mesh (or lines) drawing indirectly from its arguments, vertices fetched through its
  table (`iso_vertex_wgsl`: drawn vertex → triangle page → vertex page → packed vertex).
- **Merging**: members are CPU arrays assembled as parts (`SegmentedArray`); segments hold per member its vertex,
  element, instance and data ranges; draws are one indirect record per level and segment, a segment found from the
  instance (`aSegment`, read by the instance index where culled on the GPU).

## Design

Two halves, each useful alone:

- **A. Batched fields** (the producer): the units of an update computed together, one set of dispatches over all of
  them by segment, each written into its own unit's surface as now.
- **B. Merged arena surfaces** (the consumer): a merged render object whose members are arena surfaces, drawn as
  merged objects draw (one indirect record per level and segment).

### A. Batched fields

What a unit's field does now (`computeMolecularSurfaceField`, `computeArenaMolecularSurface`), the parts A builds on:

- **Per unit**: a submission (`compute.submit` first: the scratch buffers are shared), its atoms uploaded, about 20
  dispatches in 7 passes (neighbours with 2 prefix sums, circles, candidates, bricks with a prefix sum, atoms, field,
  write), the extraction's 4 (count, allocate, emit, tail), and one map (its table's counts and the field's check).
  The capacities from the unit's last needs (`lastNeeds` by the visual's key), else estimates; a unit short of one
  extracted again.
- **Serial by the callers**: the merged visual's update awaits each unit's geometry before making the next
  (`createGeometry`, `Visual.withPreparedGeometry`), as the units representation's loop its visuals; the geometry
  resolves once its commands are recorded. The queue (`runMolecularSurfaceExclusive`) never holds more than one field:
  a batcher behind it alone would batch one unit.
- **Uniform per field**: the grid (min, dims), the coarse cell grid of the neighbour search, the footprints (from the
  largest radius), the capacities, the extraction's table base, range, box and transform.

The design:

- **A batch scope in the callers**: the merged visual's update (and the units representation's per-group loop) makes
  its units' geometries in windows: a window's geometries started together, awaited together, its fields queued in
  order. `batchMolecularSurfaces(compute, run)` around a window: the fields queued inside it wait; the scope's end runs
  them as one batch (in queue order) and resolves each. Outside a scope a field runs alone, as now (a batch of one).
  The unit visuals stay (their props, fallbacks, updates); only when their work is recorded changes.
- **The window**: by units and atoms (e.g. 1024 units or 2 M atoms), and by what a batch's buffers hold (the
  neighbour entries, arcs, points and brick cells of all its units within a storage buffer): a batch over a limit
  split before it.
- **Segments**: a unit a segment; a table (storage) per segment: its first atom and count, its grid (min, dims), its
  bricks' dims and first brick, its bases and capacities in the shared buffers (arcs, points), its surface's (table
  base, triangle range, box, transform). Per atom its segment (u32): the kernels by atom read it; the kernels by
  candidate (arcs, points) through the candidate's atom. The resolution and probe are the batch's (one
  representation's props); a unit of others not in the batch.
- **The neighbour search over the batch**: one coarse grid over all atoms (cells of twice the largest radius), a
  neighbour only of the same segment (its segment compared): units touching at interfaces see each other's atoms in
  the cells, filtered. The lists' offsets one prefix sum over all atoms, in segment order.
- **Circles, arcs, points**: shared buffers, each segment its range (base, capacity from its needs) and its counters
  (arcs, points, overflow, the most neighbours, the most hits): a segment short of one is that segment alone.
- **Bricks**: per segment its brick grid, the bricks of all segments one index (a segment's first brick plus its
  own), their flags one prefix sum in segment order: the slots of a segment contiguous, each segment its own share
  of them (`writeSegmentSlots`: a segment short of its share takes none of the others'). The marks and the atoms'
  and primitives' passes write a cell by its segment's grid and its brick's slot.
- **Dispatch sizes**: by the batch (all atoms times the largest footprint; the candidates' counts on the GPU as now).
- **The check**: per segment its needs, all read back in one map with the extraction's counts. A segment is complete
  where its lists' end (its last atom's offset), its arcs, points and slots fit its ranges: the segments before a
  short shared range keep theirs (the lists' prefix sum is in segment order; the slots each segment's own). A short
  segment's unit extracted again alone (a batch of one) with its needs, as now; the others kept. Each unit's needs
  recorded by its key, as now.
- **The extraction (step 7)**: first per unit as now, from its segment's bricks (its first slot and count: the brick
  input's meta at an offset). Then one count, allocate and emit over all kept bricks, a brick's segment its surface
  (table base, range, box, transform from the segment table), the allocation a workgroup per segment, the draw
  arguments per surface as now. Built (step 7) with the allocation one invocation over the segments (their pages from
  one free stack), the segment table in the arena's table buffer (no binding left in the emit kernel), the draw
  arguments copied from a record per segment.
- **Not batched**: units the GPU can't compute (`ok: false`: their reasons known before, from their needs), units on
  the CPU (small, unfit), a field with a texture (the dense field, tests).
- **Built instead (6b)**: the units stacked in one grid along z, slabs apart by their reach, so the field's kernels
  run unchanged over the batch; the segments, the per-atom segment and the neighbour filter above are not needed for
  the field. Only the brick slots and the extraction know a unit (step 6b).

### A for the Gaussian surface

What a unit's Gaussian surface does now (`computeArenaGaussianSurface`, `computeGaussianDensity`):

- **Per unit**: a submission, its atoms uploaded, the density over its whole grid (`gd-accumulate`, `gd-group`,
  `gd-write`: per atom the cells of its footprint, fixed-point atomics in scratch buffers, by slabs where a buffer is
  short) written into a shared rgba fp16 3d texture (only grown), then its own extraction of that texture (every
  cell). No capacities, no check: a dense grid needs none.
- **Measured** (`frames/gaussian-surface/*`, Chrome, RTX 4070 Ti): 1000 chains of 50 atoms 322 ms a frame (the
  molecular surface batched: 32), 3j3q at 1.3 Å 391 ms, of it 77 ms on the GPU (the molecular surface 595 ms): the
  cost a fixed 0.2–0.3 ms a unit on the CPU, the submission and passes per unit. Built in the viewer, about as fast as
  the molecular surface (3j3q at low); the timing mode's printing of 1356 timer groups adds about 0.3 s.

The design: the molecular surface's batch (6b, 7) with the density in place of the field:

- **Stacked as 6b**: the units of a batch's window (one resolution, radius factor and smoothness) stacked along z,
  slabs apart by the furthest an atom writes (its footprint) plus the bricks' margin; a unit a segment, its slab's
  bricks. The batch scope, the chunking (`MaxBatchCells`, `MaxBatchBricks`), the segments and the units alone where
  the GPU can't (a batch of one) as the molecular surface's.
- **Into bricks**: the density written into the `bricks` input (`IsosurfaceInput`), the extraction the batched one
  (`extractArenaIsosurfaces`, unchanged). The bricks marked by the atoms' footprints grown by two cells (an edge's
  far point and the normals' neighbours are read: a point of a brick not kept is taken as not crossed), the slots a
  prefix sum in segment order, each segment its own share of the slots and its record as the molecular surface's
  (`writeSegmentSlots`: `ses-brick-kept`, a prefix sum, `-bases`, `-segment-slots`, `-segments`, shared). The
  density kernels gain the brick layout (`dBricks`, a cell's slot as the molecular surface's `cellSlot`): their
  scratch by slot, `gd-write` into the bricks' `data` (value, then group).
- **Capacities**: the kept bricks only, what the unit's key last marked (with a tenth more and about a layer of
  bricks, `getSegmentBrickSlack`), else its slab's bricks (an upper bound: no first density short); the check the
  marked count read back with the extraction's counts; a short unit extracted again alone (the dense path, as now)
  and its needs recorded.
- **Not stacked in a texture** (the other option): one dense texture of the stacked grids is beyond a 3d texture's
  2048 slices at a few dozen units (3j3q at 1.3 Å: about 60 slices a unit), and a dense batch extraction would read
  every cell; bricks keep the extraction one input, a batch's memory its footprints' (not its boxes').
- **Expected**: 1000 chains of 50 atoms near the molecular surface's 30 ms (the density cheaper than the field), 3j3q
  its CPU's fixed part gone.

### B. Merged arena surfaces

What merged objects do now, the parts B builds on:

- **Draws**: one draw per segment and level. With CPU culling, a draw list's entries (`createSegmentedMdbList`,
  `setSegment`: first, count, instances, first instance), unindexed as `draw(count, instances, first, firstInstance)`
  (`webgpu/render-item.ts`, the list's loop); with GPU culling one indirect record per region and segment, its
  instance count written by the cull (`layoutRegions`, `cull_args_wgsl`). Each draw's vertex index starts at its
  `first`.
- **Segment data**: per instance `aSegment` (group count, group-instance offset, group base, segment index), per
  segment `tSegment` (6 texels: sphere, level scales, strides, item and table bases, sites, vertex-instance offset).
- **Layout**: per member its instance, group, vertex and draw counts (`updateLayout`); a change of any rebuilds the
  object (`rebuild`: segments, instances, geometry parts), the culler's layout with it.
- **Bindings**: a storage value binds a whole buffer per item; no per-segment offset into one.

The design:

- **Members**: arena surfaces (`dIsoArena` on) of one geometry kind: texture meshes as a merged type of their own
  (`'texture-mesh'`, WebGPU only, their vertices fetched, no attributes), lines as merged lines whose members are all
  in the arena. A merged object's members are all arena surfaces or none (`dIsoArena` a define: in the merge key).
- **One arena per merged object**: its members' vertices one buffer (`sIsoVertices`); members are grouped by arena as
  by type (`mergeRenderObjectsByType`). The arena grown, its buffer replaced: the merged object rebinds it (as an
  `ArenaSurface` does). A merged visual's part binds its arena's buffer cells and names its arena in its shared `meta`
  (`bindArena`), not its first member's cells, which follow that member to another arena. A member in another arena
  than its part's (made there in an update) goes to a part of its arena at the end of that update (`regroupByKey`, its
  arena in the key). An extraction again after the update moves a surface only to an arena with the room for it
  (`reserveVertexArenaPages`' `stay`): else it stays, drawn incomplete, as no update regroups it.
- **Tables in one buffer per arena**: the page tables sub-allocated in a table buffer of the arena (grown as the arena,
  a grown table moved within it); a table is a buffer and a base (words). The kernels that read or write a table take
  its base (`uTableBase`: count, allocate, emit, free, the color smoothing kernels), as do the readbacks. A segment's
  base in its segment data; an unmerged surface's in its object uniforms (`uIsoTableBase`).
- **The vertex fetch**: `iso_vertex_wgsl` from the table at a base: of the segment (`aSegment.w`, its `tSegment`
  texel) where merged. Each segment drawn from its first vertex 0: the fetch's vertex index is the segment's own, no
  offset. Its group plus the segment's group base (`aSegment.z`), as a merged mesh's.
- **Draw counts without a relayout**: a segment's count is its member's read count once known
  (`ArenaSurface.readCount`), else its upper bound (`drawCount`; the fetch's `isoDrawn()` test drops the vertices
  beyond the drawn count). A count read back changes the segments' draws only (a draw version: the CPU lists built
  again, the GPU records' counts written), not the layout; the layout's draw count of an arena member is its upper
  bound, which changes only when an extraction exceeds it.
- **Bounds and culling**: the members' spheres (the visual's, as now), CPU and GPU culling per segment unchanged.
- **Groups and picking**: as merged meshes (`pickMergedLoci`).
- **Layers**: the theme layers per segment as merged objects (instance, group and group-instance granularity).
  Smoothed colors (per vertex, written per surface by the color smoothing kernels) not in the first version: a member
  with them doesn't merge. Their default (`smoothColors: 'auto'`) smooths only for themes that prefer it, so the
  default surfaces (by chain, by element) merge. Since merged too: smoothed colors and layers sampled per vertex
  ([smoothed-arena-colors.md](smoothed-arena-colors.md) step 4).
- **Updates**: a member re-extracted changes its pages, table and counts on the GPU; the object's layout changes with
  its member set, a member's instances or groups, or its upper bound.
- **WebGL**: unchanged (texture meshes from textures, not merged).

## Decisions

1. **Two halves, measured apart.** **Proposed**: A and B independent, ordered by step 0's numbers. A cuts the GPU's
   fixed cost of computing (every frame of a trajectory, every props change); B cuts the per-object cost of drawing
   (every frame, also when still).
2. **Draws per segment, not one draw over a page list.** **Proposed**: per segment, as merged objects. One draw of
   all segments' pages would need a drawn vertex → segment lookup per vertex (a page → segment map, rebuilt after each
   extraction) and padding to whole pages; per-segment indirect draws cost about 0.28 µs each and reuse merged
   objects' culling.
3. **Tables in a shared buffer, not a binding per segment.** **Proposed**: sub-allocated per arena, a base in the
   segment data. The others: a bind group per segment (`setBindGroup` before each draw: no kernel changes, but a state
   change per draw, which B is to save, and none possible inside a multi-draw); the members' tables copied into the
   merged object's buffer after each extraction (no kernel changes, but a copy per extraction and a merged object that
   must hear of each). The base costs a uniform in the kernels and a texel read in the fetch.
4. **Batching by a per-context batcher, not a structure-wide visual.** **Proposed**: the batcher; the unit visuals,
   their fallbacks and per-unit updates stay. It gets its batches from a scope in the callers (decision 10).
5. **Scope**: **Proposed**: A for the molecular surface first (its field is the costly part per unit); B for every
   arena surface at once (molecular, Gaussian and volume isosurfaces: one member kind).

6. **One merged object per arena, not per type.** **Proposed**: a draw binds one vertex buffer; at 10 k small units
   the members are in one or two arenas of small pages. Members across arenas would need a vertex buffer binding per
   segment (decision 3's cost again).
7. **Counts read back, not indirect draws per segment.** **Proposed**: a segment draws its member's read count, its
   upper bound before. Correct either way: the extraction writes the drawn count into the table on the GPU and the
   fetch leaves out the vertices beyond it (`isoDrawn()`, already so for draws of the CPU's upper bound); the read
   count only saves those vertices' invocations (a first extraction's estimate about 1.5-2 times the count, an
   extraction again's 1.1). A member extracted again draws its upper bound until its new count is read (its old count
   may be short of the new surface), as an unmerged surface drops its count on `bind`; in a trajectory played back
   always. Its upper bound exceeded: extracted again with a larger one (`setCount`), a relayout. The patterns are the
   unmerged surfaces' (`setDrawnCount`, `bind`), but before the readback the upper bound, not an indirect draw: those
   cost far more GPU time in Chrome over many draws. Culled on the GPU, the records are indirect anyway: a pass could
   copy each table's drawn count into its segment's records, exact from the first frame. A member's own draw
   arguments can't serve: their instance count and first instance are the unmerged draw's.
8. **Smoothed colors later** (done since): members with per-vertex layers didn't merge in the first version; merged
   since, sampled per vertex ([smoothed-arena-colors.md](smoothed-arena-colors.md) step 4,
   [merged-smoothed-layers-gpu.md](merged-smoothed-layers-gpu.md)).
9. **Indexed draws: a surface's triangles a range, not pages.** **Proposed** (step 4's measurement: the vertex stage,
   the triangle reads, their page lookup and the unindexed runs most of the 10 k gap):
   - an arena's triangles a buffer of their own (`VertexArena.triangles`, index and storage usage), ranges of
     triangles by `RangeAllocator` (as its tables), grown by copying (the slots kept, `onVertexArenaGrow` rebinds);
     the vertices stay pages (allocated on the GPU by the count);
   - a surface's range reserved on the CPU for its upper bound before the extraction (as its draws: `ArenaSize`
     known), its base and capacity in its table (no triangle page ids); an overflow extracted again with a larger
     one (`setCount`, as now), the range moved (a new one, the old freed: the extraction writes all triangles); the
     tail past the count read back freed (`RangeAllocator.free`: the upper bound's third back);
   - the emit writes triangle `t` at `base + t` (its vertices' arena slots, as now); the tail of the range past the
     count up to the drawn upper bound filled with degenerate triangles (the surface's first vertex thrice): drawn
     before the readback, they raster nothing;
   - drawn indexed: the arena's triangle buffer the index buffer (one per merged object: its arena's), a segment
     `drawIndexed(count, instances, base * 3, 0, firstInstance)` (`segments.elementOffsets` the member's base,
     observed as its table base is), unmerged surfaces alike; the fetch reads the vertex at `vertex_index` (the slot):
     no table read per vertex but the box (`isoDrawn` dropped: the degenerate tail in its place);
   - lines (wireframes) keep their unindexed draws of 6 a line, an item's ends at `base + item` (no page lookup);
     color smoothing and `readArenaVertices` read the range.
   Costs: the upper bound's triangles until the readback (the vertex pages as now), a range allocator per arena on
   the CPU, the arena's buffers bound as index buffer and storage in one pass (both read-only: allowed). Expected: the
   vertex stage near the CPU meshes' (0.76 ms at 10 k: the decoding of the packed vertex the difference), and the same
   for unmerged surfaces (3j3q). Not: draws per triangle page (3 a unit at 10 k: 30 k draws), a compacted index
   buffer per merged object (a second copy of the triangles, 147 MB at 10 k), multi-draw indirect (Chrome's
   experimental feature, not in bundles).
10. **Batches by a scope in the callers, not by the queue alone.** **Proposed**: the callers' loops await each unit,
    so the queue never holds two fields; the scope starts a window's geometries together and runs their fields at its
    end. The others: a two-phase builder (plan all units, then record: a new builder API every visual would follow);
    a flush by a timer (the loop's awaits still serialize). Open: the window's size; whether the per-group loop of
    the units representation takes it too (units not merged: the same fields).
11. **One neighbour grid over the batch, filtered by segment.** **Proposed**: no grid per segment (a prefix sum and
    a dispatch each again); a unit's atoms meet only its own by comparing segments, the cost the atoms at interfaces
    (few). Open: a batch of units far apart (a grid of mostly empty cells: its size bounded by `getCellGrid`'s rule,
    cells grown where sparse).
12. **Ranges per segment, a short one that segment's alone.** **Proposed**: the lists by a prefix sum in segment
    order (complete up to the first segment past the capacity), the slots each segment's own share (built:
    `writeSegmentSlots`), arcs and points by ranges per segment (their counters atomic: unordered); a short segment
    run again alone, as a unit now. Not: one capacity for the batch (a shortfall runs every unit again).

## Questions to answer first

- What a still frame of 1356 arena surfaces costs (3j3q, WebGPU), against the same as merged mesh members: does B pay?
- The GPU time per unit split into fixed (passes, dispatches) and per atom, at 10, 100 and 1000 chains: what A can
  save.
- 3j3q's playback timed in the viewer, after step 5.

## Steps

0. **Measure** the three questions; decide the order of A and B: done (above). B first at the 10 k target.
1. **Tables sub-allocated** per arena: done. An arena's table buffer (`VertexArena.tables`, ranges of words by
   `RangeAllocator`, grown by copying it: the `onVertexArenaGrow` listeners rebind); a surface's table its range
   (`ArenaAllocation.tableBase`, `tableWords`; a table grown or moved to another arena a new range, the old freed on
   rebind); `uTableBase` in the kernels, `uIsoTableBase` in the fetch (texture meshes', lines', color smoothing's),
   the readbacks at the base (`readArenaVertices` from the header's capacities). Two things a buffer per table gave
   for free: the triangle capacity is a uniform (`arrayLength` is the shared buffer's), and a new range's header is
   cleared (a freed range is split and merged: a new header may lie over another table's page ids, which
   `mc-arena-allocate` took for pages of its own and pushed onto the free stack again, the device lost). Nothing
   drawn differently: the Dawn and visual cases, the benchmarks as before. Tests: an arena's table buffer grown (each
   table at its base), a table over a freed table's page ids.
2. **Merged arena members**: done, texture meshes and lines. Built in the units merged visual (it makes each group's
   geometry itself, async ones too):
   - `'texture-mesh'` a merged type (`MergedTypeDescriptors`: no vertex attributes, `localVertexIndex`: its segments'
     `drawBases` 0, each drawn from its vertex 0); `canMergeValues` takes `dIsoArena` for texture meshes and lines; the
     merge key holds the arena (`ArenaSurface.vertexArena`: one vertices and table buffer bound); the object's own
     `drawIndirect` none (drawn per segment, step 3's counts);
   - a member's `uIsoTableBase` a record key, in its segment data (`tSegment` texel 2, the strides of spheres and
     points; `segmentIsoTableBase`), the fetch's base when merged (`isoTableBase`, set first in the vertex stage);
     observed (`memberCells`, a sync of the observed: an extraction again after the commit moves the table without an
     update of the object);
   - a surface kept in its arena by its extractions again (its arena's page size: `reserveVertexArenaPages`), moving
     only where it can't grow;
   - arena lines merged lines of their own descriptor (no item texels or extra textures, `localVertexIndex`): each
     segment drawn unindexed from vertex 0, its ends read through its table base (`segmentIsoTableBase` in
     `lines.wgsl`); the render item item-indexes no arena values (a merged object has no `drawIndirect`);
   - texture meshes with smoothed colors or layers not merged (`maySmooth`, `UnitsRepresentation`): their grids per
     surface; the precompile signatures of merged texture meshes (`getMergedSignature`) alike. Merged since, sampled
     per vertex ([smoothed-arena-colors.md](smoothed-arena-colors.md) step 4); the exclusion kept where a context
     doesn't sample per vertex (`isArenaSmoothingPerVertex`). Texture meshes outside the arena (WebGL's, in textures)
     get neither a merged signature nor a merged visual: `getMergedSignature` takes `dIsoArena` only, the merged
     builder the current context's compute isosurfaces (`isComputeIsosurfaceSupported`, after a backend switch too).
   Measured (still frames, `merging/chains-*-molecular-surface-arena`): 10 k units 4.75 -> 3.10 ms (the submission
   5.4 -> 0.18 ms; add and commit 1.6 s -> 51 ms), 1 k units 0.93 -> 1.23 ms: the opaque pass on the GPU (1.06, 2.88
   ms) the upper bounds' vertices, step 3's. Tests: Dawn, units of one arena merged as each alone (the pixels within a
   level), a member's table moved after the commit into its segment, picked through the canvas (the chain under
   the pixel, its atom near the hit), units of two instances (an assembly) merged as each unit alone, the wireframes of one arena merged as each unit alone
   (each segment's lines from its page table: fails with the object's table base). The Gaussian GPU visual cases fit to the helices'
   bounds (a merged object's sphere of its members' against two objects' on WebGL).
3. **Counts without a relayout**: done. Per member the count its segment draws (`Merged.drawnCounts`, cells of
   their own for arena members): its count read back (`drawIndirect`, a record key; the upper bound `drawCount` until
   then and after an extraction again, `bind`), none while its arena is not the object's (its shared values': drawn
   from their buffers, until an update regroups it). Read where the arguments or the table base changed (observed: a
   readback lands without an update of the object), all members where the object's arena changed; a change advances
   `cullVersion` and the member's `memberChanges`: the CPU lists culled or built whole again (`cull`, `uncull`), the
   culler's segments (`segmentDraws`, its layout key) written again. The layout stays `drawCount`'s: drawn from vertex
   0 (`localVertexIndex`), a count needs no bases; an upper bound exceeded comes as a geometry of another count with
   the visual's update, a relayout there. Measured (still frames): 10 k units 3.10 -> 2.49 ms (the opaque pass 2.88
   -> 2.28 ms), 1 k units 1.23 -> 0.96 ms (0.93 unmerged; the opaque pass 1.06 -> 0.80 ms): short of the 10 k target
   (the CPU meshes merged 1.03 ms), the GPU's opaque pass left. Dawn: the counts read back below the upper bounds, each segment's; a
   member's count 0, its pixels gone and the others' the same, the layout's cells unwritten, restored the same image;
   a member in another arena drawn none, back once in the object's.
4. **Benchmarks and visual cases**: `merging/chains-10k-50-molecular-surface-*` (the target: about 1 ms, as the CPU
   meshes merged), the 1 k case, the frames of many chains (no slower); the surface visual cases merged on WebGPU.
   The gap at 10 k, measured: the GPU's opaque pass (2.27 ms, the CPU meshes' 0.76; a 128 px canvas no faster: the
   vertex stage). The arena drawn unindexed, 36.7 M vertex runs for 12.2 M triangles (the CPU meshes 11.3 M triangles
   over 5.66 M vertices, indexed: the vertex cache's reuse). Split by hacks of the fetch (geometry wrong: about):
   the triangle's word read from the arena about 0.4 ms, the triangle page id it waits on 0.35, the vertices' data
   0.15, the table's header words nothing; the rest (1.30 against 0.76) the runs and their decoding. Done: the
   triangles hold their vertices' arena slots (the vertex page looked up as emitted, not as drawn: 2.27 -> 2.20 ms;
   `readArenaVertices` maps them back to the surface's): the triangle pages an index buffer as they are. Open:
   indexed draws (decision 9).
4b. **Indexed draws** (decision 9): prototyped (each surface's triangles one page of 4096, its first index read with
   its count, the merged segments drawn indexed from the arena's buffer; the image as each unit alone, Dawn): the
   10 k case's opaque pass 0.58 ms for 75 % of its triangles (the rest not drawn: their page id not yet read, 4
   arenas at that page size), about 0.77 ms for all, the CPU meshes' 0.76; the frame 0.88 ms. Done:
   - a triangle buffer per arena (`VertexArena.triangles`, storage and index usage), ranges by `RangeAllocator`
     (`triangleRanges`, grown by copying it: the listeners rebind); a surface's range `triangleBase`,
     `triangleCapacity`: 1.5 times the estimate (at least 1024), without one the cells' most (at most 256 K, a quarter
     of the storage buffer limit); at the limit halved until one is free (the surface then short, `arenaFull`);
     trimmed to the count once read back; an extraction past it again into a range for its count;
   - an arena's room counts its triangles (`hasTriangleRoom`): a closed surface has twice the triangles of its
     vertices, so its triangle buffer reaches the storage buffer limit before its vertex pages run out;
   - emit writes a triangle's three vertex slots into its range, a tail kernel (`mc-arena-tail`) the rest degenerate
     (draws of the upper bound); the case counts after the 4096 words of `triTable` (the bricks variant's 8 storage
     buffers, the core limit);
   - triangles drawn indexed from the range's first index (`DrawIndirect.firstIndex`, `drawArgs[2]`), the vertex's
     slot `vertexIndex`; merged, a segment's element offset its member's first index (arena members alone), the
     arena's triangles the index buffer (`isoIndices`); lines unindexed, their ends read from the range
     (`sIsoTriangles`); the readers (`readArenaVertices`, color smoothing) read the range.
   Found: a member's cells written after the commit (the count read back, a range or table moved by an extraction
   again) reached a merged object only with a mark: Canvas3D applied changed values (`Scene.updateChanged`) only when
   marking. A merged surface extracted again drew its old range, whose triangles' pages were taken by others (the
   GPU surface visual cases garbled since step 3; step 2's table base moved the same, unseen). Canvas3D applies them
   before a frame and an image, of the merged objects alone (`Scene.updateChangedMembers`); the frame drawn by what changed them (a readback settled:
   `requestDraw`), not forced (a mark's values drawn by its marking alone). Measured (still frames): 10 k units 2.49
   -> 1.08 ms (the opaque pass 2.28 -> 1.09 ms; the CPU meshes merged 1.03), 1 k units 0.96 -> 0.42 ms (0.25 on the
   GPU); 3j3q's molecular surfaces at 8 Å (one merged object, 465 k triangles) 0.37 -> 0.35 ms, the opaque pass 0.13
   -> 0.05 ms (the upper bounds' 774 k triangles drawn before). Dawn: the readers' triangles from the range, an
   extraction past the estimate again into a range for its count and trimmed, a surface moved to another arena for
   the triangles' room, a merged member's count changed after the commit in the canvas's next image, a triangle buffer
   grown with ranges in use (each surface's range kept, its triangles copied: read back the same, of its own
   vertices); the visual cases on all backends.
5. **Smoothed colors as parts** of merged layers (decision 8): done, by
   [smoothed-arena-colors.md](smoothed-arena-colors.md) step 4.
6. **A, measured first** (done): the fixed cost per unit split (1000 chains of 50 atoms, `--gpu-timing`, a CPU
   profile; Chrome, RTX 4070 Ti):
   - **The frame is the GPU's**: 310 ms, the GPU busy 272 ms of it (0.27 ms a unit); the CPU's recording about
     0.14 ms a unit (the field's 0.074, the extraction's 0.063: kernels and bind groups looked up, passes begun,
     submissions), hidden behind the GPU; the rest of the CPU's time idle, waiting on the GPU. Dawn's validation
     skipped (`skip_validation`): the same.
   - **Not the dispatches' launch**: a pass of one trivial dispatch costs about 1.2 µs a unit (candidates, allocate,
     tail); the unit's 30 or so dispatches at most 40 µs of the 270.
   - **The latency of dispatches that fill a fraction of the GPU**: a pass's time hardly grows with the atoms (50,
     200, 800 atoms a unit: circles, one dispatch, 34, 37, 48 µs; the field 96, 110, 178 µs; neighbours 17, 20,
     23 µs): a dispatch of a few workgroups takes as long as its longest thread's loops (a circle's neighbours, a
     cell's candidates), the GPU's other units idle, and the dispatches of a unit wait on each other. A batch pays it
     once: 1000 units of 50 atoms are one dispatch of 50 k atoms' threads, by the cost per atom (0.18 µs) about 9 ms
     of the 272.
   - **What a batch saves**: the GPU's 0.26 ms a unit, its latency (6b, 7); then the CPU's 0.14 ms a unit is the
     frame (140 ms at 1000 units), cut by recording a batch's kernels once (6b), not by the scope alone (6a: the
     submissions and the queue's turns per window, a small part). The maps: one a unit, not awaited one by one; a
     batch's one map saves their callbacks, not the frame.

   Then:
   - 6a. (done) the batch scope and the windows in the merged visual and the units representation; each field still
     alone (no kernel changes). `openComputeBatch` and `joinComputeBatch` (`gl/compute/batch.ts`): a member joins
     synchronously, waits before its work, or leaves; the batch runs once every member waits or left and the scope is
     closed, in the order they joined. A builder opts in (`batched`: the molecular surface's texture mesh and
     wireframe); `computeArenaMolecularSurface` joins and waits before its field (an extraction again alone). The
     merged visual starts a window's geometries (`ComputeBatchWindow`, 1024) and applies their segments in the groups'
     order once all are made; a part's probed first segment (a props change) is made alone, the batch closed first (a
     member awaited inside an open batch waits for its close). The units representation's per-group visuals alike, by
     kind. Tests: the scope (quick); the merged visual's and the per-group visuals' window order, and a window with a
     failing geometry (its others made, disposed; the groups kept). The merged Dawn tests unchanged (merged against
     per-group, both windowed: each field still alone, as made one by one). 1000 chains of 50 atoms: 331 ms a frame
     against 313: a window's inputs are built before its fields run, the CPU's part no longer overlapping the GPU
     (windows of 64: 316 ms). After 6b the GPU's part is small; a window started while the one before runs then
     takes the overlap back;
   - 6b. (done, by stacking: the design's segment kernels not built, see below) a batch's units one field, the
     extraction still per unit (`computeBatchedMolecularSurface`, `visual/util/molecular-surface-batch.ts`):
     - **Stacked, not segmented**: the units of one probe and resolution placed one above the other along z in one
       grid, each a slab of whole bricks (its own grid's z and a gap of its reach, twice the largest SAS radius, the probe and 4 cells, and 2
       cells, so no atom of one sees the other's cells or atoms), x and y the units' largest; its atoms moved into its
       slab. The field's kernels unchanged: neighbours, circles, bricks and the field are one dispatch each over all
       atoms (the latency paid once). The cost: the slabs' padding cells in the coarse grids, and a unit's atoms near
       another's slab compared (none within reach, by the gap). The design's segment table, a segment per atom and the
       neighbour filter (decision 11) not needed for this; ranges per segment (decision 12) not built: one capacity
       for the batch, its needs the sum of the units' (each unit's estimate, or its last needs by key).
     - **Per unit**: its atoms' range and its bricks' index range (`segments`); after the bricks' prefix sum a kernel
       (`ses-brick-segments`; the slots since each segment's own share, `writeSegmentSlots`, its plan's bricks and a
       layer, `getSegmentBrickSlack`) writes per segment its first kept slot and count into the brick meta (at
       `metaSegments + 2s`: the emit kernel at the core limit of 8 storage buffers, no binding added), a record of its
       needs (its slots, marks, the counters' share) and its extraction's indirect arguments. Its extraction reads its
       slot range and adds its slab's brick origin (`IsosurfaceBrickSegment`: a define of its own, the kept kernels by
       variant), reads back its record with its counts (`alsoRead` at an offset).
     - **Limits**: a batch's z at most 16 K cells (f32 positions), its bricks 4 M; split into stacks by them. Not
       stacked: a unit the GPU can't compute alone, an empty one (alone, as before).
     - **Needs**: a stacked unit marks more bricks than alone (its atoms' reach beyond its grid, in its gap): its
       stacked needs kept apart (`stackedBricks`). A batch short of a capacity is not a unit's overflow: its units run
       again alone (their needs then their own).
     - **Found**: the extraction's kept kernels were keyed by call site only, a variant's defines kept for the next
       call: an extraction again alone used the segment variant (no surface, extracted again every frame). Keyed by
       variant now.
     - Tests: Dawn, a merged visual's three chains stacked as each chain alone (triangles within 0.5 %, their
       centroids and bounds within 0.05 Å); fails with the origins wrong. Open: a batch short of a capacity (its units
       alone) on a device.
     - Measured (1000 chains of 50 atoms): 191 ms a frame against 313 (331 with 6a), the GPU 60.7 ms (272 before), 2
       fields a frame; the extraction per unit is most of the GPU's part left (count 21 ms, emit 27 ms over 1000
       units): step 7.
7. **A's extraction** (done): one count, allocate and emit over all segments' bricks (`extractArenaIsosurfaces`,
   `extractIsosurfaces`):
   - **Per unit its parameters** (`IsosurfaceSegment`: its table, vertex pages, range, grid, origin, box, transform and
     its adjoint) in a range of its arena's table buffer: the emit kernel at the core's 8 storage buffers. Written into
     a buffer of their own and copied in command order (a write to the table buffer comes before the commands
     recorded so far, which may still read a freed range there); the range freed after the commands.
   - **The kernels** (`dSegments`): the count and the emit over all kept bricks (the field's dispatch), a workgroup's
     unit that of its slot (a binary search over the units' first slots, `findSegment`), its grid, origin, table, box
     and transform from its parameters; in the count read once a workgroup (the table is atomic there: its loads by
     every invocation took 13.9 of the frame's 26 ms on the GPU, then 0.7); the counts reset by a kernel
     (`mc-arena-reset-segments`), the allocation one invocation over the units in turn (`mc-arena-allocate-segments`:
     their pages from one free stack; not a workgroup per unit, which would race on it; 1 ms for 1000; the
     stack's size in a private variable from unit to unit: through the buffer, Metal's compiler read it stale), the
     tails a workgroup row a unit (`mc-arena-tail-segments`).
   - **Draw arguments and counts**: the allocation writes per unit a record (its table's header, its first index);
     its draw arguments copied from it (the drawn count and the first index: the instance count is the render
     item's, written once), the records, the arena's free count and the field's records read back in one map.
   - **Grouped** by arena and primitive (one vertex, triangle and table buffer, one variant): a unit alone in its
     group extracted alone (its segment's own dispatch, as 6b). The others' bricks skipped (no table).
     Found: "skipped" was the CPU's alone. Every kernel (reset, count, allocation, emit, tail) took the units of the
     other arenas as its own, their table words beyond the buffer (robust access: clamped onto other tables or
     dropped), so a batch of units in two arenas (small and large pages: units of different sizes, 3j3q) drew garbled
     surfaces, and its allocation's loops over garbage counts hung a device (3j3q at low quality). Each kernel now
     skips a unit of `IsosurfaceSegment.noTable`. Not caught by the tests: their batches of one arena (units of one
     size). Test: Dawn, a batch of two small chains and a large one (two arenas) merged as each unit alone.
     Found (3j3q, a quality switched with the memory short): a member moved to another arena by an extraction again
     (no arena with the room: "the most the arenas give") stayed in its part, its object never split (the parts
     regrouped only by a level's change, keyed by their shared values), so it drew none, also at a coarser quality;
     the object drew from its first member's cells, so that member moved switched the whole object to the other
     arena's buffers (the others garbled). Fixed as above, and the first extraction after a switch reserves for the
     new grid (the last count scaled by the caller's estimates), not again for the finer surface it was. Test: Dawn,
     12 chains, a resolution beyond a capped memory and back: the objects by arena, every unit's table its own, then
     every unit drawn whole, the arenas not grown.
   - **The CPU's per unit** after it, the frame's limit (profiled): the kernel requests' keys computed for every
     unit's preparation (16 ms a frame at 1000 units: kept by the request now, `getIsosurfaceKernels` the same
     requests for a variant), the GPU support asked twice and the field's grid laid out twice per unit (kept per
     context, laid out once).
   - Tests: Dawn, the batch's surfaces as each unit's own (6b's test, now through the batched extraction), the
     wireframes' lines alike (per group, batched); each fails with the units' transforms wrong.
   - Measured (`frames/molecular-surface/*`, Chrome, RTX 4070 Ti; before A, step 0): 1000 chains of 50 atoms 34.8 ms
     a frame (313; 6b 191), the GPU 13.5 ms; of 200 atoms 81 ms (296 on the GPU); of 800 atoms 260 ms (406), the GPU
     191 ms (the field and circles per atom); 100 chains of 200 13.9 ms, 10 of 200 4.5 ms. 3j3q at 8 Å 479 ms (972),
     the GPU 354 ms: the circles 237 ms, the work per atom of atoms the grid can't resolve (step 0's finding).
   - Left per unit on the CPU (1000 chains of 50: about 35 ms a frame): the visuals' updates, the units' inputs
     (their boundaries), the reservation of pages, GC. Cut since (profiled): a unit's boundary of at most 98 atoms
     without the 49 directions' pass (`getBoundary`: the box of the atoms' balls, the sphere about its center; 10 ms
     a frame), the color smoothing's kernel requests the same every call (their pipeline keys kept: they missed per
     unit), the reasonable resolution without a copy of the props (`getReasonableResolution`), a unit's compute input
     in one pass (not the CPU's compact copy first), a sphere's copies sharing its extrema points (`Sphere3D.clone`,
     `copy`, `expand`: never written in place; a copy of each point cloned four times a unit and frame), the
     surface's kernel list kept by primitive and batch. Per frame (the difference of 15 and 5 frames' profiles: the
     merged object and its members' spheres made once, not per frame): about 19 MB allocated against 31, the JS of
     the update about 8 ms. Measured: 1000 chains of 50 atoms 28.5 ms a frame (34.8), of 200 atoms 73 ms (81).
8. A's benchmarks (`frames/molecular-surface/chains-*`, 3j3q: step 7). The NPC's build, measured (a CPU and a sampling
   heap profile, WebGPU, resolution 3): the paths as chosen and all on the CPU build alike, the units' own work, not
   their path's. Per unit made small: the circle pass's marks by the unit's span of indices (they were by the model's,
   two arrays of 525 KB a 4-bead unit), its arc and point lists by its atoms, the marching cubes' chunks by a banded
   field's kept bricks (an extended chain's box gave chunks of up to 262 k vertices) and at least 128 vertices (1024),
   the field given its two props (a copy of all of them). Built in 9.7 s against 12.0 (all on the CPU 11.0 against
   13.5), at 1.3 in 20.5 s against 23.4 (24.7 against 27.6). The marching cubes read a banded field's kept bricks
   through their table, not the space's `get` (a closure per field: a float it returned boxed where its call was not
   inlined, about 3.8 GB of the run's 14.6 GB allocated; `interpolate`'s values stored into a scratch array, too
   large a function to inline a read): 8.7 s (all on the CPU 9.8), one large surface as before (`mc/molecular-surface`
   on the CPU within 4 %). The CPU field's neighbour arrays (17 a unit) from a pool of finished calculations' (at most
   4 sets of at most 1024 neighbours, about 140 KB each: never released, so bounded): 8.0 s (all on the CPU 9.1), one
   large surface as before. A member's part found by comparing its values' cells with the part's shared values
   (`sharesMergeKey`), not by its merge key (computed in full for every new member's values: sorted keys and a string
   of several hundred characters, about 1 s and 1 GB): 7.6 s (all on the CPU 8.6). Left, by the profiles: the CPU
   fields' own work; a member's values made whole (`createSegment`: about 150 cells, its color texture and empty
   layers, about 2.9 GB and 1.4 s) where its record keeps its own cells only:
   [merged-member-values.md](merged-member-values.md); its meshes' member values over a template: 7.2 s (all on the
   CPU 8.2).
9. **A for the Gaussian surface** (done, above): the density kernels in the brick layout (`dBricks`: a cell's slot,
   the quads' centers per atom as each unit's own grid places them), the marks of the footprints (`gd-mark`), the
   brick write (`gd-brick-write`), the molecular surface's slots, args and segments kernels shared
   (`computeGaussianDensityBricks`); the batch in `gaussian-surface-batch` (the batch scope joined in
   `computeArenaGaussianSurface`, the requests collected by `collectBatchRequest`, shared with the molecular
   surface's: a run's members of any kind counted, each kind's batch queued once all are in). A unit alone keeps the
   dense texture (a batch of one, an extraction again). A unit's capacity its slab's bricks the first time, then what
   its key last marked (with a tenth more and a layer, `getSegmentBrickSlack`), its own share of the batch's slots
   (one short takes none of the others': it alone extracted again, not the units after it in the stack); a batch's
   kept bricks at most 16 K (its scratch 128 MB), its stack chunked as the molecular surface's. A batch's units share
   the resolution, the radius factor and the smoothness (one isolevel, one reach).
   - **The CPU cutoff** (a unit under 100 k cells and 5000 atoms on the CPU, for a unit alone's 6–7 ms): none for
     units of a structure of 32 to 10 k symmetry groups (`isBatchedSurfaceScale`), batched. Measured (1000 chains,
     resolution 1, a frame): 5 atoms 25 ms against 84 on the CPU, 15 atoms 31 against 138, 50 atoms 31 against 312.
   - **The molecular surface's cutoff** (`40 × resolution²` atoms, at most 100) follows the same rule: off for units
     of 32 to 10 k groups, single atoms on the CPU. 1000 chains at resolution 1 (`frames/molecular-surface/chains-*`):
     5 atoms 22.6 ms against 295, 15 atoms 24.8 against 837. Above 10 k groups what a GPU unit keeps (its visual's
     state, its arena surface) costs more than the CPU's merged meshes: the NPC at resolution 3 with no cutoff built in
     27 s against 14, its first frame 14 s against 1; with the bound, as before (13.8 s, 1.1 s).
   - Tests: Dawn, a batch's surfaces and wireframes as each unit's own (the dense texture's, resolution 0.5: the chains'
     surfaces on the GPU), within the tolerance of the molecular surface's batch.
   - Measured (`frames/gaussian-surface/*`, Chrome, RTX 4070 Ti): 3j3q at 1.3 Å 173 ms a frame (391), the GPU 64 ms
     over 23 batches; 1000 chains of 50 atoms 31 ms (312 on the CPU). In the viewer 3j3q at low, lower, low: 614,
     342, 395 ms (the molecular surface 671, 302, 358).
   - Open: a test of a short unit extracted again alone (its bricks beyond its needs: a trajectory's growing unit).

## Not in scope

WebGL; merging CPU meshes (merged objects do); a structure-wide surface (one surface for all units: picking, layers
and updates per unit lost).
