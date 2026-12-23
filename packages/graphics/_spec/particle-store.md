# Particle page store

A slot list's targets drawn as merged objects over the same store pages
(`repr/particles/representation/target/paged.ts`, its marks in `paged-marks.ts`, its layers in `paged-layers.ts`;
`page-store.ts`), culled and composed on the GPU: a step of the view costs the pages it changes, not the list.

## 1. The store

- **Pages by start**: a page of the slot list is a block of store pages, added and let go by the list's changes
  (`ParticleSlots`' `pagesFrom`: added, removed, posed, retargeted); a posed page is let go and added again in place; a
  retargeted page keeps its block (its slots, poses and target ids the same) unless an id is newly mapped (its particles
  were skipped when the block was written), then it is written again. Why: a view's step writes what it changed.
- **Layers by store index**: colors, markers and the overpaint family are textures indexed by a particle's store index;
  a page written uploads its ranges alone. Why: a layer of millions is never uploaded whole for a page.

## 2. Members

- **A target a member**: a pool of records, one a target, the last of no geometry, made with headroom (half again the
  store's members, at least 16, at least the catalog's targets). Why: an object is made once, not as targets arrive.
- **An object a merge** (`getStoreObjectKey`): a store's members are one index space (a run names a member, a page's
  poses are composed whatever its targets), drawn by several merged objects over the same pages. A member is of the
  object of its kind (of several where its stages are, below) (spheres; a mesh: a structure's or sites' made on the CPU,
  a shape's own; a trace's tube; a surface made on the GPU, in the vertex arena) and of what a merged object is one of:
  a tube's finest grid, a surface's arena; never its levels (a member's stages its own, its rows'). An object's pool
  holds a record for every member of the store, the empty one for those not its own (their reach below 0: the prediction
  gives them no sphere, its records draw none of the member's stages). Why: flat lists group members by merge key, so a
  store of one object drew one kind, the ranges and the grid of its first member (a cartoon's quality by the targets'
  order, `cartoonLodMemory` without effect); the empty records spare a map from a store's member to an object's. A
  target of no kind a store draws is left out of its runs.
- **A surface made on the GPU: a record's cells read again, its levels tables of one member**
  (`paged-surface-levels.ts`). A record's cells are its pool's, not its surface's: what a surface writes once extracted
  (its count, its table's base) and its arena's buffers (others once the arena grew) are copied again (`refreshArena`),
  a member awaited until its surface is final. The surfaces an update's members want are made together
  (`createTargetBatches`): their GPU work recorded in batches, a readback a batch, a yield between batches while nothing
  is drawn; members made on the CPU one by one, a yield between them. Why: one a target in turn waits a round trip to
  the GPU each, milliseconds in a browser: 3,216 targets 10 s against under 1 s batched. With levels of detail a member
  is its coarsest level's surface; a finer level is a surface of its own, of all the target's copies (a member is a
  record over the pages: no near copies), made where the cull's draw records counted copies at it (`paged.wants`: read
  back, no copy on the CPU; a cull not told, a new view's or one within `PagedWantsMs` of the last, asks its owner for a
  frame after it, `late`: a view at rest draws none by itself; records read back after a pool member was given another
  target are not told, `mapping`: they name the targets before). The record's levels name per level the finest surface
  made at it or coarser: its range of the arena's triangles and its page table (`LodLevelsValue.isoBases`, read in the
  shader by the list's level). Why: one object draws every level from the cull's regions by target and level, nothing is
  dropped where a level is not made (`levels-of-detail.md §1`), and the objects a type has stay few.
- **Such a list has no level finer than it makes** (`getTargetLodFirst`, `lodFirst`): its levels start at the finest
  grid any target of its quality is made at, the same for all of them (a quality by size: its structures' one grid, the
  finest of all with sites, theirs by their count). Why: each copy has a slot of a level's region, made at or not; one
  count for a list, as it is in its merges. Another first grid (the quality changed, sites gained) makes the list's
  levels again. A target thinner than the first grid is made at the coarsest of all that holds it (`fitSurfaceLevels`),
  its finest whatever the quality's: the levels after it are drawn by none. One no grid holds is its octahedron near
  too, and so is a blob surface whose quality's grid does not hold it.
- **A blob surface's grids are by the size of its blobs** (`getSurfaceTargetGpuLevelGrids`), the others' the same for
  any: from the finest quality's grid coarsened to the blobs (`adjustBlobSurfaceResolution`; as it is without
  `adjustResolution`), each twice the one before, to the blobs' coarsest; two at least. A level is made at its grid as
  it is (`adjustResolution` off in its props). Why: blobs are far larger than atoms, so an atom's grids are cells for no
  detail; by the options alone, not a target's, so that a list's levels merge. The finest with the quality by size is
  finer than a structure's: a protein is a few blobs, angular close up.
- **A level past the GPU's limits is made at the next coarser grid that fits** (a blob surface's told before by its box
  and count, `getBlobSurfaceGpuResolution`, and where its field is found larger; a molecular surface's by trying,
  `getMolecularSurfaceTargetCoarser`), drawn over its own range. Past them at every grid the target is the CPU's from
  then on, its octahedra drawn till its surfaces are made; a surface without levels is the CPU's at its grid, its other
  grids the GPU's still. Why: what draws the levels draws surfaces of the arena alone, so a CPU's mesh among them is
  never drawn and its octahedron stays, near too; without levels the grid asked for is what is asked.
- **A turn's finer surfaces are one batch, bounded by their number and their targets' elements**
  (`StoreSurfaceLevelsHost.openBatch`, `getTargetSurfaceCost`): those of a grid and radius in one density and one
  extraction, their counts one readback. Why: one by one each waits for its own readback. Why not bounded by the grid
  alone: a coarse grid's cells cost next to nothing, a target's elements are gathered and uploaded for each surface, so
  a turn made all of a view's surfaces, hidden targets' too, which a later turn no longer finds wanted. One of a batch
  that fails leaves the others their targets'; one alone at its grid, or extracted again, has its density in the half
  float texture, a batch's in f32: they differ by its rounding.
- **A level of a grid too coarse for a target is made at the coarsest that holds it** (`getTargetSurfaceFit`,
  `fitSurfaceLevels`; on the CPU the level before drawn on): within its thinnest extent, and where its atoms' radii need
  no offset of more than a quarter of the grid (next). Why both: the box of a chain of beads or of loose atoms is as
  wide as a compact target's, but each is smaller than a cell and lost, up to all of a copy. A blob surface's by its
  extent alone: a blob is of many atoms.
- **The atoms' radii are offset on a coarse level by what its grid needs to hold them** (`getAtomSurfaceFit`,
  `lodRadiusOffset`; none on the finest made, which is as asked for, as on the CPU and without levels; besides a
  Gaussian's `radiusOffset`; none at 1 and 2 Å): till the share of their surroundings filled within a cell
  (`getSurfacePointsFill`, by the radii the surface is made with: the size theme's and `radiusOffset`) is 0.3, a
  molecular surface's 0.5 (it thins at a coarse grid). Why: so filled, chains, coils and packed beads are drawn at about
  the projected area of the surface at 1 Å; kept at the grids that hold them as they are, the yeast cell's chains of Cα
  took up to five times the frame. At most a quarter of the grid: a level is off by half of it at most, and atoms far
  apart would grow to many times their size. A compact target needs none or tenths of an Å. Not by the probe: it closes
  crevices, measured not to keep atoms apart. A few points are looked at, so that thousands of targets take a fraction
  of a second, but one in 32 of a large target's at least, else a compact one's neighbors are missed.
- **A member's bounds reach as far as its levels' surfaces** (`getSurfaceLevelsReach`): its octahedron's are of the
  points' spheres, the surfaces drawn culled by them larger by the size theme, the offsets and a level's along its
  normals. A CPU mesh's by its levels' vertices as drawn; a GPU Gaussian surface's by its atoms' spheres and their
  offset. Why: a copy at a view's side was gone with part of it in sight.
- **A surface of no triangles draws no level** (`hasTriangles`): a thin or sparse target's may be empty at a coarse grid
  within its extent; the next coarser level's is drawn, the far octahedron at the latest. Why: its copies were gone.
- **Off the store a flat list's GPU surfaces are drawn by the same levels** (`resident-levels.ts`): a target one member
  of a merged object, its octahedron with all its copies, each resident once; a finer surface has no copies and is drawn
  by the member's levels, so a level made or let go writes that row and no copy. Its surfaces are all made in its
  octahedron's arena (`reserveVertexArenaPages` `beside`), whatever their size's pages. Why: an object draws from one
  arena's buffers, and off the store a second object would hold every copy again. A surface that gets no room there is
  let go, a coarser one in its place, and made again once there is (`StoreSurfaceLevelsHost.room`): kept elsewhere it
  was memory nothing draws, its target an octahedron for good. Colors by vertex, a surface's own, keep an object a
  level. `gpuCulling` `auto` culls them on the GPU whatever their count (`MergeableEntry.gpuCulling`): one rule, a small
  list paying about 1 ms a frame. Then the levels its views want are read back (`MergedWants.drawn`,
  `InstanceCopySchema.nearest`): the cull keeps each target's nearest copy drawn, a word a target, read once in a while
  and told a cull later. Why: a search of the copies on the CPU was up to half of a frame's CPU time. A target whose
  copies are all hidden is not told. Culled on the CPU, it is the search still.
- **A pack's atoms are read on the GPU, as the pack has them** (`PackedAtoms`, `atoms-gather`): a surface of quantized
  sites, in a batch or alone, gets positions, radii and groups decoded by a kernel before the field's own (a blob
  surface's groups its atoms' indices, not written), which structure units share unchanged. A batch of blob surfaces is
  of packed atoms or of gathered ones, not both (one buffer, filled one way). Why: gathering them for each surface was a
  good part of what a zoom waits for. Off the store a list keeps the atoms its finer surfaces asked for
  (`PackedAtomStore`, 8 bytes an atom of a target, not of its copies; radii, probe and size theme apart, so none uploads
  them again): a target coming back near uploads nothing. Let go of with the list for good: a surface still being made
  then takes its own. Without room in one binding, then, on the page store and for the octahedra they are uploaded a
  field. What a field's plan needs of the atoms on the CPU (a box, the largest and mean radius, the bins a blob
  surface's estimate counts) is kept once a target, not counted a level. Sites not quantized and structure targets are
  gathered on the CPU.
- **A target's points are measured once** (`measureSurfacePoints`): its octahedron, its start and its radii from two
  passes over the pack's integers, kept by the sites. On the CPU: a few numbers a target, needed there at load. An axis
  its points have no extent along (flat, in a line) is across the others, not x, y or z: those may lie in their plane,
  an octahedron of no volume.
- **A unit of a molecular surface batch reserves the bricks it can mark where it is small, and larger units come first**
  (`LeastSegmentBricks`). Why: an estimate by the atom is short for a single one, and a field marks bricks below its
  grid, in the slab before its own: a unit short of them is made again alone.
- **Single-atom targets are made on the GPU too**. Why: an ion has millions of copies; as a CPU mesh they were an object
  of their own, whose nearest copies the CPU searched at each zoom.
- **Its octahedra are made in batches, the event loop let go on between them** (`target-batches.ts`): the targets
  started in a turn (30 ms, `OctahedraBatch` at most) extract as a brick each of one extraction, with one readback;
  their objects are made a turn's share at a time. Why: an extraction a target was thousands of submissions and one
  block of seconds. One target's own copies are not split: a list of very many still blocks for them. Its copies are
  placed by the particles' poses (`isPosesGeometry`), no matrix or grid a copy made on the CPU.
- **Spheres are made in turns too** (`TargetBatches.step`), and what an update replaces is drawn till what replaces it
  is: the surfaces of targets now spheres, of targets gone and of finer levels let go, and the store's object where a
  list goes on or off it, are retired (`createRetired`), returned in turns once the canvas has committed the new objects
  (`Representation.takeObjects`); by a timer only where nothing says it draws them. Why: frames are drawn between the
  turns, and till the whole state's update is done, of the objects before, whose copies would be missing. Both are held
  meanwhile.
- **Its small surfaces are drawn by size, not by target** (`IsoClasses`, `dIsoClasses`): a level of at most 8, 16, 32, …
  2,048 triangles is of that class, up to its target's limit (`lodClassTriangles`: `auto`,
  `LodLevelsValue.classTriangles`), and the cull appends its copies to a region a level and class, one unindexed draw of
  the class's triangles, a surface's missing ones degenerate; the vertex stage reads the copy's surface's triangles from
  the arena's. Why: a draw a target and level was most of a frame's CPU time with thousands of targets. Larger surfaces
  keep a record each: such a draw has no index buffer, so it shares no vertices. Where that pays goes by the targets
  (thousands: a higher limit; a hundred: none to gain), so the limit is a param, in the member's levels: another lays
  the object's draws out again, no surface made again. `auto`: 512 from 2,000 targets of an object on, else 128
  (`getIsoClassTriangles`). A surface is of a class once its count is read back. It binds one storage buffer more to the
  vertex stage (6, and the data pages, of the core limits' 8). On the page store the same param and default: a stage row
  carries its class (`StageClassShift`, set by its object's limit), and the cull writes its copies to its object's
  region of the level and class (after the ghost's, `uClassBase`); the args kernel writes a class record each, drawn
  unindexed after the members' (a list a level, both phases). The stage's own region keeps its count (one slot, none
  written), its record no indices: the wants read a member's finest level drawn from it. Its room the class region's
  (the rows' rooms summed), so a row moving into a class has room for its copies at once. Bound: a store surface's 5, a
  data page, its copies' markers, the triangles: 8, so no classes while its copies have layers of their own (one more;
  its stage rows written again without). None drawn where the cull has no class regions or culled nothing: the class
  records written 0 each dispatch.
- **Its spheres and tubes are drawn by size too**, on the page store and off it (`getItemClassSizes`, `dItemClasses`): a
  stage of at most 8, 16, 32, … items (a sphere level's spheres, a tube's points; from a 2^13th of the largest where
  that is more) is of that class, the classes doubling up to the object's largest member, at most `StoreClasses`, so no
  member keeps a draw of its own. A class record is indexed, the shared indices from item 0 (a tube level's pattern's);
  the vertex stage reads its copy's member's first item and count (segment texel 12) and drops the items past it, so it
  runs for its class's items, at most twice its own or the first class's (8). Why: close up every target is in view at
  every level, a draw a target and level tens of thousands a frame (off the store the CPU cull draws only targets with a
  copy that passes, which the store, GPU only, cannot); measured cheaper for all the wasted vertices (a cell's cartoon
  close up 14 ms on the store, 24 off it). Only in an object of `AutoItemClass` members (500) on: fewer save few draws,
  and the vertices cost by the copies all the same (100 members' cartoon close up 47 ms by class, 22 without; 850 the
  same; 3,200 less by class). No storage buffer more. Off the store the cull's own class regions, as its small surfaces'
  (`merged-culler.ts`), and `gpuCulling` `auto` counts a level's classes, not its targets, as draws
  (`getCulledDrawCount`): from 50,000 copies on the GPU culls whatever the targets (3,216 targets' cartoon of 196k
  copies whole 14.3 ms on the CPU, 4.7 on the GPU; a yeast cell's 5,639 targets as spacefill close 15.2 ms a draw a
  target, 5.2 by class). A classed stage's raster is predicted still (the raster's regions are not classed), its chunks
  sized by its level's count, not its record (0, the class draw's).
- **Off the store the cull's regions have room for every copy at the coarsest level alone**
  (`MergedCullerLimits.regionSlots`, `RegionRoom`): a finer level's for a share of its copies and what a cull read back
  needed. A copy without room goes into the coarsest level's region (`CulledRegionAnyLevel`), drawn coarser until its
  own has grown, never left out. Why: a slot a copy and level is most of a gigabyte for tens of millions of copies, of
  which a view draws a few percent. Spheres as surfaces: their raster's regions have rooms of their own, the coarsest's
  for every copy too (a raster copy without room stays the raster's where its spheres are small enough there), and a
  copy in two levels without room goes once, whole. Surfaces' counts are read with what their list wants, the others' by
  the culler after a cull, one read at a time, as pending work: a still view is drawn again once the regions have grown.
- **On the store a region past its room is laid out again in the frame** (`paged-cull-relayout`): its regions start with
  room for a share of its copies (`PagedRegionRoomShare`), none for every copy at a level. After a phase's cull the
  counts are compared with the rooms; where more copies fit than were written, the regions are laid out one after
  another by the counts and the cull runs once more over the same groups (indirect: none past a room, no workgroups);
  the rooms then grow by the counts read back, as before. The second phase moves only the regions without room, past the
  first's slots, which the first's records still draw. Why not the coarsest level, as off it: a slot for every copy,
  held always, is a quarter of a gigabyte a layer for a cell's 31.5 M and past the buffer limit for a grid of cells.
  Bound: the indices (the rooms and up to `PagedRelayoutSlots` more, all a list of a million copies can take); a view of
  more, and a dropped copy group's fallback past a room, wait for the read.
- **A level made or let go costs its target alone**: its owner advances `MergedWants.records` for every other write of
  the members, so a sync reads the members whose levels or observed cells changed, and the culler writes their rows and
  records, a level's region whole only where a surface's class changed. Why: several a frame while a view moves, each
  reading thousands of targets again was most of a frame's CPU time. A level without triangles has no draw. The culler
  compares the members the sync counted as changed (`Merged.memberChanges`), not a key of them all; and a tick draws the
  changed scene once (`Canvas3D.tick`), not once in its commit and once more.
- **The cull picks a copy's level by its target's own starts** (`nearestLevels`, `CulledData`'s starts, `uLodView`), as
  the vertex stage does. Why: the object's ranges are all targets' together, so several levels hold one distance; a copy
  listed at each is shaded at each and drawn by one, most of the triangles of a near view.
- **A level's surface of another arena: a record in that arena's object.** An object binds one arena's buffers, and
  arenas are by page size and of a size each, so a member's finer surface is mostly not in its coarsest's. The object of
  that arena (made where there is none) has a record of the member too (`StoreObject.extras`), of the levels whose
  surface is its arena's; the member's own record draws nothing at them. Why it is one draw a copy: the cull's regions
  are by target and level, read by every object. A member's count, color and reach are written to its extra records as
  to its own.
- **A member's stages in several objects, one cull** (`getStageObject`, `getStageRowObject`): a member may be of several
  objects (its reach not below 0 in each, its levels in each of the same boundaries, the first's its stages'), a stage's
  row naming the first whose levels draw something at it (its geometry, scale, reach and largest sphere that object's);
  an object's record of the member at a stage draws where the row names it, and is predicted there alone. A copy's pick
  writes it into one region, read by the one object whose record draws it; no second cull for a second kind. Why: two
  objects deciding one boundary draw a copy by neither or by both (levels-of-detail.md §1); spheres near and a surface
  far, or a copy's several visuals, are a member's stages.
- **At most `MaxStoreTypeObjects` objects a type**: a member of a further merge joins the type's first object, at its
  own stages. Why: an object is a pool of the store's members, its records and lists; targets of a type are made by one
  rule of errors, so more merges than that are a host's odd case. Not a surface in the vertex arena: its coarsest gets
  an object of its arena whatever the limit (an object draws from its arena's buffers alone); a finer level's past it is
  not drawn, a coarser one in its place.
- **One cull a store** (`PagedShare`, `merged-paged-culler.ts`): the objects share one culler by their sources'
  `paged.shared` (the store's changes taken once, a member's reach whatever its object). Its regions are of one shape
  for all (the most stages of any member, the raster's and the ghost's blocks where any asked: an object's records are
  laid out by it), a member's stages its rows' (below), the poses' front a member's object's. A view is culled once: the
  first object's dispatch culls, the others' find the view culled and write their records alone. A cull that replaces
  one other objects wrote records of (a shape or a split asked for after them) writes theirs again (`refresh`); one of
  another view marks them (`MergedCuller.viewLost`: dispatched again before drawn). Why: a culler an object held the
  poses again (32 B a particle) and culled every page again a frame. The shape is the view's at a frame's first dispatch
  (the raster's and the ghost's blocks where the renderer draws them at all, whatever the object): culls of two shapes
  in one submission mix their writes of the regions' firsts and rooms. A list with templates stays one object of
  spheres.
- **A member's row and its stages' rows** (`paged-stages.ts`, the one source of their layout; the cull's WGSL generated
  from it): a member's row is 16 B: its first stage row, its stage count and flags (by its nearest point), two words
  unused. A stage's row is 32 B: the object that draws it, first and count in the member's geometry, its near end (a
  distance: drawn from it to the next stage's, the last open), its scale, its corrected reach (levels-of-detail.md §8),
  its largest sphere at its scale (the raster's size test), flags (made, may stand in, the anchor). Why per member: a
  member's levels are its own (a sheet's strides start where a compact target's do not; meshes of other ranges in one
  object), and the row is a member's, not a copy's.
- **Every member by its ranges**: its stages' near ends, written again for a view's other scales (orthographic: one
  stage for the view, the others before or past any distance). Why: each stage at its own distance (levels-of-detail.md
  §6); a member's stages are few (at most `PagedTableStages` a cull), so a walk to the first near end past the
  instance's distance costs no more than a level's lookup (3 M particles: 1.71 ms against 1.80 ms for a map by shared
  levels). A member of more levels than the regions' stages draws the levels past them at its last stage: coarser there,
  never culled.
- **Regions by stage row**: a region a stage row, the member's first plus the stage index (`member * stages + stage`), a
  raster region `uRasterBase` plus the row, the ghost's two a member after them. Why: an object's lists are by stage
  index (`uLodLevel`), the records name a member's region at that index; the regions grow by the stages used.
- **Draws a list a stage index**: a member's stage `j` is its level `j` (its counts, first index, scale and stride; the
  vertex stage's `segmentLod` by the index), at most `PagedTableStages` a member; an object's lists those of its member
  of the most stages (`Merged.levelsMember`), none conformed to another member's. Why: members of other ranges share an
  object, each drawn at its own stage.
- **A level picked once** (a mesh's, a tube's: levels that are draws of their own): the cull picks an instance's level
  by its nearest point's distance (its member row's flag), and the vertex stage does not test it again (`dCulledPaged`
  in `cull_level_instance_wgsl`). Why: the two place an instance by other spheres (the cull's its reach from its
  particle), so one either side of a boundary was drawn by neither (levels-of-detail.md §1); by its center a copy larger
  than a range's width was at a coarser level than what is seen of it.
- **A tube** is one geometry of any count of points (a member one record of the cull, a grid's shared indices of the
  largest member's points exactly; where no buffer holds them the next coarser grid is drawn, decided where the records
  are laid out, before anything is submitted), drawn at the grid of an instance's distance by the levels' patterns.
- **A member made once a target**, kept by its id; a slot given another target fills its member's record again and
  replaces its geometry in place (`Merged.replaceGeometry`), the object kept.
- **Yields while nothing is drawn**: an update that writes every page (the first, a reset) yields to its runtime
  (`shouldUpdate`, then `update`) between the pages it writes, and an update with no object yet between the members it
  makes (its surfaces made on the GPU between their batches). Why: a frame waits on the longest synchronous span, not on
  the update's total. Never while the object is drawn: a frame between would draw pages written before their colors and
  markers.

## 3. Resets

- **What makes it all again**: changed props, size theme or coloring mode, a list that is not the next version of the
  last one, or a known target id given another `ParticleTarget` that the store draws now and did not, or drew and does
  not (another geometry kind); a new store, its pages, pool and objects. The objects are made again too where the pool
  grows past its room (more targets at once than the catalog had when it was laid out). Why: a target the store did not
  draw has no runs in the blocks written, one it no longer draws still has.
- **What replaces in place**: a known target id given another `ParticleTarget` the store draws as before (a flat
  list's): its member made again from the new target, its record filled again and its geometry replaced
  (`Merged.replaceGeometry`), as a slot given another target; the store, its pages and the object kept. Where the new
  target's center is another, the member's center is set and the blocks holding it are written again, their marks there
  cleared as a page's written again; a free member it had is filled and centered again at its return. Why: a block's
  poses are composed about its members' centers, and a free member keeps its last target's values for that target's
  return. A list with templates makes all again: its copies are composed with their templates' targets.
- **A store made all again is made beside the one drawn**, by the representation: the update says it cannot keep what is
  drawn (`createTargetPagedObject`, its `update` with `reset` false) and changes nothing, another object is made, and
  the one before retired (§2). So too where the pages to write hold more targets than the pool has room for, counted
  before any is written (`outgrowsPools`: the members of the pages let go free). Why: a reset in place draws no copy
  till it is done.
- **What the store drops is disposed**: an object a reset, a grown pool or `destroy` drops is marked disposed
  (`state.disposed`) when dropped, and nothing draws it after. Why: the passes that hold buffers for an object (the
  sphere raster's kernels, [sphere-raster.md](sphere-raster.md) §2) release them by that flag alone. An update
  interrupted after the drop (a member that fails to build, a cancelled task) leaves nothing of the store drawn until
  the next update completes, never a dropped object drawn on reset values.
- **Its state its own**: the object's state is a copy of its first member's (`RenderableState.create`), never the
  member's object. Why: disposing the object must leave the kept members, and the objects made later from them, live.

## 4. Marking

- **Markers by store index**, marked through `Visual.mark` on the store's own cells (the markers, their average and
  status, one group an instance); the object's marker aggregates follow the store's and its template copies'.
- **A marked count kept by every writer**: the store's cells carry `markedCount` ([marking.md](marking.md) §1), kept by
  `Visual.mark` and by every other writer of the store's markers (their clears, the pages written while marked, a
  template's marks made each copy's or marked template-wide); the store's average is that count's share. Why: a hover of
  a few slots costs what it marks, not the store's size.

## 5. State

- **Visibility and pickability** are the representation's, set on every object after every update, on one made between
  updates, and on what is drawn while an update replaces it.
- **The transform** places every object as `Visual.setTransform` places a visual. Its poses stay in the list's frame
  (the cull composes them as a translation, a uniform scale and a rotation, which a general matrix is not), so the
  placement is drawn by the object's `uObjectTransform`, the transient transform after it: the vertex stages, the paged
  cull and the sphere raster apply it, the spheres' radii scaled with the centers by the transform's x axis, as the
  shaders read an instance's scale. A non-uniform scale is not supported: the radii follow its x axis, the cull its
  largest (conservative). Its bounds (the last member's) are placed: what fits the camera reads them; the drawn bounds
  apply the transient part alone (`objectPlacement`, `getDrawnBoundingSphere`). Picks and marks go by slot, unchanged.
  The store keeps it for the objects it makes later (a reset); the identity by default.
- **An occluder grid hides by what is drawn**: its rays march only the distances from the camera plane its list is drawn
  whole at (`getSceneOccluder`): by the `lod` ranges of the opaque objects of the list cut alike, with a grid of their
  own or none, joined where they hand over. Why: a layer that leaves out what is near hid copies behind what nothing
  drew. By instances (`lodFadeBy`) all distances or none: a copy is drawn by its center, one left out reaches into the
  range by its size. One list's grid a frame: the one drawn over the most distances.
- **Its occluder grid** is in the list's frame: an object whose `uObjectTransform` is not the identity primes no depth
  pyramid from it.
- **A loci's layers** (overpaint and the others) are mapped to store indices; of a list drawn whole the loci is the
  list's, the store's list its tiles' view of the same indices (`ParticleTileView.getWholeList`): both are taken.
- **Its caps** (`solidInterior`) mark and fill every copy drawn, those of the first cull phase with its part and those
  of the second with the second part, where a plane cuts the object's sphere; off the store the copies cut alone. Why:
  which copies a plane cuts is known off the store from the spheres of the copies on the CPU, which a store has not.
- **Its copies for a CPU reader** (`getMergedMembers`: geometry export, the debug helpers; one that reads surfaces one
  after another holds them, `ArenaSurface.hold`: a level may be let go meanwhile): written out as render objects of
  their own, one a target, when asked for (`paged-members.ts`), a list with templates expanded; kept while in use and
  nothing changed (a finer surface made or let go too), their colors the store's texels, as drawn. As large as the list
  off the store: never for what runs a frame, the bounding sphere helper reads them in its updates while copies' spheres
  are shown and keeps them for its frames.
