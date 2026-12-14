# Particle page store

A slot list's targets drawn as merged objects over the same store pages
(`repr/particles/representation/target/paged.ts`, `page-store.ts`), culled and composed on the GPU: a step of the view
costs the pages it changes, not the list.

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
  poses are composed whatever its targets), drawn by several merged objects over the same pages. A member is of one
  object, that of its kind (spheres; a mesh: a structure's or sites' made on the CPU, a shape's own; a trace's tube; a
  surface made on the GPU, in the vertex arena) and of what a merged object is one of: a mesh's level ranges
  (`getMergeLodKey`), a tube's finest grid, a surface's arena and tolerance. An object's pool holds a record for every
  member of the store, the empty one for those not its own (their reach below 0: the cull gives them no instance, the
  prediction no sphere). Why: flat lists group members by merge key, so a store of one object drew one kind, the ranges
  and the grid of its first member (a cartoon's quality by the targets' order, `cartoonLodMemory` without effect); the
  empty records spare a map from a store's member to an object's. A target of no kind a store draws is left out of its
  runs.
- **A surface made on the GPU: a record's cells read again, its levels tables of one member**
  (`paged-surface-levels.ts`). A record's cells are its pool's, not its surface's: what a surface writes once extracted
  (its count, its table's base) and its arena's buffers (others once the arena grew) are copied again (`refreshArena`),
  a member awaited until its surface is final. With levels of detail a member is its coarsest level's surface; a finer
  level is a surface of its own, of all the target's copies (a member is a record over the pages: no near copies), made
  where the cull's draw records counted copies at it (`paged.wants`: read back, no copy on the CPU). The record's levels
  name per level the finest surface made at it or coarser: its range of the arena's triangles and its page table
  (`LodLevelsValue.isoBases`, read in the shader by the list's level). Why: one object draws every level from the cull's
  regions by target and level, nothing is dropped where a level is not made (`levels-of-detail.md §1`), and the objects
  a type has stay few.
- **A level's surface of another arena: a record in that arena's object.** An object binds one arena's buffers, and
  arenas are by page size and of a size each, so a member's finer surface is mostly not in its coarsest's. The object of
  that arena (made where there is none) has a record of the member too (`StoreObject.extras`), of the levels whose
  surface is its arena's; the member's own record draws nothing at them. Why it is one draw a copy: the cull's regions
  are by target and level, read by every object. A member's count, color and reach are written to its extra records as
  to its own.
- **At most `MaxStoreTypeObjects` objects a type**: a member of a further merge joins the type's first object (a mesh
  there at its finest in each of that object's ranges, `setStoreMemberLevels`). Why: an object is a pool of the store's
  members, its records and lists; targets of a type are made on one ladder of errors, so more merges than that are a
  host's odd case.
- **One cull a store** (`PagedShare`, `merged-paged-culler.ts`): the objects share one culler by their sources'
  `paged.shared` (the store's changes taken once, a member's reach whatever its object). Its regions are of one shape
  for all (the most levels of the objects, the raster's and the ghost's blocks where any asked: an object's records are
  laid out by it), a member's level ranges are its object's (a row a member in the kernel's tables,
  `PagedCuller.setLevelRows`), the poses' front and the raster rows a member's object's. A view is culled once: the
  first object's dispatch culls, the others' find the view culled and write their records alone. A cull that replaces
  one other objects wrote records of (a shape or a split asked for after them) writes theirs again (`refresh`); one of
  another view marks them (`MergedCuller.viewLost`: dispatched again before drawn). Why: a culler an object held the
  poses again (32 B a particle) and culled every page again a frame. The shape is the view's at a frame's first dispatch
  (the raster's and the ghost's blocks where the renderer draws them at all, whatever the object): culls of two shapes
  in one submission mix their writes of the regions' firsts and rooms. A store of one object culls as before (its view's
  levels, no rows). A list with templates stays one object of spheres.
- **A level picked once** (a mesh's, a tube's: levels that are draws of their own): the cull picks an instance's level
  by its nearest point's distance (`PagedCullView.levelNearest`), and the vertex stage does not test it again
  (`dCulledPaged` in `cull_level_instance_wgsl`). Why: the two place an instance by other spheres (the cull's its reach
  from its particle), so one either side of a boundary was drawn by neither (levels-of-detail.md §1); by its center a
  copy larger than a range's width was at a coarser level than what is seen of it.
- **A tube** is one geometry of any count of points (a member one record of the cull, a grid's shared indices of the
  largest member's points exactly; where no buffer holds them the next coarser grid is drawn, decided where the records
  are laid out, before anything is submitted), drawn at the grid of an instance's distance by the levels' patterns.
- **A member made once a target**, kept by its id; a slot given another target fills its member's record again and
  replaces its geometry in place (`Merged.replaceGeometry`), the object kept.
- **Yields while nothing is drawn**: an update that writes every page (the first, a reset) yields to its runtime
  (`shouldUpdate`, then `update`) between the pages it writes, and an update with no object yet between the members it
  makes. Why: a frame waits on the longest synchronous span, not on the update's total. Never while the object is drawn:
  a frame between would draw pages written before their colors and markers.

## 3. Resets

- **What makes it all again**: changed props, size theme or coloring mode, a list that is not the next version of the
  last one, or a known target id given another `ParticleTarget` that the store draws now and did not, or drew and does
  not (another geometry kind); a new store, its pages, pool and objects. The objects are made again too where the pool
  grows past its room. Why: a target the store did not draw has no runs in the blocks written, one it no longer draws
  still has.
- **What replaces in place**: a known target id given another `ParticleTarget` the store draws as before (a flat
  list's): its member made again from the new target, its record filled again and its geometry replaced
  (`Merged.replaceGeometry`), as a slot given another target; the store, its pages and the object kept. Where the new
  target's center is another, the member's center is set and the blocks holding it are written again, their marks there
  cleared as a page's written again; a free member it had is filled and centered again at its return. Why: a block's
  poses are composed about its members' centers, and a free member keeps its last target's values for that target's
  return. A list with templates makes all again: its copies are composed with their templates' targets.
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

- **Visibility and pickability** are the representation's, set on every object after every update, and on one made
  between updates.
- **The transform** places every object as `Visual.setTransform` places a visual. Its poses stay in the list's frame
  (the cull composes them as a translation, a uniform scale and a rotation, which a general matrix is not), so the
  placement is drawn by the object's `uObjectTransform`, the transient transform after it: the vertex stages, the paged
  cull and the sphere raster apply it, the spheres' radii scaled with the centers by the transform's x axis, as the
  shaders read an instance's scale. A non-uniform scale is not supported: the radii follow its x axis, the cull its
  largest (conservative). Its bounds (the last member's) are placed: what fits the camera reads them; the drawn bounds
  apply the transient part alone (`objectPlacement`, `getDrawnBoundingSphere`). Picks and marks go by slot, unchanged.
  The store keeps it for the objects it makes later (a reset); the identity by default.
- **Its occluder grid** is in the list's frame: an object whose `uObjectTransform` is not the identity primes no depth
  pyramid from it.
