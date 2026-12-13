# Particle page store

A slot list's targets drawn as one merged object by store pages (`repr/particles/representation/target/paged.ts`,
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
  store's members, at least 16, at least the catalog's targets). Why: the object is made once, not as targets arrive.
- **A member made once a target**, kept by its id; a slot given another target fills its member's record again and
  replaces its geometry in place (`Merged.replaceGeometry`), the object kept.
- **Yields while nothing is drawn**: an update that writes every page (the first, a reset) yields to its runtime
  (`shouldUpdate`, then `update`) between the pages it writes, and an update with no object yet between the members it
  makes. Why: a frame waits on the longest synchronous span, not on the update's total. Never while the object is drawn:
  a frame between would draw pages written before their colors and markers.

## 3. Resets

- **What makes it all again**: changed props, size theme or coloring mode, a list that is not the next version of the
  last one, or a known target id given another `ParticleTarget` that the store draws now and did not, or drew and does
  not (another geometry kind); a new store, its pages, pool and object. The object is made again too where the pool
  grows past its room. Why: a target the store did not draw has no runs in the blocks written, one it no longer draws
  still has.
- **What replaces in place**: a known target id given another `ParticleTarget` the store draws as before (a flat
  list's): its member made again from the new target, its record filled again and its geometry replaced
  (`Merged.replaceGeometry`), as a slot given another target; the store, its pages and the object kept. Where the new
  target's center is another, the member's center is set and the blocks holding it are written again, their marks there
  cleared as a page's written again; a free member it had is filled and centered again at its return. Why: a block's
  poses are composed about its members' centers, and a free member keeps its last target's values for that target's
  return. A list with templates makes all again: its copies are composed with their templates' targets.
- **What the store drops is disposed**: the object a reset, a grown pool or `destroy` drops is marked disposed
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

- **Visibility and pickability** are the representation's, set on the object after every update.
- **The transform** places the object as `Visual.setTransform` places a visual. Its poses stay in the list's frame (the
  cull composes them as a translation, a uniform scale and a rotation, which a general matrix is not), so the placement
  is drawn by the object's `uObjectTransform`, the transient transform after it: the vertex stages, the paged cull and
  the sphere raster apply it, the spheres' radii scaled with the centers by the transform's x axis, as the shaders read
  an instance's scale. A non-uniform scale is not supported: the radii follow its x axis, the cull its largest
  (conservative). Its bounds (the last member's) are placed: what fits the camera reads them; the drawn bounds apply the
  transient part alone (`objectPlacement`, `getDrawnBoundingSphere`). Picks and marks go by slot, unchanged. The store
  keeps it for the objects it makes later (a reset); the identity by default.
- **Its occluder grid** is in the list's frame: an object whose `uObjectTransform` is not the identity primes no depth
  pyramid from it.
