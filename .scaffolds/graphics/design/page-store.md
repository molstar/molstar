# Page store: a slot list's targets drawn as one object by store pages

## Intent

A slot list (`ParticleSlots`, `@molstar/model`) holds millions of particles in pages that come and go as a view moves.
The paged target object (`repr/particles/representation/target/paged.ts`) draws all of them as one merged render
object culled and composed on the GPU, so a step of the view writes the pages it changed, not the list.

## Precedents

- Virtual texturing and sparse page tables (a page table maps a logical page to a physical one, pages streamed by
  demand): taken, store pages written by a page's arrival and freed by its leaving; not taken, eviction by use.
- Mol\*'s merged renderables (`gl/renderable/merged.ts`): taken, members as records of one object, a member's geometry
  replaced in place (`Merged.replaceGeometry`).

## Decision

### The store

- **Pages by start**: a page of the list is a block of store pages (`ParticlePageStore`, `page-store.ts`), added and let
  go by the list's changes (`ParticleSlots`' `pagesFrom`: added, removed, posed). A posed page is removed and added
  again at the same place.
- **Layers by store index**: colors, markers and the overpaint family are textures indexed by a particle's store index;
  a page written rewrites its ranges alone (`TextureChanges` by range).
- **Once for a list's layers**: a page's values and its members are blocks in one buffer, its composed poses in another,
  held by what they are of and counted by the layers' cullers (`StoreNumbers`, `PagedPoses`); a layer keeps its table (a
  row a page), its lists, its colors and marks (once for its objects). Off the store the poses and the copies' cells
  are shared alike (`pose-sets.ts`). Why: three layers of the largest cell held 9.0 GB for a file of 0.7, most of it
  the same data three times. No setting: any two representations of a list share.

### Members and the pool

- **A target a member**: a pool of records (`MergeRecord`), one a target, the last of no geometry; the pool made with
  headroom (`PoolHeadroom` 1.5, at least `MinPoolMembers` 16, at least the catalog's targets) so the object is made
  once, not as targets arrive.
- **A member made once a target** (`getMember`, kept in `byTarget`) by `createTargetMember` (`target/common.ts`): its
  geometry, values and state, instance granularity, its bounds and markers set by the store.
- **A slot given another target**: the member's record filled again and its geometry replaced in place
  (`Merged.replaceGeometry`), the object kept.

### As a list drawn off the store

- **Comparable cost and the same features** (the author); a difference is explained and inherent to the two methods (the
  store picks a level by copy where spacefill off it picks by sphere; it predicts stages to make them on demand).
- **Draws by size class**: small surfaces, and spheres and tubes from 500 targets on, a draw a class and level, not one a
  target; off the store the GPU's cull the same. Why: a draw a target and level was tens of thousands a frame.
- **Copies are looked at by group**: a group is tested whole against the view and the layer's distances before any copy
  of it is, on the store and off it (there where an object has some 3 million copies). Why: a layer whose range reaches
  little still read every copy, two thirds of the largest cell's GPU time.
- **A copy past its region's room is drawn in the same frame**: the regions laid out again by the counts on the GPU, the
  cull run once more. Why: a copy missing for a frame is a hole.
- **Its bounds are the list's own sphere**, so switching the store keeps the camera.

### What makes it all again

- **A reset** (`reset()`): a new store, the pages, the pool, the object dropped. It happens where the props, the size
  theme, the coloring mode or a known target's `ParticleTarget` changed, or where the list is not the
  next version of the last one.
- **The object made again** where the pool grows past its capacity.
- **What the store drops is disposed**: the object a reset or a grown pool drops is marked disposed when dropped
  (`state.disposed`), as a visual's object is on its destroy, and nothing draws it after. The object has a state of its
  own, a copy of its first member's made with it, so disposing it leaves the members and the objects made after it as
  they were; the representation sets its visibility and pickability after every update. Why: the passes that hold
  buffers for an object release them by that flag.

### Marking

- **Markers by store index**, marked through `Visual.mark` on the store's own cells (`markValues`: the markers, their
  average and status, one group an instance); the object's aggregates by the store's and the copies' (`setObjectMarkers`).

### State

- **The object's state**: visibility and pickability set by the representation (`applyState`); the representation's
  transform is not applied to it.

## Rejected alternatives

- An object a page: thousands of draw calls a view, and the cull no longer one dispatch.
- One store all layers change: they update one after another, so a layer would read pages of a version it is not at.
- Smaller first rooms for the lists of drawn copies: a frame that hides nothing lacked copies.

## Consequences

- A step of the view costs the pages it adds and lets go; a reset costs every page.
- A pass that holds buffers for the object (the sphere raster, the culler) is told it is gone by its `state.disposed`
  ([sphere-raster](sphere-raster.md)); a reset leaves no buffer of the dropped object behind.

## Tensions

- The store keeps one object for its life; what makes it all again (a reset, a grown pool) is rare by design and costs
  a whole open's work when it happens.

## Self-check

The claim: a step costs its changes. Negated: a change of one target or a mark of a few slots costs the whole store.
That world explains a reset on a changed target and a marker average over every slot, carried as the tension above.

## In the specs

| Decision | Where |
|---|---|
| Pages by start; layers by store index; once for a list's layers | particle-store › 1. The store |
| Members and the pool; a slot given another target | particle-store › 2. Members |
| Draws by size class; copies by group; a region's room in the frame | particle-store › 2. Members |
| Caps, layers of a loci, copies for a CPU reader | particle-store › 5. State |
| What makes it all again; what the store drops is disposed | particle-store › 3. Resets |
| Markers by store index | particle-store › 4. Marking |
| The object's state | particle-store › 5. State |
