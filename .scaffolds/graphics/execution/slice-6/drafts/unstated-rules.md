# Draft: an object's transform in named parts, a marker layer that counts its own writes, a store's update decided apart

For [page-store](../../../design/page-store.md) (its sections State, Marking, Resets) and
[marking](../../../design/marking.md) (its section on `Visual.mark`); folded into them when agreed. A note for core's
boundary helper at the end. From a read of the four changes as they stand on `master`: nothing here was measured, and
no code is written.

## Intent

Four parts of the package are correct today and each rests on a rule its readers and writers must know without being
told. A change by someone who does not know the rule compiles, passes the tests there are, and is wrong. This design
states each rule in the types or in one function, so that the next reader or writer cannot miss it:

1. what an object's `uObjectTransform` is made of;
2. who may write a marker layer whose marked entries are counted;
3. what a page store's update decides before it writes anything;
4. what a boundary helper's `'ritter'` mode promises (core's).

Nothing a user sees changes. Two things a host gains: a placed store keeps its occlusion pyramid, and a debug build
reports a marked count that drifted.

## Precedents

- `Visual.setTransform` and `Visual.setPreviewTransform` (`repr/visual.ts`): taken, the two transforms of a visual as
  two calls with two meanings; not taken, their home (a visual's instances carry the first; a store's cannot).
- `TextureChanges` (`gl/renderable/util.ts`): taken, a layer whose writers go through one type that records what they
  wrote; the marker layer's count is recorded the same way.
- `ParticleSlots.getChanges` (model): taken, a step's changes computed as a value before anything is written; the
  store's own decision (reset, replace, write) becomes such a value.

## Decision

### 1. An object's transform in named parts

**As it stands.** `uObjectTransform` is the transient transform of every object but a page store's, where it is the
transient one after the placement; `objectPlacement` says which part is the placement, and
`getDrawnBoundingSphere` gets the transient part back by inverting it (a singular placement: drawn as at rest). Readers
that take "not the identity" for "being moved" misread a placed store: `frame-render.ts` gives it no occluder grid,
`getCullGrid` would move a grid by the placement too (no paged object takes that path today), the unpaged culler's
member bounds are made without the placement.

**Decided.**

- **Two source cells, one product.** An object's values hold `objectPlacement` (the identity by default) and a new
  `objectTransient` (the identity by default). `uObjectTransform` is their product, transient after placement, and is
  written by one function alone, `setObjectTransforms(values, placement?, transient?)` in `gl/renderable/util.ts`.
  `Visual.setPreviewTransform` and the store's `placeObject` call it; nothing else updates the cell. Why: the shaders,
  the paged cull and the sphere raster keep one matrix (no second multiply a vertex), and the CPU has both parts as
  given, not derived.
- **Each reader names the part it means.**

  | Reader | Reads | Why |
  |---|---|---|
  | vertex stages, the paged cull, the sphere raster | `uObjectTransform` | where the object is drawn |
  | `getDrawnBoundingSphere` | `objectTransient` on `boundingSphere` | the bounds are placed already: no inversion, no singular case |
  | `getCullGrid`, a merged culler's member bounds, the per-instance spheres of a cull or a cap | `uObjectTransform` on unplaced data, `objectTransient` on placed data | stated per reader, by what its data is |
  | the occluder's choice (`frame-render.ts`) | `objectTransient` is the identity | "being moved", which is what it asks |
  | a draw list's or a cull's "moved" key | `uObjectTransform`'s version | any change draws again |

- **A placed store's occluder grid** is placed with it (its tiles' boxes by the placement, made again when it
  changes), so a placed store primes the pyramid as an unplaced one. **Provisional**: where the grid is in the list's
  frame by construction and placing it costs a pass over its tiles; settled by reading `getOccluderGrid`'s callers and
  timing it on a store of thousands of tiles. Until then the placed store has none, as today, but by the reader above
  it has one again once the transient part alone is the test and the grid is placed.
- **A non-uniform placement is refused in debug mode** (a warning once an object, `isDebugMode`): the radii follow its
  x axis, which the spec says and nothing shows.
- **`placement` is one thing a file.** In `paged.ts` the matrix is `objectPlacement` and `objectTransient`; the
  `StorePlacement` of an update keeps the name `placement`.

### 1b. Proposed in place of 1: the placement folded into the poses

Found on a second read, after the author's "seems hacky"; proposed, not agreed, nothing measured.

**What the placement costs as built.** Five things follow from carrying it in `uObjectTransform`: the uniform's two
meanings; the drawn bounds by an inversion; no occluder for a placed store; the radii by the transform's x axis in the
sphere stages and the raster; a CPU cull grid that would be moved by the placement too. Section 1 names the parts and
keeps all five mechanisms.

**The precedent missed.** An unpaged object of poses already takes a matrix (`InstancePoses.matrix`): where it is a
similarity (`getSimilarity`, `gl/culled-data.ts`: a rotation, a uniform scale, a translation, no mirror) it is folded
into each pose as it is written, `M t`, `k s`, `qm q`, on the CPU (`writePoses`) and by the pose kernel
(`gl/compute/culled-poses.ts`); where it is not, the object falls back to matrices. The page store's lane set this
aside because "a general matrix is not a pose", which is true of a general matrix and not of what a store is placed
by: a change of unit and a frame moved or turned are a similarity.

**Decided (proposed).**

- **A store's placement is a similarity, folded where its poses are composed** (`compose` and `composeCopy` of the
  paged cull): the composed poses are the world's. The vertex stages, the sphere raster, the per-instance culls and
  what a pick reads then need nothing of the placement, and `uObjectTransform` is the transient transform again, for
  every object.
- **What the cull reads in the list's frame is placed by the same similarity**, one uniform of the paged cull
  alone (a page's sphere, a copy's bounds: a centre by `M`, a radius by `k`, exact), and the occluder grid's boxes
  (bounded again where the placement turns; a scale and a move keep them).
- **A placement that is no similarity is refused**: the store draws unplaced and says so once (debug mode). Today it
  is drawn wrong silently (the radii by one axis); a store has no matrices to fall back to.
- **A placement changed composes every page again**: a pass of the GPU over the store's particles, no page written,
  no reset. **Provisional**: its cost on a store of millions, against today's change of one uniform; a placement
  animated every frame is the case it is worse for, and is not a need recorded.
- `objectPlacement`, the inversion in `getDrawnBoundingSphere` and the occluder's exception go; section 1's
  `objectTransient` is not needed.

**Rejected again, now with the reason**: the transform as built (section 1's cleanup of it) keeps a second meaning of
a uniform forty shaders read, for the one kind of object that could take its placement where every other object of
poses does.

**Not known**: whether a pick's or a loci's bounds on a placed store are the world's (the lane's followup says the
loci's are not, "as other visuals"); with the poses the world's, what reads the composed poses is; what reads the
list's positions on the CPU is not, either way.

### 2. A marker layer that counts its own writes

**As it stands.** A store's `markedCount` decides whether its markers are read at all (its average and status), and is
kept by hand at each of six writers in `paged.ts` and by `Visual.mark` where the cell is found on a render object's
values by a cast. A writer that forgets leaves the count wrong, silently. The store calls `Visual.mark` with an object
of values cast to a render object.

**Decided.**

- **`CountedMarkers`** (`geo/geometry/marker-data.ts`): the marker array, its count of marked entries and the writes
  there are, each returning whether it changed anything and keeping the count:

  | Write | For |
  |---|---|
  | `apply(interval, action)` | `Visual.mark`'s ranges |
  | `clear(start, end)`, `clearAll()` | a page written again, a reset |
  | `setAt(indices, value)` | a template's marks made each copy's |
  | `replace(array)` | the layer grown: counted once, there |

  The array is readable (`.array`, for uploads and reads) and typed read-only; the store's six sites become calls.
  Why: the invariant has one home, and a new writer has no other way in.
- **`Visual.mark` takes what it reads.** A `Visual.MarkValues` type names the cells it reads (the marker texture, the
  aggregates, the counts, an optional `counted: CountedMarkers`); `Visual.mark(renderObject, …)` stays and passes
  `renderObject.values`; `Visual.markValues(values, …)` is what the store calls. No cast through `unknown`, no value
  found by duck typing.
- **A debug recount.** In debug mode (`isDebugMode`) the store's `setStoreMarkers` counts the layer and warns once
  where the count differs. Why: a drift is found at the frame it starts, in the one build that can afford the pass.
- **The share is of live entries, and all marked is known.** The average is the count over the store's live entries
  (not its capacity), the status 1 where they are equal. **Provisional**: where the store knows its live count without
  a pass (its blocks' lengths); if not, capacity stays and status 1 is not told.

### 3. A store's update decided apart

**As it stands.** `createTargetPagedObject` is one closure of about 1,300 lines and some 45 mutable variables; its
`update` computes eight booleans inline (`propsChanged`, `sizeChanged`, `colorChanged`, `kept`, `replaced`,
`newMembers`, `gainedTargets`, `modeChanged`) and acts on their combinations over 270 lines. `maxParticles` is left
out of "props changed" by name. A store draws one geometry kind, spheres.

**Decided.**

- **`getStoreUpdate(before, next)`** (`target/store-update.ts`), a function of values: what the store last drew (its
  list, props, theme, targets, colouring mode) and what it is asked to draw; it returns one of

  | Result | Meaning |
  |---|---|
  | `reset` | a new store, pages, pool and object (with the reason, for the timing span and the tests) |
  | `write` | the pages' changes, the targets replaced in place, whether ids were gained, whether colours are asked again |

  `update` acts on the result and decides nothing. Why: the rules of `particle-store.md` §3 become a table tested a
  row a case, without a store, a context or a GPU.
- **Props read by the cull alone are declared**, not named in the comparison: `ParticleTargetRepresentationParams`
  marks them (`maxParticles` today), and `getStoreUpdate` leaves the marked ones out.
- **State by owner.** The closure's variables move into three objects it holds, each a file with its own functions:
  the members (pool, records, counts, bounds), the copies (template blocks, copy layers and markers), the marks
  (`CountedMarkers`, the aggregates). `paged.ts` keeps the update's order and the object. No behaviour changes; the
  existing store tests are the proof. **Provisional**: the cut between the copies and the marks, which share the
  template's spread of a mark; settled by doing the members first.
- **A store a geometry kind** stays (a merged object is of one kind). What is new is that it is said once:
  `SlotsGeometry` becomes a parameter of the store's creation, and a list whose targets are of several kinds gets a
  store a kind where each kind's targets are drawn by pages. Not built here: it is the entry for targets other than
  spheres on a page store, and is designed with them.

### 4. The boundary helper's `'ritter'` mode (core's)

The mode is the author's choice (a mode of `BoundaryHelper`, not a function of `Sphere3D`) and stays. Two things are
said where a caller reads them, in the class's comment and core's `util/_spec` or its geometry spec:

- **Its sphere depends on the order of the points** of the radius pass; the other modes' does not. A caller that
  compares or caches spheres of the same points in another order uses another mode.
- **It has no caller yet**: `getBoundary` takes it where a measurement says so, as planned.

No code changes but the comment. This part goes to core's scaffold when the draft is agreed.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| none | | nothing a host or user sets | |

## Rejected alternatives

- **Two uniforms** (`uObjectPlacement`, `uObjectTransform`), multiplied in the vertex stage: a multiply a vertex and a
  second matrix in every object's uniform block, for one kind of object.
- **Bounds kept unplaced**, every reader applying the whole `uObjectTransform`: what fits the camera reads
  `boundingSphere` at rest in many places; each would need the placement.
- **The placement in the store's poses**: the cull composes a pose as a translation, a uniform scale and a rotation; a
  general matrix is none of those (particle-store.md §5).
- **A recount instead of a count** where a mark changes: the pass over every slot the count was made to avoid.
- **The marked count kept inside `Visual.mark` alone**: the store's other writers (clears, pages written while marked,
  a template's spread) do not go through it.
- **The store as a class** with its state as fields: the same 45 variables under `this.`; the cut by owner is what
  helps.

## Consequences

- `_spec/particle-store.md` §3 gains the table of `getStoreUpdate`, §4 the layer's type and the debug recount, §5 the
  two cells and their one writer; `_spec/marking.md` §1 names `Visual.MarkValues`.
- `gl/renderable/schema.ts`: `objectTransient` beside `objectPlacement` in the values every object has.
- Tests: `getStoreUpdate` a row a case (quick); `CountedMarkers` each write against a recount (quick); the existing
  `target-paged-transform.test.ts` with a singular placement no longer a special case; one new case, a placed store
  with an occluder grid, once that part is settled.
- The slice-4 followup "`getCullGrid` moves grids by the whole `uObjectTransform`" closes with the reader table.
- Performance: none expected; `setObjectTransforms` is a multiply where one was. The debug recount is debug only.

## Tensions

- **One uniform or named parts on the GPU.** Kept as one: the CPU names the parts, the GPU does not need to.
- **A count kept by writes against a layer anyone can write.** Settled for the type: the array is read-only to its
  users. JavaScript does not enforce it; the debug recount is what catches a write around it.
- **A refactor of the store with no behaviour change against a store that is still changing.** Carried: the members
  first, each cut its own change with the store's tests unchanged.

## Self-check

The claim: each of the four rules, once in a type or one function, cannot be missed. Negated: a reader still reads
`uObjectTransform` for "moved", a writer still writes the marker array. The first compiles and is wrong as today, but
the cell's comment and the reader table say which part to read, and the occluder's test moves; the second is caught by
the read-only type or, around it, by the debug recount. What is not covered: a non-debug build with a write around the
type; carried as the tension above.

## In the specs

| Decision | Where |
|---|---|
| two source cells, one writer of `uObjectTransform` | particle-store › 5. State |
| each reader names its part | particle-store › 5. State |
| `CountedMarkers`, the debug recount | particle-store › 4. Marking; marking › 1 |
| `Visual.MarkValues` | marking › 1 |
| `getStoreUpdate` and its table | particle-store › 3. Resets |
| cull-only props declared | particle-store › 3. Resets |
| state by owner | design-only: a layout of files, no rule the code follows |
| the `'ritter'` mode's order dependence | core's spec, by core's scaffold |
