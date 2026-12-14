# Plan: slice-6

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-6`. Four parts of the package that are correct and each rest on a rule nothing states: what an object's
`uObjectTransform` is made of, who writes a marker layer whose marked entries are counted, what a page store's update
decides before it writes, and what the boundary helper's `'ritter'` mode promises. Found by a read of the code as
merged, not by a need a host measured: no source row. One draft, [drafts/unstated-rules.md](drafts/unstated-rules.md),
a section a part. Nothing a user sees changes.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-1` to `slice-5` | the leak, long tasks, in place, options, edges | the status page's table |
| `slice-6` | unstated rules | the transform in named parts; a counted marker layer; the store's update decided apart |

## The designs

| Design | Lanes |
|---|---|
| [page-store](../../design/page-store.md) by [drafts/unstated-rules.md](drafts/unstated-rules.md) 1 | TRANSFORM |
| [marking](../../design/marking.md) and page-store by the draft's 2 | MARKS |
| page-store by the draft's 3 | DECIDE, then OWNERS |
| none (core's boundary helper) by the draft's 4 | NOTE |

## How this work runs

- The method's loop, filled in `loop.md` at Gate 0.
- TRANSFORM and MARKS at once (the first in `gl/renderable/`, `canvas3d/` and the store's `placeObject`; the second in
  `geo/geometry/marker-data.ts`, `repr/visual.ts` and the store's marks). DECIDE after both (it moves the head of the
  store's `update`), OWNERS last (it moves the store's state, and reads what the three left). NOTE any time.

## Done when

- TRANSFORM: `uObjectTransform` has one writer (`setObjectTransforms`; a search finds no other update of the cell);
  `getDrawnBoundingSphere` inverts nothing (a singular placement's drawn bounds are the transient part on the placed
  ones, a quick test); a placed store that is not being moved is the occluder's choice as an unplaced one, by the
  transient part (a quick test on the choice; its grid placed where Gate 0 says so); the existing placement tests
  unchanged.
- MARKS: every write of the store's markers is a call of `CountedMarkers` (a search finds no other write of its
  array in `target/`); each write against a recount (quick); `Visual.markValues` called by the store with no cast; a
  debug recount that warns once where the count is made wrong on purpose (a quick test).
- DECIDE: `getStoreUpdate` returns `reset` (with its reason) or `write` for each rule of the store's spec, a row a case
  (quick, no store, no context); `update` holds none of the eight booleans; a prop read by the cull alone is declared
  and a second one added in a test is left out without a change to the comparison.
- OWNERS: the store's variables in three objects, each a file; `paged.ts` under the size bound without its baseline;
  the store's tests unchanged and passing.
- NOTE: the helper's comment and core's spec say the mode's sphere depends on the points' order and has no caller.
- The checks pass: the repository's and the instance's.

## Gate 0

1. **The draft's direction**: the four decisions as written. **Recommended**: yes.
2. **Internal API, TRANSFORM: an `objectTransient` cell** beside `objectPlacement` in every object's values, and
   `setObjectTransforms(values, placement?, transient?)` the one writer of `uObjectTransform`. **Recommended**: yes.
   Alternative: keep `objectPlacement` alone and pass the transient matrix to `getDrawnBoundingSphere` (fewer cells;
   the readers that test "moved" still read the product).
3. **TRANSFORM, the occluder**: a placed store's occluder grid placed with it, after the lane's first item times the
   placing on a store of thousands of tiles. **Recommended**: yes where it costs under a millisecond a change of the
   placement; else the store has none while placed, as today, stated as the rule.
4. **Public API, MARKS: `Visual.markValues(values, loci, action, lociApply, previous?)` and the type
   `Visual.MarkValues`**; `Visual.mark` unchanged for its callers. **Recommended**: yes, additive.
5. **Public API, MARKS: `CountedMarkers`** exported from `geo/geometry/marker-data.ts`. **Recommended**: yes.
   Alternative: private to the store (`target/`), `Visual.markValues` taking the count as a cell as today.
6. **MARKS, the share**: of the store's live entries where it knows them without a pass, the status 1 where all are
   marked. **Recommended**: yes if the lane finds the count kept; else capacity, as today.
7. **DECIDE, declaring a cull-only prop**: a list beside the params (`ParticleTargetCullOnlyParams`), read by
   `getStoreUpdate`. **Recommended**: yes. Alternative: a field on the param's definition (a change of `PD`, core's).
8. **Debug warnings** (a non-uniform placement; a marked count that drifted): `console.warn` once an object under
   `isDebugMode`. **Recommended**: yes.
9. **NOTE in this work**, though the helper is core's: a comment and two sentences of core's spec. **Recommended**:
   yes; core's scaffold gets a line in its status.

## Testing strategy

- Quick for all of it: the writer and the bounds, the occluder's choice, `CountedMarkers`, the debug recount,
  `getStoreUpdate`'s table.
- The store's existing tests (quick and Dawn) are OWNERS' and DECIDE's proof: unchanged, passing.
- One Dawn case only if Gate 0's question 3 places the grid: a placed store culled by its own pyramid.

## Stages and lanes

### Stage 0: designs

- The loop filled; the draft and this plan agreed at GATE 0.

### Stage 1

- **TRANSFORM** (`briefs/transform.md`, strong): the draft's 1.
- **MARKS** (`briefs/marks.md`, strong): the draft's 2.
- **NOTE** (`briefs/note.md`, fast): the draft's 4.
- GATE 1: all merged.

### Stage 2

- **DECIDE** (`briefs/decide.md`, strong): the draft's 3, the function and the declared props.
- **OWNERS** (`briefs/owners.md`, strong): the draft's 3, state by owner; the members first, a cut a change.
- GATE 2: all merged; the store's tests unchanged.

### Last stage

- FINALIZE.

## Measurements

| What | Where | Budget | Tries |
|---|---|---|---|
| placing an occluder grid of thousands of tiles | TRANSFORM's first item, by hand | under 1 ms, else question 3's other answer | 3 |

No other path's cost changes: `setObjectTransforms` is a multiply where one was; the recount is debug only.

## Order and parallelism

TRANSFORM, MARKS and NOTE at once; DECIDE, then OWNERS.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Known risks

- TRANSFORM: a reader of `uObjectTransform` not in the draft's table (the lane lists every one it finds, with the part
  it reads); the per-instance spheres of a cull and of a solid interior's cap read the product on unplaced data and
  stay so.
- MARKS: a write of the marker array through a reference taken before the type (the template's spread, a page's
  write): the search in Done when is the proof, the debug recount the net.
- OWNERS: a refactor of a store other work is changing; a cut a change, each with the store's tests.

## Out of scope

A store a geometry kind as a parameter, and targets other than spheres drawn by pages: designed with that work.

## Briefs to write

TRANSFORM, MARKS, NOTE, DECIDE, OWNERS: none written; written after GATE 0.

Re-evaluated 2026-12-12 against the host the needs were collected from (read as input, its state before it takes the
store's placement, the marked count and the helper's mode), proposed, not agreed:

- **TRANSFORM's occluder is the lane's reason, not a provisional part.** A host whose unit is not the canvas's places
  every store it draws, by a scale and, for a moved frame, a rotation; with the choice as it stands none of its stores
  primes the depth pyramid. Question 3 is then: the grid placed (its boxes bounded again under a rotation), measured
  first. The lane's first item.
- **MARKS as planned**, and more needed: the host lays marks with pages in every update and while builds are in
  flight, a thousand ranges a hover; the count is written on exactly the paths the review found kept by hand.
- **DECIDE as planned, its table's rows the host's sequences**: a member's level moved, an id room reserved and grown,
  a page laid again from the same rows, a group of another opacity. "Never a reset" is the host's contract.
- **OWNERS deferred** (recommended): a move of the store's state with no behaviour change, while the host is about to
  take the store as merged; after it has.
- **NOTE says another thing**: the mode's caller is the host's page bounds, by plan; what a caller needs said is
  whether the mode's sphere carries extrema (a list's sphere is the union of its pages' by them), besides the order.
- **Open needs this work does not answer**, each measured there and none in the sources' table yet: a level chosen a
  member (not a copy) or a level range a member; coarse sites carrying elements drawn in the right site's colour; a
  frame view's viewport origin said; the headless camera's defaults. Candidates for the sources and a slice of their
  own, before or beside this one: the author's call.

Re-planned 2026-12-12: the page store's update is deferred, both lanes, DECIDE and OWNERS (the author: "Ok to defer
page store update tweaks"); Stage 2 and questions 7's answer go with them, carried in `followups.md`. This work is
TRANSFORM, MARKS and NOTE. NOTE also says how the helper's kept sphere extents (`getSphereExtents`,
`includeExtents`) and its `'ritter'` mode stand together, after a test of the two.

Re-planned 2026-12-12, correcting the line above: only OWNERS is deferred; DECIDE stays (the author: "I meant to
defer only store state refactor tweaks but page store update seems important"). This work is TRANSFORM, MARKS, NOTE,
then DECIDE in Stage 2, its table's rows the sequences a store's user relies on (a member's level moved, an id room
reserved and grown, a page laid again from the same rows, a group of another opacity); question 7 stands.

Re-planned 2026-12-12, proposed: TRANSFORM by the draft's 1b in place of its 1 (the placement a similarity folded
into the composed poses, as an unpaged object's matrix is; `uObjectTransform` the transient transform alone). Its
first item measures composing every page again on a placement's change. Questions 2 and 3 are then: 1b or 1; and a
placement that is no similarity refused.

Re-planned 2026-12-12, on the author's word ("the general nm to A scaling should be handled differently. There might
still specific object scaling. Changing transforms or probably more specifically poses will need a very fast path. Not
sure to what extend the cullers are ready for it"); proposed, TRANSFORM not to start before it is agreed:

- **Three things, not one "placement"**, each with its own home:
  1. **The data's unit**: a constant of a list (its positions and radii in another unit than the canvas's), never
     changed while drawn. Not an object's transform. Candidates: a scale on the list read where its poses are composed
     (as a grid's `step` is), or on the canvas's world. Model's or the canvas's API: the author's call.
  2. **An object's own transform** (a scale, a move, a turn of one object, changed often): one uniform is its fast
     path, so the draft's 1b (every page composed again a change) is wrong for it and is withdrawn for it; the draft's
     1 stands for it (the parts named, the occluder and the bounds right).
  3. **Poses changed** (a frame step): no fast path today, by reading. A page store's posed page is let go and added
     again whole (its runs, records and values written, its poses composed again on the GPU); an unpaged object's grid
     is built again on the CPU and its cull's cells with it. Not measured.
- **A measurement before a design**: poses changed every frame on a page store and on an unpaged object of poses, at a
  share of the pages and at all of them, CPU and GPU time apart; the cull structures that are spatial (page boxes,
  cells, the instance grid, the occluder grid) listed with what each does on a moved pose (built again, refitted,
  padded). TRANSFORM's first item; its design follows the numbers.

Re-planned 2026-12-12: parked before Gate 0 (the author: "No, just note these as concerns and targets"). Nothing of
this work is built now; the draft and the lines above stand as notes, the concerns and targets in `followups.md`.
