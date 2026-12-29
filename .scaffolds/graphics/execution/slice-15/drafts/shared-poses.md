# What a list's layers hold alike, held once

The draft for GATE 0 of [the plan](../plan.md), its order as of the second review. Off the store "object" is a merged
render object, "layer" a representation of the list.

## Measured

`scripts/memory-use.mjs`, the viewer's default effect whole, WebGPU, one run a case, MB, before any change:

| Pack (copies) | store | GPU | peak | copies' data | store's values, tables, regions | data pages | lists drawn | cells | arrays |
|---|---|---|---|---|---|---|---|---|---|
| `isg_mature` (0.46 M) | off | 269 | 299 | 47 | | 32 | 28 | 5 | 105 |
| | on | 325 | 358 | 45 | 84 | 43 | | | 114 |
| `MG_1184` (2.1 M) | off | 580 | 629 | 218 | | 88 | 33 | 24 | 213 |
| | on | 1017 | 1080 | 268 | 389 | 140 | | | 261 |
| `yeast_slab_z600nm` (6.9 M) | off | 1731 | 1779 | 708 | | 486 | 107 | 79 | 778 |
| | on | 3329 | | | | 870 | | | 1114 |
| `yeast_cell_atoms` (31.5 M) | off | 5197 | 5230 | 3241 | | 574 | 491 | 360 | 1410 |
| | on | 8978 | 9311 | 3772 | 3486 | 1376 | | | 2601 |

- **The peak is no problem of its own**: 1 to 11 % over what is held at rest.
- **A layer's poses are the same bytes**: every kind places a target about `ParticleTarget.getCenter` (a shape's without
  one about its geometry's), a structure's or sites' scale is the list's, a shape's or volume's by its radius where asked;
  a target's copies are in one order (`Particle` caches the groups a list), and layers of one node hold one list object.
  Not the same: a layer with a transform of its own, targets of matrices, built grids, near copies.
- **The marks are the same bytes too**, held an object: off the store 90 in all, on it 441 (ten objects, each a
  byte for every slot of the store's 5,640 pages, which are 68 % full).

## ROOM, built

The buffers of the store sized to what a list brings, the cell on the store in MB:

| | GPU | peak | poses | values | lists | data pages | tables |
|---|---|---|---|---|---|---|---|
| Before | 8978 | 9311 | 3772 | 2115 | 1110 | 1376 | 240 |
| Now | 7654 | 7983 | 2882 | 2115 | 1078 | 950 | 240 |

- The pose slots of a sync's pages reserved at once and the segments' rows put before them first, a buffer's growth
  capped at 128 MB to spare, the pages counted from the list, atoms' and tubes' arrays laid out with no share to spare.
- **Faster too**: the whole cell 23 to 33 ms a frame before, 16.3 in both runs now, as off the store (16.4); close up 12
  to 16, now 8.9. Why, tested: 1.3 to 1.6 GB of what a frame reads lay in the computer's memory before,
  none now. The same draws with 2 GB more held by every frame, which still fit the 12 GB card: 16.3; with 3.4 GB more, 1.6
  of it off the card: 71. The build before lost it while loading and never had it back, 2.5 GB of the card free at the
  end: likely as its buffers grew by copies, the old and the new held at once. So a large buffer is made at its size, not
  grown to it: SHARE's too. The other packs, which fit before: no difference. The pictures are the same.
- The other packs: the slab 3329 to 2773, `MG_1184` 1017 to 901, `isg_mature` 325 to 312.

**After a session** (`--tour`: in to the center, out again, both paths from one camera; the cell with ROOM and IDLE):

| | whole | whole again | peak | data pages | surfaces |
|---|---|---|---|---|---|
| Off the store | 5197 | 5746 | 6195 | 574 | 335 |
| On the store | 7680 | 8163 | 8514 | 1163 | 267 |

One run a path. The surfaces' and cartoons' levels made while loading differ from run to run (whole, off the store: 5146
to 5457), the poses, values and lists don't.

- **IDLE, built: the density texture was kept for good**, one per context for the surfaces made one at a time (one too
  large for a batch), only ever grown: 114 after this tour, 861 past the cell's largest target, of 637 x 637 x 278 cells
  at its finest. Let go now once unused for 3 s, as the scratch buffers (`noteScratchTexture`): a zoom past that target
  holds 8875 after, 9729 before. Any structure's surface made alone gains.
- **LARGE: that surface's making still takes 2.8 GB for a few seconds** (the texture, its scratch and the extraction's by
  the whole grid; 11.8 GB at the most), on both paths. In bricks, as a batch's, it would take what its atoms reach.
- **The marks grow with the objects**: the levels made near are objects of their own, each with every slot's colors and
  marks again: 213 MB more on the store after the tour, none off it. MARKS saves more than the whole view tells.

## SLOTS and SHARE, built

The cell off the store, whole, in MB:

| | GPU | peak | copies' data |
|---|---|---|---|
| Before | 5197 | 5230 | 3241, eight buffers |
| Now | 3003 | 3088 | 1094, one buffer |

- **No slower**, as finished (ms a frame, median of the pages timed, before and now):

  | | off, close | off, whole | on, close | on, whole |
  |---|---|---|---|---|
  | the cell | 14.7, 15.0 | 16.4, 17.1 | 9.8, 9.1 | 16.6, 16.6 |
  | `isg_mature` | 24.2, 24.4 | 1.9, 1.8 | 22.4, 22.4 | 2.2, 2.3 |
  | `MG_1184` | 7.3, 7.4 | 3.0, 3.1 | 8.4, 7.7 | 3.2, 3.2 |

  Two pages each; six for the cell off the store close, 14 for `isg_mature` on it close. The same draws. Single pages of
  either build are up to twice as slow, never one twice: 40 loops in one page of each have the same median, with stalls
  between frames in both, and nine fresh pages of the new one are all even, so they come from outside of the page.
- **The same pictures**, that differ from the build before no more than two runs of one build do (`MG_1184` whole, three
  runs a build: 0 to 44 pixels in both cases, the same ones; two runs a build had shown them between the builds alone).
- **A list posed anew each frame gains no spare buffer**: 1 M copies in three layers 76 to 82 ms a frame shared, 81 to 82
  each with its own (100,000: 18 to 21 both), so the second set of a played list is made and freed a frame.
- **The same array is not the same poses**: an app may write one in place for each frame and pass it on
  (`Particle.withPoses`), which each object's own buffer took. So poses tell the list their values are of
  (`InstancePoses.source`): moved and retargeted copies of a list keep it, a list posed anew has its own.

## What the readers leave room for

Every pass reads an object's instances through one binding, `CulledData`: its segments' rows and its poses. Of the 8
storage buffers a stage may bind (WebGPU's core limit) the sphere raster takes 8, the store's cull 8, the raster's
regions 7, the cells' instance copy 7. So nothing may move into a binding of its own: a first design did (poses beside
the rows) and would have left out the raster, all spheres.

## The design, off the store

1. **SLOTS: two numbers.** A region's entry is a **slot**, where the pose is; an **instance** stays an object's own, from
   0: its colors, marks, picks and cells. The poses stay as they are, f32. The segment index a copy (4 bytes) becomes the
   number of its **part** (a target's copies), the rows are by part, and a row's free words (10, 11, 15) hold its
   segment and the slot of its first instance less that instance: one read more, of the row read already, and the pose
   waits for none.
   What starts from instances finds the segment otherwise:
   - The kernels by a table of each workgroup's first segment (4 bytes per 64 copies, in `segmentData`), and between two
     entries a search by halves (6 steps at most), not a walk: lists of many small targets.
   - The lists in the object's own order by the offset added to their records' first instances (`merged-list-shift.ts`): no index
     of slots, 4 bytes a copy an object.
   - `segmentData`'s first slot is its region's base where there is one (`regionBases`): the first instance is a word of
     its own. `drawn-levels.ts` reads entries as instances: by part then.
2. **SHARE: a set of poses**, one buffer: its objects' blocks first (header, rows: 0.4 MB for 5,600 targets), then the
   parts' numbers and the poses, a range a part. An object binds it from its block on (a binding's offset), so readers
   and bindings stay as they are; the header says where the poses start. A part is the same where its arrays (positions,
   rotations, scales, indices), what their values are of, its `first` and `count`, and its center, scale and matrix are.
   So `gl/` knows no list. A
   part with an order of its own (a grid built), a matrix that is no similarity or a subset of a target (near copies) is
   not shared: its object keeps its data, as now.
3. **Life**: a compute context's, held by its objects, a part's range freed with its last holder, the set with its last
   object. Room for up to 32 blocks from the start (14 MB for the cell), but for no more than a 32nd of its slots, so that
   a later layer moves nothing. New parts, or more blocks: a larger buffer, the parts copied on the GPU to the slots they
   had, every holder's cell set to it in the same step, and its header and rows written by it again: not copied, as in a
   frame a host encodes the copies run after all that is written meanwhile. Where half is free it is made smaller, once
   nothing was let go for three seconds: only then slots move, between frames.
4. **Posed anew** is new arrays or another source, so other parts: written in place where one object holds the set, as
   before; else a second set, the first freed as its last object moves over. Why: objects are updated one after the other
   with frames between. While a list plays two sets are held: 2.2 GB for the cell, more than at rest, less than before.
5. **Too large for a binding**, or rows (by the parts' numbers in the set) that take more than its own data would: the
   object's own data, as before; checked before a buffer is made.
6. **CELLS**, after them: a copy's cell (4 bytes a copy an object, 360) once a list, the bit that says it was drawn an
   array of bits an object. Open: a member's class of cells is by its own radius, another in each layer.

SLOTS and SHARE are built, timed and compared one after the other; over 3 % slower a step goes no further.

Left out: **PACK** (the part's number in the pose, its rotation as snorm16). Why: measured before, a rotation decoded in
the raster is a third slower (5.9 to 7.9 ms), and with the numbers held once it would save 120, not 360. Numbers of two
bytes (60) where a list has under 65,536 targets: with SHARE if they cost no time.

Rejected: rows in a buffer of their own (above); an instance that is its slot in every object (kernels, colors by
instance and `aSegment.w` count from 0 an object); each segment's threads padded to 64 (lists of many small targets).

## The design, on the store

1. **STORE**: the values, records and composed poses the list's, a layer keeping its members, stages, cull and lists.
   Its rows before the poses become blocks, as off the store. In the way: a frame's own slots behind the poses; runs
   that name members by a layer's own numbers and leave out what its props skip; pages that come by one culler's wants.
2. **MARKS**, on both paths: one array a layer, then one a list, not one an object. In the way: an object's data pages
   are few (`MaxDataPages`), a shared one takes a binding.
3. **The lists** are 1078 of what is left, 584 of them one layer's: a slot is 8 bytes (an entry and its fade). Nearly all
   of it is regions' first rooms and what each layer has to spare: what a frame that hides nothing needs (`gate-1.md`).
4. **The rotations as stored**, half of the values, are read to compose a page and for a level whose sphere is off its
   member's center. A page's positions and rotations are one block, so letting them go needs a second layout, and
   template pages keep theirs: 350 a store.
5. The last page of each tile is held whole: 110 to 225 a store, less with the rotations gone.
6. A store whose list shrinks keeps the room of its largest view: pages, colors and marks. Not measured.

## What it saves (MB, the cell; estimates but for those measured)

| | off | on |
|---|---|---|
| Before | 5197 | 8978 |
| ROOM (measured) | | 7654 |
| SLOTS and SHARE (measured) | 3003 | |
| Part numbers of two bytes | 2980 | |
| CELLS | 2750 | |
| STORE | | 4160 |
| MARKS | 2690 | 3770 |

So the goal (under 3 GB off the store, under 4 GB on it) takes SLOTS, SHARE and either of the two after them off the
store, STORE and MARKS on it; the rotations and the tiles' last pages are not needed for it. One layer alone gains
nothing off the store, and holds that room more.

## Reviews

1. The first draft (an instance its slot in every object): eleven findings, the ones the design rests on checked again.
   Taken: two numbers, a part's own key, near copies and built grids left out, room by what is culled, one holder posed in
   place, limits checked, ROOM's figure, the order of the steps.
2. The second draft and ROOM as built: thirteen findings, each checked in the code. ROOM: the poses' buffer made twice in
   a first sync, slots past the device's limit kept, a page written twice counted twice, half as much again to spare at
   the first page after, a test that passed without the change: fixed, each test shown to fail against its regression.
   The design: a part's key without `first` and `count` took copies of another target, an index of slots for the lists in
   an object's order cost what it saved, an object's block moved the whole set, PACK's decode was measured slower
   before, `segmentData`'s and `drawn-levels.ts`' use of an instance, a walk over many small targets, two sets while
   posing not counted: all taken, PACK out.
3. ROOM and IDLE as built: seven findings, each checked. A store grown by a page cleared every mark and wrote every color
   again (seldom before ROOM, at any page past a list's own after it): a selection vanished. The room taken from the
   arrays came back on the GPU, given three times there (the array's, its slot's, its data page's): the cell's layers
   221 MB, 586 with one page more, 261 now. Free slots counted that were not one after another, the poses' buffer made
   twice with templates, the frame's slots before the pages' at the device's limit. All fixed, each test shown to fail
   against its regression; the spec's and the script's errors corrected. The build with them against the one before:
   the frame times are the same (the cell 8.9 close and 16.6 ms whole, `MG_1184` 7.7 and 3.0), the pictures too. The close
   up of `MG_1184` varies between runs by single pixels where sticks overlap, in the committed build as well.
4. The fixes of the third, IDLE and the script: two defects of the growth kept (a mark changed while a page is added
   counted markers not made yet, the scene dimmed after it; a layer on every loci missing at the added pages' room) and
   two from before it: a page past the device's limit stayed undrawn once there was room, of two levels of a color a
   particle only the first was written on the store. A layer given while an update ran reached only its new pages. All
   fixed, each test shown to fail against its regression. The bytes on the GPU were those of the CPU in 200 random
   sequences of its simulation.
5. The fixes of the fourth, twice: eight small findings, none of what is drawn in the app as it is. Pages waiting for
   room looked through every free range at each change (9.6 ms with 5,000, 0.7 now) and took the copies' room for nothing;
   a layer kept from a larger store missed what a smaller one grew by. One from before the slice: a layer changed as a
   page is added left the merged object's averages as they were, for good. All fixed, each test shown to fail against its
   regression. The last three fixes had no reader of their own: the reviews' random sequences (300 of the culler, 80 of
   the layers, 11 of which had stopped at that average) find nothing on the finished code. The cell on the store with
   them as with the build before: 8.9 close and 16.4 ms whole, 7680 MB, peak 8137.
6. SLOTS and SHARE as built, by what reads them: no frame draws wrong data. Between frames it did: after another layer's
   change (of another canvas's too) a pick, or marks redrawn over a view at rest, drew none of the object. An older fault
   beside it: marks redrawn after a ray's pick left the ghost out of the next sample of an accumulating view. The copies
   by level were counted by the slots of before (a table kept, a read-back waited for). Two tests passed without what they
   test.
7. SHARE by the life of a set: made again in a frame a host encodes, its blocks were copied after their new rows were
   written, so copies stood where others belong; a list posed anew each frame copied the set each time and held more than
   its objects' own data; a target let go walked all free ranges (a list of 5,600: 5 ms, of 100,000: 1.3 s; now 1 and 84
   ms); the blocks of tens of thousands of small targets took more than their slots; a copy into a view of a buffer went
   to the buffer's front. All of both fixed, each test shown to fail against its regression; the parts of the test's own
   objects had shared one color, so that rows left unwritten were not seen: they have their own now.
   Left as they are: an object of 60 % of a list, one of the other 40 %, then one of all of it hold 1.4 times the list; a
   layer sized by radius shares only among targets of one radius run; a list moved in place beside a layer made after
   the move is held twice until the first is updated.
   From before, not of this work: poses of over 64 MB written in a frame a host encodes take the last batch's values
   (`createCulledPoseExpander` writes its input again after a submit that does nothing there).
8. The fixes of the sixth and seventh: five findings. Illumination's iterations after the first drew what was culled for
   a ray's pick (a fault from before) or nothing where slots had moved, so a glow was gone from the image. A set that grew
   moved the slots of a canvas recorded before into a host's frame. An object without copies was culled at each pick and
   mark. The rows of a set without new parts were counted one too many. The specs said what the code no longer did.
   Fixing the first by a cull an iteration showed why that is not free: a cull reads its counts back, a still view is
   drawn once more as they arrive, and illumination starts over. Since the sixth review's fix marks had done so too. So a
   frame may say that it draws a view again (`createFrame(true)`) and takes that view's last cull. A set grows in place
   now; slots move only as it is made smaller. All fixed, each test shown to fail against its regression; the first forms
   of two did not (their objects were in two sets, or only copies out of view were wrong).
   An open item of the store went with them: there a pixel pick after a ray's pick found nothing (now in the store's ray
   test; the item taken off the package's TODO). Seen on the store too: marks and a ray's pick start no accumulation over
   but where a program compiles for the first time.
9. The fixes of the eighth: three findings, two of them defects. A clip plane moved without a frame since: a pick, marks
   and spheres the raster does not take drew the lists culled by where it was (older; since the eighth's fix for as long
   as the camera rested). Illumination never came to rest where levels are made as a view wants them (older): its input is
   culled by the depth of the frame before, its thickness without, each taking the other's place, so both were read back
   in every frame, and a read that lands draws one. A view's counts and wants were then read a few times, not at every
   cull: the wrong tool (10).
   Four more of the kind showed as this was tested, all from before the slice: spheres on the store had every stage row
   written again twice a frame (the raster's split asked for by one of the two), a layer out of its range was asked for
   without end and never read, a stereo view's samples were culled each by its own jittered eyes, and a view let go was
   not told again where nothing else was culled since. All fixed, each test shown to fail against its regression; two of
   the first forms did not (a range the list's sphere still reached; a read that asked for no frame).
   Left as it is: near a binding's limit a set in pieces refuses parts that would fit in one run (memory alone).
10. The fixes of the ninth: four findings. A view reached in one step was not told its levels off the store with
   illumination, and a view read a few times only did not notice that what hides changed: both from that limit. A list
   nested in another (a template of 4,096 particles, its thickness by itself) never came to rest on the store. And the
   gap under them, from before the slice: what hid others at a resting view hidden, moved or clipped, the others stayed
   missing until the camera moved, on both paths and with the CPU's test. A still view's cull was kept by its view and
   its own data; nothing told it that what is before it changed.
   So the limit is gone and the rule is another: what is drawn has a number, a cull against the depth of before stands
   for the same number only, and reading back draws no frame by itself, only what it finds may (`canvas.md §1`). Tried
   and dropped: clearing the levels at each change (a drag draws each frame with nothing hidden), a number by any value
   written (culls and draws write their own objects'), a list of the names they write (one forgotten and a view never
   rests: the raster's origin, another for each eye, kept stereo from resting; the shader reads the view's own now).
   Shown on both paths: six ways an object stops hiding, four kinds, the culls of samples, stereo, one phase, the CPU
   and illumination. The first form of the test proved little: a frame seen from between the two had left nothing out,
   and spheres of less than a pixel left nothing to compare; the committed code passed it. It is now asked for how much
   is drawn, and the committed code fails 20 of its 26 cases.
   Every GPU test run on it found four more, all from the new rule. A nested pack read by range was drawn empty near: a
   read waiting for its time was not waited for (tracked from the cull on now, and begun at once by who waits for it:
   each settled frame took up to 200 ms longer). A hover drew every empty draw, 297 for 105: they were left out by a
   second frame of the very same view, which none asks for any more (done by a timer once a view rested now). The CPU's
   test drew on where its levels are never of the frame's view (twice at most now). And a test counted a frame asked for
   at each read. Two rules had no test till then: an object left to the CPU's culling, whose last lists of the GPU's lack
   what was hidden then, and the pages of a view primed for an image.
11. The tenth, of that redesign: random events, then at rest (600 bursts of camera, updates, picks, images, stereo,
    samples, the levels' settings) on a device that draws nothing, compared with what the last frame culled by. Four
    findings, each with its sequence; two of the redesign: a store's object lost what it asks for where another's cull of
    the same frame came after its own (its sticks or finer surfaces not made till something else drew), and stereo with
    a host's own view offset was culled by an old view. Two from before the slice, of the same kind as the tenth's gap:
    a move a host makes in `frameStarted` came after the frame was asked whether another must follow, and the first
    frame drawn straight to the drawing buffer hid by the levels of the frame before, none after it. Fixed, each with a
    quick test that fails without it (`canvas3d/_test/culled-at-rest.test.ts`); the random events find nothing now.
    An odd figure, explained: a frame drawn alone took 2 ms longer (the cell on the store, whole: 25.0 for 22.6), in no
    other measure. Its GPU work is the same call for call; the reads begun within a frame had submitted it in 11 parts,
    so the GPU culled while the CPU recorded, and all in one part it waited. One submission after the culling gives that
    back (22.4).
   Two tests failed now and then as all of them ran, neither by what is drawn. One raced frames against an update of
   100 ms (`webgpu-target-switch`: 2 of 12 runs), lost where another's work on the GPU held a first frame that long; the
   update's first turns last a frame each now (with frames 150 ms longer: 8 of its 11 cases failed, none now). The
   other (Struct\*'s `placed-webgpu`) waits at most 30 s for the sequence viewer's modules, loaded as they are asked
   for: 11 s alone, and as all run its worker idles up to a minute while Vitest hands them out; the slice before had it
   too. Left: theirs, and the limit is not the cause.
12. The fixes of the eleventh, short: six findings, one of them of the redesign, one of the eleventh's own fixes.
    A host that writes in each `frameStarted` with no second phase drew without end (of the tenth's redesign: 61 frames
    where 5 are enough), each frame asking for one after it. From before the slice: a camera moved in `frameStarted` was
    taken by the samples after the first, culled for the view before it, and the next tick found nothing changed; a move
    taken by an update between frames was never drawn; the one opaque object hidden or made transparent left what it had
    hidden missing, no levels being built to find that. The early submission of the eleventh was made at each sample,
    also where nothing was culled (9 a frame of 4 samples, 6 now). All fixed, each with a quick test that fails without
    it. Left, on the TODO: a chunk of draws changing each frame is recorded anew where a frame has several submissions
    (counted as frames; before the slice too).
    A last frame that hides nothing had to be asked for by its own test: the first form counted the frames alone and
    passed without it.
13. The fixes of the twelfth, and the files made shorter: three findings, none in the moved code. With the CPU's test on
    (off by default), copies stayed missing at rest after a frame without one: of the lists culled with a test, kept
    since the twelfth had frames without one at the same view. In stereo, a camera a host moved and updated in
    `frameStarted` was drawn by eyes made before it, and nothing followed: the view was taken for drawn. And a move too
    small to be one (a damped move's last steps) made a mark over that view draw the scene again, the matrices being
    compared exactly. All fixed: lists culled with a test stand for none after; a move is found by the camera's count of
    them, and a frame's view is the one its passes begin with. The first fix's own test, written to fail without it,
    failed with it too: from before the slice, draws recorded of such lists were replayed by a frame without a test
    where nothing else had changed, so no cull ran. Fixed as well. Random events with the CPU's test on: 2,000 bursts
    without a fault, where the code before the slice has 41 in 400.
14. The fixes of the thirteenth: ten findings, two of them of this step's own. A camera whose state or size makes no
    view (a move along its up, a container without a height) kept that state's planes, so the samples after it were of
    no view, and a view shown again could stay one. And a move found by its count alone took a host that moves the
    camera away and back after each frame for one that moves it. From before the slice, each needing a host that acts
    inside of a frame's event or a rare setting: what the levels are primed from, the lists of a pick and the scale line
    were made before `frameStarted` and stayed; a ray's pick was tested by the levels of the canvas's view; the canvas
    set its own on the renderer between the iterations of an illuminated image. Fixed in one place where they could be,
    as a frame begins, each with a test that fails without it. Left, on the TODO: a plan of a host's own after a move,
    and the renderer reading some of the camera's state. Random events, 3,200 bursts with illumination really drawn (it
    needs two device features on the stub, which the earlier runs did not set) and 4,000 without it: no fault. The fixes
    are in `Camera`, 38 lines over the 800 kept for a file: its planes' distances have a file of their own now.
15. The fixes of the fourteenth, the last round: four findings, all of those fixes. Three by one of them, which took a
    camera moved away and back for unmoved: a frame or a pick may have been of the view between, and nothing followed.
    It was for a host that no code here has, so it is out again, not mended. The fourth: an update too small for a move
    left its drift in the camera's matrices until a sample put them back, so a frame asked for at rest found its levels
    stale for ever (8 frames for 4 in stereo or with one phase). An unmoved update leaves the matrices alone now: the
    simpler rule as well. A random sequence that seemed to hide by other levels was the test's own mistake (it judged a
    frame by a state of no view).

**For the pictures of the next steps**: close-ups of one build differ between page loads, of the older one too, by a few
single pixels and faint ones around them (the occlusion and the smoothed edges spread them: tens to 10,089 of 960,000,
33,210 once). The cause: a surface made on the GPU on demand is computed at its place in a batch, what a batch holds
goes by timing, and its rounding moves some positions by a step of their 16 bits. Read by pixel (`queryIds`,
`queryDepth` at `pickScale` 1; the full cell close, seven pages a build): the same copy at each but at most four of
960,000, another depth within surfaces alone, by at most 0.26 Å. Within a page a picture repeats exactly, with the
culling off too. So two builds are compared by what is at each pixel, or by several pages of both, before a difference
is taken for one.

## What the reviews showed: too many answers to one question

Sharing poses was reviewed twice and right by the third round. The seven rounds after it were about a still view: what
of it may stand, and whether a frame must follow. About half of what the last five of them found (27) came from the
fixes of the round before, the other half was older. That is the area's shape, not bad luck: about a dozen places each
keep something made for a view and decide by a key of their own whether it still holds.

- before this step: the frame's token (`lastCullFrame`), the CPU's kept lists (`createCullView`), the draws recorded
  (`isSameInputs`), the CPU test's levels catching up (`noteCulled`), the empty draws left out (`recordsCompact`);
- added by it: the scene's content number, the camera's count of moves (`hasMoved`), the levels' staleness
  (`isPyramidStale`) and their rounds, what a read-back belongs to (`latest-reads`), the frames that follow
  (`FrameRequests`), the rest timer (`view-rest`).

Of the code written, sharing is about 750 lines in 11 files; the still view, frames and the camera about 1,300 in 34.

**Taken** (the author: "Simplification first"): one stamp for a view, a step of its own before more memory work
(`one-stamp.md`). What is made for a view is kept by the view's number, and a frame must follow where the last one's
levels are of another number than is shown.

**For the fold-back**: the rule that each fix round is reviewed until one finds nothing let this go on. A round's older
faults go to the TODO, unfixed; where the second round still finds faults its fixes made, the lane stops and says that
the area is too complex.

**For the fold-back**: `scripts/frame-times.mjs` gives `ms` as a mean of 120 frames, not a median as it says. One
stall of the card by another program (frames of 400 to 600 ms) made a build look three times as slow. The median time
between frames tells the two apart: print it, and the longest.
