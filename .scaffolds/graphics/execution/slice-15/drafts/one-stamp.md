# One stamp for a view

A step that only simplifies: no picture changes, and no count of culls or frames but where named below. Asked for after
the reviews of the shared poses (`shared-poses.md`, "What the reviews showed"): a still view was right only where about
a dozen places agreed on whether what they hold is still of it, each by a comparison of its own.

## The two questions

1. Does what is kept of a cull still hold: for this view, this data, these depth levels?
2. Must another frame follow?

Every counter needed for both existed and only advances. What was compared were the values behind them: planes, scales
and matrices by value (31, 32, 44, 61, 66 and 73 floats), or a frame token with "again".

## A. The canvas: a number for what it shows

`shown = camera.viewVersion + scene.contentVersion + otherChanges`. A sum of counters that only advance is the same only
where each is. Told to the levels as a frame starts, and as it is culled (a host may write in `frameStarted`). An XR
frame and a change of the props advance `otherChanges`: neither is a move `Camera.update` counts.

| Before                                                              | Now                                            |
| ------------------------------------------------------------------- | ---------------------------------------------- |
| `OcclusionPyramid.content`, `builtContent`                          | `now`, `of`: `shown` now, and as built         |
| `isPyramidStale`, `isStereoPyramidOf` (matrices of one view or two) | `of !== now`                                   |
| rounds by an object: view, content and build of its last two culls  | `isSettled` of the levels, one answer for all  |
| the CPU test's culled view, lens, content and count of catch-ups    | the number the levels read back are of         |

`isSettled`: levels of `shown` built after others of `shown`, so of a frame that lacks nothing: culled against those, or
completed by a second phase (which builds the first ones). A cull holds where it was made against settled levels, or a
second phase completed it (`createCulledAgainst`).

`ViewHistory.hasMoved` stays by the camera's count alone: a change of content asks for its frames itself.

## B. The renderer: a number for a culling view

`LodView.version` made at every `update` (`createViewNumbers`): the planes, the scales, the spread and the model scale
by value against the last views (a canvas, its pick, a side view, two eyes, a screen object's camera each), the number
of the one they equal, else a new one, unique over all renderers. By value once an `update`, by number everywhere after.
A view of the last two frames is never let go, however many there are.

- The visibilities and the draw lists' snapshots keep the number; their copies of the 32 floats, `isSameView` and
  `viewChecked` are gone. The planes stay as floats for the tests inlined in the visibility loop.
- Views drawn together (a frame's jittered samples, a stereo camera's eyes) have one number: their levels' scales are of
  the culling they share (`CullView.projection`).
- The ghost's view is the number after its base's (`LodView.getGhostVersion`).

## C. The cullers: keys of numbers

An object's last cull is of: the view's number, its data's, its own range's version, the ghost, the raster's split, the
levels' numbers. `merged-gpu-view.ts`, the planes in both keys of the page store and the 31 floats of a merged object
are gone. The raster's split stays by value (four numbers): it follows from the camera, not from what is culled by.

## D. Asked always, skipped where it holds

A culler says which view its lists are of (`MergedCuller.view`; 0: none, its data changed since). Every pass that draws
a view but a frame's first asks `Renderer.prepareCullView` after its `update`: a pick, a further iteration, the
thickness (`isWhole`: nothing left out as hidden). Marks redrawn over a frame ask its `prepareCull` again, so by its
levels. An object whose lists are of the view returns at once. Gone:
`isGpuCullStale`, `isPickCullStale`, `createFrame(true)` and `Frame.again`, `Renderable.isGpuCullStale`, what an object
kept of its last cull (its clip objects, slots, transform), the thickness's frame of its own, each caller's own question
before it draws.

The frame token stays, as "culled once a frame": a second eye or sample of a frame whose levels are not settled. The
CPU's lists hold for a frame and a view (`CullView.isOf`).

## What it took away

Against the state before the step: 492 lines added and 838 removed in 29 source files, 280 fewer without comments and
blank lines. What the shared poses had added to those files, 334 such lines, is 54 now.

## Measured

Frame times in ms, before and after the step, each the best of two runs or more (another program's work on the card
stalled some), the draw calls the same in each:

| Pack            | off, close  | off, whole  | on, close   | on, whole   |
| --------------- | ----------- | ----------- | ----------- | ----------- |
| full yeast cell | 14.6 / 14.6 | 16.6 / 16.6 | 8.9 / 9.0   | 16.6 / 16.6 |
| `isg_mature`    | 24.2 / 24.2 | 1.8 / 1.8   | 22.1 / 22.1 | 2.4 / 2.0   |
| `MG_1184`       | 7.4 / 7.4   | 3.1 / 3.1   | 7.7 / 7.7   | 3.0 / 3.0   |

Counted on the stub device, a session of 15 steps (moves, marks, picks, rays, objects hidden and shown) with 15 sets of
props, before and after: frames, culls, passes and draws the same in 203 of 225 steps. Fewer where the CPU's test runs
with a second phase; more in one kind of step alone, the camera moved away and back between two frames (below).

A still view with illumination draws no frames without end: three packs, both views, both paths. Every picture scene
passes on the three backends.

The full cell's memory on the GPU as before: 3,003 MB off the store (3,088 at most), 7,619 MB on it.

With the review's fixes the cell and `MG_1184` timed again: the same within 0.2 ms, but for one run at 70 ms (the cell,
whole, on the store) of the build without them, not seen in its second: other programs held 3 GB of the card then, so
with the cell about 11 of its 12 were in use. The pictures, the counted session and 1,792 more random bursts: as before
the fixes.

Every WebGPU test passes, in two full runs; in a third, after the review's fixes, all but one of Struct\*'s
(`features/camera/_test/placed-webgpu.test.ts`). It times out in 6 of the 11 full runs kept since slice-14's gate, that
one included, waiting 30 s for the sequence viewer's code; alone it passes in 15 s, the code imported in 3.5. Not of
this work, left alone (`packages/graphics/TODO.md`, Tests).

## What behaves otherwise

- Off the store with a second phase, a still view culls once fewer.
- A frame culled by older levels whose own were then not read back (failed, waited for too long) is drawn again: before,
  what came into view in it stayed missing at rest.
- A camera moved away and back between two frames is culled for again, and may draw one frame more.
- XR's second eye takes its levels by the first eye's scale, as its culling did.
- On the store, a room that grew is culled for again once for all its objects, not once an object.
- A canvas resized at the same aspect culls once more; so does a pick of the overlay's or the screen's objects with
  multi-sampling, in stereo twice.
- An object of the overlay alone has its empty records left out once the view rests (250 ms), not with its next frame.

## The review

One reader, with the state before the step beside it. Three faults, all of the step, all fixed, each test shown to fail
without its fix:

1. An object culled on the GPU was not drawn, nor picked, once its transient transform was written with no update of the
   object: its lists were of no view, and a cull took no notice of the transform. In the app none: the move tool, the
   only one to write it, updates the object with it.
2. A pick before the next frame, the object updated and the camera moved since the last, drew what the CPU culls by the
   lists of the view before: copies come into view were missed. Where nothing was updated this was so before the step
   too.
3. Marks redrawn after a ray's pick showed the outlines of copies the frame had left out as hidden (707 values of the
   test's image), gone with the next frame: they were culled as a further view, against no levels.

What the three have in common: D's rule was applied where the lists' owner had one more input (1), or one more reader
(2), or where "a view but a frame's first" was taken for marks, which are of the frame (3).

## Left alone

What is read back (`latest-reads.ts`), the rest timer (`view-rest.ts`), the records' compaction, the follow-up frames'
limit (`frame-requests.ts`): each answers a question of its own.
