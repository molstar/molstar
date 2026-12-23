# Thread RESIDENT: GPU geometry off the store, every copy resident

**Started from**: the author, on yeast as Gaussian surfaces zoomed into one protein: "for gpu geo nothing should be
reuploaded, everything should happen on the gpu (minus some async readbacks to inform cpu)". **Base**: `e1583739a`.
**Status**: closed. **Lane id**: RESIDENT.

## Question

Off the store, all of a list's data fits on the GPU (the author: "the store is needed when there is more data than the
gpu can hold"). Can GPU geometry off the store be drawn with nothing uploaded after load: every copy's pose resident
once, each copy's level picked on the GPU, a level's geometry made on the GPU into the arena, the CPU told only by
async readbacks (the target-levels wanted, the surfaces' counts) what to make or let go?

The plan, revised as steps settle:

1. **Survey and design**: what the merged GPU cull does today (copies per member and level object, levels per member)
   against the store's (a copy's stage on the GPU, stage rows, records); the resident path's form: one object per kind,
   its members the targets with all their copies, its cull picking each copy's level and writing the draws, a target's
   levels ranges of the arena.
2. **Poses resident once**: a list's copies' poses uploaded once, read by every object of it; a level change writes no
   copy.
3. **A copy's level on the GPU off the store**: members fixed (a target joins no object), a level a row; the wants read
   back (a target's level, its nearest copy's distance) in place of near copies, instance grids and the nearest-copy
   search on the CPU.
4. **Draw records on the GPU**, both paths (the store lays them out on the CPU each frame).
5. **Surfaces in batches**: a target's atoms resident, many targets' density and extraction a submit, their counts one
   readback, the level records written from them on the GPU. Step 1 built:
   "Design (surfaces in batches)".
6. **Writes on change alone**: rows and tables written for the targets that changed, nothing on a still frame; the
   levels' bookkeeping by the readback, not every target a frame.
7. **The store's own draw cost**: spacefill draws in about 100 ms on the store, 15 ms off it (the author); the store is
   for lists larger than the GPU holds, and should draw near the resident path's cost.

## Steps

1. **Merged path profiled zooming into a protein** (yeast, Gaussian on the GPU, low quality, tolerance 8, solid
   interior off; 40 frames from the whole cell to 800 Å, then 40 frames turning): 105 s zooming (frames 0.5–7.6 s),
   61 s turning (0.4–5.1 s). 35% re-creating merged level objects (`createMergedCuller` → `writeCulledData`, every
   copy's culled data written again), 18% merging their members again (`mergeRenderObjectsByType`), 15% extracting
   surfaces. Kept: the cause. Harness outside the repository
   (`webgpu-yeast-prof11.test.ts`, in the session's scratchpad).
2. **Which objects are made again**: the coarsest grid's object (5,300 members, 29.6M copies) made again 29 times in
   the zoom, each time one to eight targets joining as their coarsest surface was made; none left. A merged object's
   members are fixed at its creation (about 30 arrays by member count), so joins cannot be appended without a
   growable object and an appending culler. Course changed: the author rejected appending in place for GPU geometry
   in favour of this thread. Logged by a temporary line, removed.
3. **The store on the same path**: 19 s zooming, 9 s turning, but 1.1–3.3 s a frame turning the whole cell (the merged
   path 0.14–1 s) and 37 s to the first settle. Its CPU per frame: draw records laid out (`layoutRecords`, about 3 MB
   uploaded a frame), stage and member rows, data pages again (`updateLayers`, 1 MB), the levels' bookkeeping walking
   every target (`tell`, `heldBytes`, 7–11% close up). Surfaces: a target's atoms gathered and uploaded for each, a
   submit and a readback each extraction. Kept: the list of what goes through the CPU, items 4 to 6 of the plan.

4. **Survey: the merged GPU cull already picks a copy's level in one object** (`merged-culler.ts` `refreshSegment`):
   per member its levels' first index and count (`segmentLevelFirsts`, `segmentLevelCounts`, from `lodLevels` rows'
   `[5]` and `[2]`), each copy's level by its distance on the GPU, the draws' arguments per member and level read
   back already (`compactRecords`); a change of levels alone is no new layout (`isLevelsChange`: the copies not
   written again). So the store's member model (a target one member, its levels rows into the arena,
   `paged-surface-levels.ts`) fits a resident merged object without pages. Limits found: the cull handles 4 levels
   (`MaxCullLevels`, as the store's `PagedTableStages`), a surface target has up to 6 grids and its octahedron; the
   arena is split (two arenas seen), a target's levels possibly in both. Kept: the design below.
5. **The culls take eight levels** (the author: "Raise to 8"; cost weighed: an index region a level, about 127 MB a
   level for 31.8 M copies, against a second object per copy): `MaxCullLevels`, `PagedTableStages` and
   `MaxMeshLodLevels` 8; a merged member's per-level texels continued in four more (`SegmentTexels` 12), the cull's
   segment rows four vec4s (`CullSegmentFloats`), its ranges a second `mat4` (`uLevels2`), the culled data's segment
   rows five vec4s (own starts of levels 4 to 7); the instance pass loops the object's levels, not four. Kept at four:
   the builders' levels (`DefaultMeshLodLevels`: cartoons, tubes, a target's surfaces off the store) and the sphere
   raster's (spheres' chain). The store's surface targets draw their seven levels now (capped at four stages before).
   Tested: members of seven levels drawn at each level alone, unmerged, merged on the CPU and on the GPU (Dawn) and on
   WebGL; with the old limit the GPU cull drew nothing at level 4.

6. **A flat list's GPU surfaces one object, every copy resident once** (`resident-levels.ts`): a target one member, its
   octahedron with all its copies; finer surfaces without copies, drawn through the member's levels as the store draws
   them (`createStoreSurfaceLevels` reused, its host the flat list's). A level made or let go writes its member's row.
   A merged arena object holds a page table base a level off the store too (the store's layout: one shader path). The
   wants are still the CPU's nearest copies (`MergedWants`): the readback is next. Colors by vertex keep the levels as
   objects. Grids a target is too small for are not made again (they were, as copies of its coarsest kept).
   Tested: the target-levels suite's images as before, its counts by surfaces in place of objects.
7. **Models, not copies, set the cost** (the author's reading, measured): `isg_mature` (100 targets, 460 k copies) turns
   at 36 ms a frame, `yeast_atoms_3x3x3` (3,216 targets, 196 k copies) at 118 ms, 16 ms of each the harness' wait. The
   latter is the thread's measure from here (the author: the full cell's scaling at a size that runs in a minute).
   Off the store as before / as step 6 / the store: whole turned (20 frames) 4.1 / 2.4 / 1.15 s; zooming to a protein
   (40) 18.1 / 7.7 / 10.0 s; turning close (40) 10.0 / 6.0 / 5.7 s; the representation made 6.3 / 9.1 / 10.0 s (every
   octahedron extracted on the GPU, one at a time). Single runs.
8. **Passes over every target a frame kept** (`getCullLevels` once a sync, the held levels' bytes summed on a change):
   zooming 7.2 s, turning close 5.2 s; the whole turned the same (2.3 s). Left there: a draw a target and level,
   recorded and submitted each frame. GPU culling forced (`gpuCulling` auto takes the CPU's here: few copies a draw)
   gains nothing by itself: the same draws, indirect. So item 4 (draws not by target) comes before item 3's readback,
   with item 5 for the load.

## Design (step 1)

- **One object per kind and arena, members fixed**: a target one member holding all its copies (their poses written
  once at load), never a member joining or leaving as levels are made.
- **A member's levels rows** as the store's (`StoreSurfaceLevels.getLevels`): a level made points into the arena (its
  first index and count), one not made drawn by the nearest coarser made; a level made or let go writes that member's
  row alone (`isLevelsChange`, no copy written).
- **Wants by readback**: the draws' arguments per member and level (already read back for compaction) tell which
  target-levels draw copies (with draws by size class: a buffer of its own, below); levels made on demand by them, in place of near copies, instance grids and the
  nearest-copy search on the CPU (`getNearestInstance`).
- **Levels**: up to eight a member (step 5).
- **One arena a list** (step 6): every level of a list's targets is made in the arena its octahedra are in
  (`reserveVertexArenaPages` `beside`), grown for it first; a level with no room there is made elsewhere and not drawn,
  the coarser one in its place.
- **Index regions by what is drawn** (built): a region a level had a slot for every copy, the identity region one more:
  881 MB for the cell (31.5 M copies, six levels), where a view draws 0.1 to 1.6 M copies (24.8 M in the first frame
  without occlusion), nearly all at the coarsest level. Now the coarsest level's region has room for all; a finer one for a
  16th of its copies (256 at least), and half again what a cull read back needed. A copy without room is drawn at the
  coarsest level until its region has grown: none missing, no pass more. The identity region takes no memory (the
  indices past the buffer's end), an order set for CPU lists a buffer of its own.
  - Measured (cell, low, tolerance 8): 881 → 178 MB, all GPU buffers of the whole view 2,985 → 2,282 MB. The cull 1.82
    against 1.76 ms a phase. Five views, each jumped to: the same copies by level, the images as alike as two runs of
    the same code; no region had to grow.
  - Weighed, not taken: counting first and placing by prefix sum (the two phases' appends make both passes run twice:
    a guess of 1 to 3 ms a frame); regions shared from both ends by levels two apart (half the memory at most).
  - Not for spheres' levels (a copy at several) nor a band by each part's distance: full regions as before.
- **Left of the cell's GPU memory**: the copies' data 1,385 MB (44 B a copy), their cells 252 MB; the surfaces' scratch
  grids (1.8 GB near) are released 3 s after their last use.

## Design (draws not by target; built by size class)

Measured on `yeast_atoms_3x3x3`, GPU culling forced, one frame of all passes, the records that draw something:

| View    | Draws  | of at most 256 triangles a copy | Their share of the triangles | Draws left |
| ------- | ------ | ------------------------------- | ---------------------------- | ---------- |
| whole   | 15,876 | 15,816                          | 16.7 of 20.4 M               | 60         |
| quarter | 14,450 | 13,392                          | 5.5 of 176 M                 | 1,058      |

- **Leaving out empty records gains nothing here**: these are not empty. Multi-draw is no way out: an experimental
  Chrome feature, not in the headless Dawn, not in bundles.
- **One draw of everything is wrong too**: a draw over several surfaces has no index buffer of its own, so each triangle
  shades 3 vertices; the near levels hold nearly all triangles close up.
- **So by size**: a level of at most 256 triangles goes to a size class (8, 16, ... 256 triangles), and the cull writes
  its copies to a region a level and class, not a level and target. A region is one indirect draw of the class's
  triangles, a surface's missing ones degenerate. At most 6 classes x 8 levels, whatever the targets. Larger levels keep
  a record each (the trial below: 128 in place of 256).
- **The vertex stage** reads the triangle from `sIsoTriangles` (as the arena's lines do), the copy's segment from its
  culled data (as now). The level stays the draw's uniform, so nothing else in the shader changes.
- **The class from the count read back**: before that a surface has its upper bound (1,024 at least), so a record.
- **The list fixed**: the class draws are never predicted or compacted, so they can replay from a bundle.
- **GPU culling always on this path**, not by `auto`'s rule of copies a draw.
- **Wants by readback need their own buffer**: a region of many targets no longer tells which target-level is wanted.
  The cull marks a word a target with the levels its copies ask for, made or not.

### Trial

Outside the renderer, on the buffers the cull left (`yeast_atoms_3x3x3`, one depth and color pass of every copy it
kept, 1280 x 800, a shader of its own: the arena's fetch, the copy's pose, a plain light). Medians of 15; every way's
image equal to the records' in every pixel. _Octahedra_: those of one topology (6,512 of 7,257 target-levels of at most
8 triangles) drawn by one fixed index list, so their vertices are shared. _Written_: a compute pass writes the visible
small copies' triangles into one index buffer, an index the copy's slot (24 bits) and its vertex (8 bits).

| Way                      | Limit | Whole: draws | GPU ms | CPU ms | Quarter: draws | GPU ms | CPU ms |
| ------------------------ | ----- | ------------ | ------ | ------ | -------------- | ------ | ------ |
| records                  |       | 7,942        | 4.1    | 7.0    | 7,279          | 6.8    | 6.3    |
| size classes             | 64    | 1,728        | 5.9    | 1.9    | 2,530          | 6.7    | 2.5    |
| size classes             | 128   | 472          | 6.9    | 0.9    | 1,205          | 6.8    | 1.5    |
| size classes             | 256   | 72           | 8.1    | 0.6    | 675            | 6.9    | 0.9    |
| size classes, octahedra  | 64    | 1,728        | 5.1    | 1.9    | 2,530          | 6.6    | 2.6    |
| size classes, octahedra  | 128   | 472          | 6.6    | 0.9    | 1,205          | 6.8    | 1.5    |
| size classes, octahedra  | 256   | 72           | 6.9    | 0.6    | 675            | 6.8    | 1.0    |
| written, draw plus write | 64    | 1,693        | 12.1   | 2.8    | 2,495          | 7.0    | 3.4    |
| written, draw plus write | 128   | 437          | 17.8   | 1.8    | 1,170          | 7.4    | 2.3    |
| written, draw plus write | 256   | 37           | 23.9   | 1.5    | 640            | 8.2    | 2.0    |

- **The written index buffer is out**: slower at every limit, its draw alone slower than the classes' (why not found).
- **Size classes**: at most 0.2 ms more to sort the copies in a pass of its own (in the cull it would be part of it).
- **What it does not tell**: the renderer's opaque pass takes 40 ms in the quarter view for the same triangles (the
  trial's 6.8), and 4 to 20 ms in the whole one, run to run. Its vertex stage does more, so the classes' extra vertices
  may cost more there. The 40 against 6.8 is a lead of its own, not looked into.

**The other packs**, size classes of at most 128 with the octahedra's list against the records, the same trial (medians
of 11, GPU + CPU ms a pass, every image equal):

| Pack (targets, copies)            | View    | Draws           | Records    | Size classes |
| --------------------------------- | ------- | --------------- | ---------- | ------------ |
| `isg_mature` (100, 0.46 M)        | whole   | 300 to 104      | 0.7 + 0.4  | 1.0 + 0.3    |
|                                   | quarter | 300 to 156      | 5.7 + 0.5  | 6.0 + 0.4    |
| `MG_1184` (848, 2.1 M)            | whole   | 2,609 to 588    | 2.0 + 2.3  | 2.6 + 0.8    |
|                                   | quarter | 2,297 to 1,191  | 3.2 + 2.0  | 3.3 + 1.3    |
| `yeast_atoms_3x3x3` (3,216, 0.2 M) | whole   | 7,942 to 472    | 4.1 + 7.0  | 6.6 + 0.9    |
|                                   | quarter | 7,279 to 1,205  | 6.8 + 6.3  | 6.8 + 1.5    |
| `yeast_cell_atoms` (5,639, 31 M)  | whole   | 7,525 to 78     | 9.0 + 6.4  | 9.6 + 0.7    |
|                                   | quarter | 10,590 to 1,305 | 26.9 + 9.0 | 27.4 + 1.8   |

- The gain follows the targets: none at 100, most at thousands; the GPU's cost at most 2.5 ms.
- The trial's sorting pass reads every slot (6.5 ms at 31 M copies); in the cull it is an append where it has one now.
- **In the full cell the draws are half of it at most**: a frame's CPU about 150 ms whole, 285 quarter; of it
  `tellWants` with `getNearestInstance` 67 and 117 ms, recording and submitting at least 51 and 118. So the wants read
  back matter as much there as the draws, and they cost the GPU next to nothing: proposed first (step 4 before 1).

Steps: 1 the class draws of at most 128 triangles, octahedra by the fixed list, in the renderer's opaque pass, GPU and
CPU time against the records' (stops where a frame of the whole view gets no shorter); 2 every pass, both phases,
picking, transparency, images equal to the records'; 3 always on, the prediction left to the large levels; 4 the wants
read back, `tellWants` and `getNearestInstance` gone from this path; 5 the octahedra of a list made in one batch at
load.

### Step 4 built: the wants read back

The cull keeps per target the distance of its nearest copy drawn (times its factor, both phases), not a word of levels:
the CPU turns it into a level by the target's own ranges, made or not, and it orders the making. Its own buffer, so it
holds when the draws are no longer by target. Only where the GPU culls.

- **Against the CPU search**: the same members and levels, distances within 0.1 Å (a test); in the full cell's quarter
  view held still 410.9 M vertices against 411.1 M. After a jump the levels are told a cull and a read later.
- **At rest**: no frame drawn once the levels are made (a test).

| Pack, GPU culling (single runs) | What                     | Search | Read back |
| ------------------------------- | ------------------------ | ------ | --------- |
| `yeast_cell_atoms`              | whole, CPU ms a frame    | ~150   | ~83       |
|                                 | quarter, CPU ms a frame  | ~288   | ~146      |
| `yeast_atoms_3x3x3`             | turn whole, 20 frames, s | 2.5    | 1.7       |
|                                 | zoom in, 40 frames, s    | 8.5    | 7.0       |
|                                 | turn close, 40 frames, s | 6.0    | 4.9       |

Left of a frame's CPU in the full cell: mostly recording and submitting the draws (steps 1 and 2).

**GPU culling always on this path** (the author: "Always GPU"): `auto` is on for a resident surface's group
(`MergeableEntry.gpuCulling`) whatever its count; set off it stays off. A frame off against on, medians, CPU and whole:

| List (copies)                  | View    | Off, ms     | On, ms     |
| ------------------------------ | ------- | ----------- | ---------- |
| one model (300)                | near    | 0.65 / 1.5  | 1.35 / 2.5 |
| `hiv1_cellpack` (0.23 M)       | whole   | 15 / 18     | 2.8 / 14   |
|                                | quarter | 25 / 61     | 2.8 / 18   |
| `postsynstubby_2` (0.52 M)     | whole   | 48 / 69     | 2.8 / 16   |
|                                | quarter | 51 / 87     | 7.6 / 22   |

`yeast_atoms_3x3x3` by default, CPU culling before and now: 2.3 to 1.8, 7.2 to 7.2, 5.2 to 5.0 s (single runs). A tiny
list pays about 1 ms a frame: the simpler rule taken over a threshold of its own.

### Steps 1 to 3 built: small surfaces drawn by size class

As designed, at most 128 triangles, every pass, both phases, always on where the cull tells the wants. The cull reads
where a segment's copies go from a table (counter and first slot, a level and segment), so the append costs what it did
and the regions take no more slots. An image test against a draw a surface: opaque, depth, picked instances, the clip
ghost and the second phase are equal in every pixel.

Frames of a turning view, medians of 60, classes off against on (single runs, multi-sampling over frames):

| Pack                | View    | CPU, ms   | Whole, ms  | Records issued    |
| ------------------- | ------- | --------- | ---------- | ----------------- |
| `yeast_atoms_3x3x3` | whole   | 54 to 30  | 75 to 57   | 51,832 to 14,516  |
|                     | quarter | 72 to 36  | 119 to 85  | 74,748 to 23,344  |
| `yeast_cell_atoms`  | whole   | 32 to 11  | 49 to 23   | not comparable    |
|                     | quarter | 140 to 66 | 228 to 197 | 157,620 to 48,012 |

(Records issued: one captured frame's, all its samples; the full cell's whole view was captured at 13 samples and at 48.)

- **The octahedra's fixed index list left out**: 0.3 ms a pass at most in the trial, for an index buffer of its own in
  the draw lists and a mark of which levels are octahedra.
- **What is left**: most records still issued draw nothing (the full cell's quarter view: 48,012 issued, 5,536 drawn):
  mostly levels without a triangle, see below.

## The empty draws: steps 1 and 2 built

Records issued in one moving frame (a record once, though passes and phases issue it 1 to 4 times), medians of 20:

| Pack                | View    | Issued | Without a triangle | With one | Drawing something |
| ------------------- | ------- | ------ | ------------------ | -------- | ----------------- |
| `yeast_atoms_3x3x3` | whole   | 3,487  | 2,999              | 488      | 454               |
|                     | quarter | 5,398  | 3,020              | 2,378    | 1,182             |
| `yeast_cell_atoms`  | whole   | 4,549  | 4,476              | 73       | 45                |
|                     | quarter | 9,424  | 6,319              | 3,105    | 1,548             |

Most can never draw: a target's level over an empty range (the grids past its coarsest kept) has count 0 and so no size
class, and the prediction tests the ranges of all targets together, not the target's.

1. **Records of no triangles left out** (`predictRecords`): a count of 0 is skipped, the slot kept in the table.
2. **A level written costs its target, not the list:**
   - `findCullLevels` keeps each member's ranges and counts in an array, read again by its cell's version.
   - The culler writes the changed segments' rows and records alone (`levelsRegions`); a level is laid out whole only
     where a segment's size class at it changed (its region's slots move).
   - `MergedWants.records`: the owner's version of its other writes. While it is the same a sync reads the members whose
     observed cells or levels changed, not all. An update's end and a state set advance it.
   - `heldBytes` keeps each surface's bytes.

A moving frame of one sample, medians of 20, before both steps against after (single runs):

| Pack                | View    | CPU, ms      | Whole, ms    | Merged object's update, ms |
| ------------------- | ------- | ------------ | ------------ | -------------------------- |
| `yeast_atoms_3x3x3` | whole   | 8.6 to 3.5   | 26.6 to 15.6 |                            |
|                     | quarter | 35.1 to 15.4 | 50.8 to 28.7 | 12.6 to 3.2                |
| `yeast_cell_atoms`  | whole   | 11.2 to 3.3  | 26.4 to 13.1 |                            |
|                     | quarter | 63.6 to 23.5 | 190 to 159   | 24 to 7.4                  |

(The update's "before" is with step 1 in place; its times are of profiled frames.)

- **The bound of 5 ms holds for the 3x3x3, not the full cell** (7.4): two syncs a frame each look over 5,639 members'
  versions (2.5), the culler's key of them all (1.4), the changed levels' records (2).
- **Tested**: an object whose members' levels are written one by one equals one made anew from them, in pixels, records
  and instance counts, over 8 changes (none, another class, no class, another start).
- **Tried, taken back**: the targets' turn asking each level's holder instead of a set built of it: slower.
- **The rest of the empty records: not proposed.** About 1,200 to 1,560 records, hidden or with no copy at that level
  in view, at most 4 ms a frame by estimate. Leaving them out needs the last cull's counts read back, and 56 to 68
  records a frame start drawing that the frame before did not: each a hole, unless the cull sends copies of a record
  not issued to a coarser level that is.

### The GPU's time: copies listed at levels they are not drawn at

The lead above (the renderer's opaque pass 40 ms, the trial's 6.8) and the full cell's 159 ms. Timestamps a pass, a
moving frame of one sample, 1280 x 800:

- **The opaque pass was nearly all of it**: 35 of 46 ms of GPU time in the full cell's quarter view; culling 7, Hi-Z 1,
  surfaces made between frames 1.4.
- **Vertices, not pixels**: scissored to a pixel the pass got no cheaper (that frame culled without a pyramid, so no
  clean number).
- **Too many triangles for the copies' sizes**: 183 M drawn, 1 M copies, where most copies in view are under 6 pixels
  in radius and want 8 to 12 triangles.
- **The cause**: the cull listed a copy at every level whose range over _all_ targets held its distance, several of 8;
  the vertex stage dropped all but the target's own, after shading them. One cause of both leads.
- **The change**: the cull tests the target's own starts, already in its data (`nearestLevels`). Nothing new is bound.

The same views, the test on and off in one process (medians of 12, GPU ms; the first "before" of the full cell's quarter
view 33.6):

| Pack                | View    | Opaque pass | Frame drawn and waited for |
| ------------------- | ------- | ----------- | -------------------------- |
| `yeast_atoms_3x3x3` | whole   | 1.9 to 0.3  | 5.5 to 4.2                 |
|                     | quarter | 4.5 to 0.7  | 12.4 to 8.4                |
| `yeast_cell_atoms`  | whole   | 5.8 to 3.5  | 13.0 to 11.3               |
|                     | quarter | 20.3 to 2.6 | 31.7 to 14.3               |

- **Triangles** (both phases): 183 to 8.5 M and 43.7 to 18.5 M in the full cell, 47 to 5.6 M and 14 to 1.9 M in the
  3x3x3 (quarter, whole).
- **Images**: equal in every pixel, both packs, both views, two angles each.
- **Whole moving frames by the harness of steps 1 and 2** (single runs): the full cell's quarter view 159 to 39 ms, its
  whole view 13.1 to 10.6; the 3x3x3's 28.7 to 28.2 and 15.6 to 10.3. The quarter views are now bound by the CPU (22
  and 16 ms), the GPU's largest part in the full cell the cull (3.6).
- **Times vary with the GPU's clock**: an idle card runs slow, so single frames differ by two between runs.
- **Seen once**: 20 ms a frame of surfaces made between the frames of a turn, in one run of four; not looked into.
- **Tested**: a copy is listed once whatever its target's starts (fails without the change: 133 for 114).

### The CPU's time: two draws a tick, two syncs a level, a key of every target

Where a moving frame's CPU time went while levels land (nearly every frame of a quarter view):

- **Each tick drew twice**: `commit` drew a changed scene's frame, then the tick drew again: with temporal multi-sampling
  a further sample of a view already left. The viewer does this too. Now the tick draws once, after its commit.
- **Each level synced the merged object twice**: the update writes the object's own values, which marked it changed
  again. Now what an update writes itself is no change (`Scene`).
- **Each sync compared a key of all 5,639 targets**: now those the sync counted as changed (`memberChanges`) alone.
- **Smaller**: the object's level ranges read target after target, not level after level; a level laid out whole writes
  the others' first slots alone and keeps their classes.

A tick alone, as the viewer runs it (the sections above called `commit` apart, which made the second draw a full one:
their 22 and 16 ms are too high), one sample a draw, medians of 45, single runs, ms:

| Pack                | View    | CPU          | Whole        | Draws a tick |
| ------------------- | ------- | ------------ | ------------ | ------------ |
| `yeast_atoms_3x3x3` | whole   | 8.1 to 4.8   | 25.5 to 16.1 | 1.87 to 1    |
|                     | quarter | 11.9 to 8.4  | 36.8 to 27.2 | 1.97 to 1    |
| `yeast_cell_atoms`  | whole   | 10.1 to 4.3  | 20.2 to 11.9 | 1.55 to 1    |
|                     | quarter | 16.9 to 10.7 | 37.9 to 30.8 | 1.97 to 1    |

- **The object's update meets the bound of 5 ms** in the full cell's quarter view: 2.8 ms a frame profiled, before the
  last small cut (5.5, and 1.1 for the second, before).
- **What is left there** (profiled, 12 ms): encoding and submitting the draws, the native calls 5.4 alone, for some 3,100
  records a phase of which about 300 draw something; predicting the records 1; looking for the targets written 1.1, two to
  five cells each of all of them.
- **Tested**: a changed scene drawn once a tick, an update no change to itself (both fail without the changes); a level
  written alone equal to the object made anew, as before. The packs' images not compared again.

## Design (the empty draws left: a param, built)

The records left (about 3,100 a phase in the full cell's quarter view, 300 of them drawing) are surfaces above 128
triangles, each a record whether a copy of it is in view or not.

- **Not by the last cull's counts**: a record left out that starts drawing is a hole, and filling it needs slots of its
  own or a coarser level shown for a frame.
- **By size classes to 2,048 triangles in place of 128**: a class's draw is issued whatever it holds, so nothing is
  predicted and nothing can be missing. The old limit was set by a trial while the renderer still shaded a copy at
  several levels.

Trial, the classes alone changed, a turning quarter view (and the whole one of `isg_mature`), medians, single runs, ms.
_Opaque_: the pass that drew the first phase's surfaces.

| Pack (targets)              | Largest class | CPU  | Whole | Records | Opaque, GPU |
| --------------------------- | ------------- | ---- | ----- | ------- | ----------- |
| `yeast_cell_atoms` (5,639)  | 128           | 10.9 | 29.4  | 6,290   | 2.3         |
|                             | 512           | 6.5  | 27.7  | 1,270   | 2.4         |
|                             | 2,048         | 5.8  | 25.4  | 640     | 2.7         |
|                             | 16,384        | 6.2  | 26.6  | 302     | 2.7         |
| `yeast_atoms_3x3x3` (3,216) | 128           | 8.4  | 27.2  | 4,264   | 1.2         |
|                             | 512           | 5.2  | 24.3  | 1,128   | 1.2         |
|                             | 2,048         | 4.8  | 23.0  | 576     | 1.4         |
|                             | 16,384        | 4.4  | 22.3  | 280     | 1.6         |
| `isg_mature` (100), whole   | 128           | 2.4  | 13.4  | 182     | 3.3         |
|                             | 512           | 2.3  | 15.0  | 96      | 4.9         |
|                             | 2,048         | 2.2  | 16.6  | 94      | 5.4         |

- **Few targets gain nothing and pay for the vertices not shared** (2 ms in `isg_mature`), so the limit follows the
  targets. The quarter view there varies more between runs (7.9 to 10.0) than between limits.
- **Past 2,048** no clear gain.

**Built as a param** (the author: "build it as a param, 128 as default, consider auto as follow up"):
`lodClassTriangles` of the Gaussian and molecular targets (off, 128, 512, 2,048), in each member's levels
(`LodLevelsValue.classTriangles`), the classes themselves one list to 2,048. Another limit lays the object's draws out
again; no surface is made again.

Checked: the draws by class against a draw a surface at each limit, in pixels, every pass, both phases and picked; a
live object's limit changed against one made with it; a list's limit changed to 2,048, off and back, its images the same
and its surfaces kept. In the viewer the 3x3x3 from
within, switched to 2,048, off, 512 and 128: no pixel differs. Not checked so: the other packs.

Measured through the param (a turning quarter view, single runs, medians, ms; the machine slower than at the trial, so
compare within the table):

| Pack                | Limit | CPU  | Whole | Records | GPU, all passes |
| ------------------- | ----- | ---- | ----- | ------- | --------------- |
| `yeast_cell_atoms`  | 128   | 12.4 | 33.6  | 6,290   | 12.0            |
|                     | 512   | 7.2  | 29.5  | 1,270   | 10.6            |
|                     | 2,048 | 7.0  | 31.5  | 640     | 10.4            |
| `yeast_atoms_3x3x3` | 128   | 9.4  | 27.8  | 4,264   | 6.6             |
|                     | 512   | 6.3  | 24.4  | 1,128   | 6.0             |
|                     | 2,048 | 5.1  | 19.0  | 576     | 5.7             |

**`auto` built** (the author: "Build auto"): 512 from 2,000 targets of an object on, else 128, resolved by the culler
(`getIsoClassTriangles`). Then the default (the author: "Make it default").

The trial: the limits alternated on one live object, four rounds, medians, ms, 128 → 512 → 2,048. _Cut_: the models
fewer, every copy kept.

| List (targets)              | View    | CPU             | Whole              | GPU, all passes    |
| --------------------------- | ------- | --------------- | ------------------ | ------------------ |
| `isg_mature` (100)          | whole   | 2.8 → 2.7 → 2.6 | 11.8 → 13.8 → 15.9 | 7.7 → 9.1 → 11.1   |
|                             | quarter | 2.8 → 2.2 → 2.3 | 8.5 → 6.6 → 9.4    | 4.1 → 4.9 → 8.3    |
| 3x3x3 cut (400)             | quarter | 3.9 → 3.2 → 2.8 | 19.3 → 17.5 → 16.6 | 14.8 → 14.0 → 16.3 |
| 3x3x3 cut (800)             | quarter | 4.7 → 3.2 → 2.8 | 16.1 → 14.5 → 14.1 | 12.6 → 12.6 → 12.7 |
| full cell cut (800)         | quarter | 3.6 → 2.8 → 2.7 | 15.0 → 25.8 → 25.7 | 10.6 → 21.7 → 21.9 |
| `MG_1184` (848)             | whole   | 4.0 → 3.0 → 2.8 | 15.8 → 17.0 → 16.8 | 10.6 → 13.9 → 13.8 |
|                             | quarter | 6.2 → 3.7 → 3.0 | 19.0 → 26.5 → 24.3 | 9.5 → 12.0 → 12.6  |
| 3x3x3 cut (1,600)           | quarter | 6.2 → 3.9 → 3.3 | 53.1 → 52.6 → 51.9 | 27.9 → 27.5 → 27.7 |
| `yeast_atoms_3x3x3` (3,216) | whole   | 4.2 → 3.0 → 3.0 | 15.9 → 14.4 → 14.1 | 10.6 → 10.7 → 11.7 |
|                             | quarter | 7.1 → 3.9 → 3.2 | 17.1 → 9.5 → 9.0   | 9.5 → 7.5 → 5.7    |
| `yeast_cell_atoms` (5,639)  | whole   | 4.0 → 3.6 → 3.5 | 14.2 → 14.7 → 14.6 | 10.9 → 11.1 → 10.9 |
|                             | quarter | 8.7 → 3.8 → 3.5 | 19.5 → 14.7 → 14.1 | 10.4 → 10.7 → 10.7 |

- **The CPU gains at every count; the whole frame does only with thousands of targets**, 5 to 8 ms in the quarter views.
  Below, what the vertices not shared cost the GPU goes by the copies in view: nothing to 11 ms.
- **512, not 2,048**: as good within 0.7 ms.
- **The threshold is coarse**: nothing measured between 1,600 (no difference) and 3,216. `MG_1184`'s whole frame is
  noisy: with the same draws, 16.6 at 128 and 25.6 at `auto`.

Checked by `auto` again on the four packs: the draws issued are those of 128 in `isg_mature` and `MG_1184`, those of 512
in the yeast packs, with their CPU time (quarter: 3x3x3 7.4 to 4.1, full cell 8.7 to 3.9).

The param stays, `auto` its default (the author: "Make it default").

Not looked into: the Hi-Z occluder pass takes 3 to 5 ms of GPU time in `isg_mature` and the 3x3x3, 0.3 in the full cell.

### Eight levels looked at again: reviewed

The author: "we should revisit the 8 lod levels after fixing the extra vertex draw bug". Eight is the limit; a surface
target has seven at most (grids of 1 to 32 Å by twos, the octahedron), and the memory goes by those it has.

The grids changed on one live list, the ones now first and last (two values: the noise), low quality at a tolerance of
8, moving, medians, ms. The wholes compare within a block alone.

| Pack, view                 | Grids (Å)   | CPU       | Whole       | GPU       | M triangles |
| -------------------------- | ----------- | --------- | ----------- | --------- | ----------- |
| `yeast_cell_atoms` quarter | 1 to 32     | 8.5 / 7.8 | 26.4 / 24.2 | 6.4 / 6.1 | 12.7        |
|                            | 2 to 32     | 8.0       | 22.6        | 5.9       | 12.7        |
|                            | 2, 4, 8, 16 | 7.9       | 21.5        | 9.0       | 39.0        |
|                            | 2, 8, 32    | 10.8      | 31.3        | 7.9       | 30.1        |
|                            | 2, 4, 8     | 20.0      | 45.7        | 23.9      | 216.8       |
|                            | 2, 8        | 16.3      | 45.2        | 25.6      | 216.9       |
| `yeast_atoms_3x3x3` near   | 1 to 32     | 5.7 / 5.7 | 11.2 / 11.9 | 2.1 / 2.1 | 3.7         |
|                            | 2 to 32     | 5.6       | 10.1        | 2.0       | 3.6         |
|                            | 2, 4, 8, 16 | 5.0       | 13.1        | 2.4       | 6.4         |
|                            | 2, 8, 32    | 7.1       | 16.2        | 2.8       | 10.5        |
|                            | 2, 4, 8     | 10.9      | 18.3        | 4.1       | 24.4        |
| `isg_mature` whole         | 1 to 32     | 2.4 / 2.3 | 3.0 / 2.8   | 0.8 / 0.9 | 2.2         |
|                            | 2 to 32     | 2.4       | 2.9         | 0.9       | 2.2         |
|                            | 2, 4, 8, 16 | 2.5       | 3.3         | 1.4       | 9.0         |
|                            | 2, 8, 32    | 2.3       | 3.0         | 1.0       | 5.6         |
|                            | 2, 4, 8     | 2.2       | 6.7         | 4.9       | 62.0        |

The GPU's buffers of the full cell's whole view: 3,556 MB now, 3,430 without the 1 Å grid.

- **A grid finer than the finest made is a level for nothing**: with the quality low (1.3, so 2 Å) no surface is ever
  made at 1 Å, and each copy has its slot there. Without it every image is the same to the pixel.
- **16 and 32 Å stay**: without them up to 17 (the full cell) and 28 times (`isg_mature`) the triangles.
- **Every other grid is no gain**: more triangles and CPU time in the yeast packs, a visible difference.
- **The limit stays**: qualities of 1 Å need seven.

Built: a list's levels start at the finest grid any of its targets is made at (`getTargetLodFirst`, `lodFirst`): six
with low, five with lower, four with lowest, seven from medium up. With `auto` six for structures (2 Å); **seven for
sites, so for every target of the yeast packs** (5,639 of 5,639 in the full cell): theirs is a quality by their count,
which does make the 1 Å grid. A target thinner than the first grid is made at the coarsest of all that holds it.

Against the code before, at a quarter view: the same to the pixel for `yeast_atoms_3x3x3` (low, lower, lowest, `auto`)
and `isg_mature` (low, the whole too). GPU buffers of `yeast_atoms_3x3x3`: lower 602 to 452 MB, lowest 371 to 368 (one
run each: the arenas' growth is in them). Frame times within the noise.

Found, as before this change (not fixed):

- **A large target could stay its octahedron (fixed)**: the full cell's 1407 at 32 Å had no room in its octahedron's
  arena after the levels were made at a tolerance of 1 and then 8; made in another arena it was held, drawn by nothing
  (one arena an object) and not made again: 2,359 pixels of a quarter view. Such a surface is let go now and made
  again once its arena has the room it took (`StoreSurfaceLevelsHost.room`), put in place once extracted: looked at as
  surfaces are let go or their counts read, and as a view is told. The same sequence: the first image the same as the
  second, the buffers 5,973 MB where they were 6,243; settled, as before to the pixel.
- **Surfaces extracted empty: their copies were not drawn (fixed).** A surface of no triangles counted as made, so
  a level drew it and not the coarser one behind (`getLevels` of `paged-surface-levels.ts`): nothing of the target, at
  that grid's range and at each finer level till its own is made. Against the same frames with empty surfaces
  passed over (the octahedron drawn), a quarter view:

  | Pack                | Quality, tolerance | Targets      | Copies in view | Pixels |
  | ------------------- | ------------------ | ------------ | -------------- | ------ |
  | `yeast_cell_atoms`  | low, 8             | 331 of 5,639 | 10,415         | 49,624 |
  | `yeast_atoms_3x3x3` | low, 8             | 237 of 3,216 | 4,563          | 11,643 |
  | `yeast_atoms_3x3x3` | `auto`, 4          | 237 of 3,216 | 4,248          | 2,545  |

  Up to about 110 pixels across. None in the full cell's whole view. Such a surface is passed over now, on
  the page store too: the next coarser level's drawn, most often the octahedron. Its own finer
  surface would be nearer the shape, at more triangles: not built.
- **Sites' `auto` goes to 1 Å where structures' stops at 2** (`GaussianSurfaceTargetGpuAutoGrid` read after the sites'
  quality is resolved). Kept, by the author: extra quality is usually wanted. So the yeast packs keep seven levels with
  `auto`.

## Design (surfaces in batches; step 1 built)

Item 5 of the plan. A list's finer surfaces are made one after another: each its atoms gathered and uploaded, its
density, its extraction, a submit and a readback awaited before the next (`StoreSurfaceLevels`' `update`).

**Measured**: a jump from the whole view to a quarter of its distance, the time to the last surface made (read every
250 ms, so to about that), native WebGPU, no other work. One run a row but where a range is given.

| pack, quality, tolerance | surfaces | one by one | in batches of 256 (trial) |
| --- | --- | --- | --- |
| `yeast_atoms_3x3x3`, low, 8 | 801 | 1.6–1.9 s | 1.3–1.8 s |
| the same with GPU timing on | 802–811 | 1.7–1.8 s | 0.9–1.1 s |
| `yeast_atoms_3x3x3`, Auto, 4 | 1,534 | 2.5–2.7 s | 2.0–2.3 s |
| `yeast_cell_atoms`, low, 8 | 3,517 | 8.9 s | 5.6 s |
| the same with GPU timing on | 3,438–3,533 | 6.9–8.4 s | 4.6 s |

- **The gain is on the full cell**, about a third; on the small pack from nothing to two fifths, by the run.
- **The GPU is not what waits on the small pack**: its first 400 surfaces take about 30 ms of GPU time. On the cell the
  first 400 take 250–320 ms; the later ones were not timed.
- **Per surface**, one by one against batches (cell): readbacks 1.1–1.6 → 0.1, submits 1.2–1.7 → 0.1, bind groups
  8–11 → 0.7, compute passes 5.4–7.8 → 0.3, buffers made 4.3–5.8 → 1.2.
- **What is left in batches is the CPU's** (cell, a profile of 7.5 s, 1.2 s of it idle): a target's atoms gathered,
  laid out and stacked about 1.7 s, for every surface again; buffers made 0.8 s; garbage collection 0.5 s.
- **A turn has no real bound**: `TurnCost` counts grid cells (`getSurfaceLevelCost`), and a surface at 8 Å costs
  1/512, so the 801 surfaces were made in about 5 turns. The longest time between two frames was 0.6–1.5 s one by one
  and 0.6–1.2 s in batches on the small pack, 4.2 s and 2.4 s on the cell (5.7–7.2 s and 3.9 s with GPU timing on).
  Node's event loop may add to that: a browser was not measured.
- **Smaller turns**: 32 surfaces a turn 1.9 s, 128 a turn 1.7 s, 95% of the frames' gaps within 32–46 ms, the longest
  0.35–0.64 s. These runs ended with fewer surfaces (646–701, not 801): why is not known, so their times do not
  compare.
- **The image**: one by one twice the same pixels; batches against one by one differ in 24,754 pixels (small pack, low),
  23,598 of them by 2 of 255 at most, 60 by more than 32. Not explained; the two densities are kept differently (a
  half-float texture, f32 bricks), not shown to be the cause.

**Steps**

1. **A turn's surfaces one batch, and a turn bounded.** `update` makes its `added` in an open batch
   (`openComputeBatch`), a target's density given as a layout (`prepareGaussianDensityGrid`), so
   `computeBatchedGaussianSurface` stacks and extracts them together: the structure units' path, no new kernel. A turn
   ends at a number of surfaces and of atoms too, not by cells alone. Cases to keep:
   - one failing: the others kept or released, none left without an owner (not a bare `Promise.all`);
   - not live, or a target gone meanwhile: each made one released;
   - no room: each member checked after the batch as now; one made again (`remake`) stays alone;
   - empty surfaces and ones extracted again (short bricks, more than the estimate): as now, per member;
   - coarser before finer: the order of a turn; within a batch all come at once, drawn by `refresh`.
2. **A target's atoms on the GPU once**, all its levels and batches reading them by a start and a count: up to 1.7 s of
   the cell's 5.6 s. The stacked density takes positions moved to a unit's slab, so `gd-mark` and `gd-accumulate` need a
   segment's offset per atom: kernel changes, shared with the units' path. Costs 16 bytes an atom of a target kept, not
   of its copies. Built only if step 1's profile still shows the atoms. Built after the close, another way: see "A
   target's atoms on the GPU".
3. **The octahedra of a list in batches at load**, with step 1's means. Not profiled here: measured first.

**Dropped from item 5**: the level records written on the GPU. With one readback a batch the counts cost little, and
writing the rows does not show in the profiles.

**Checks**: step 1 done when the cell settles in at most 0.7 of its time one by one (three runs each, alternating), the
longest gap between frames is no longer than now and measured in a browser too, the surfaces made are the same set as
one by one, and the pixel differences are explained and looked at at the default level. GPU tests: a batch with an empty
surface, one without room, one whose target goes away, one that fails.

**Cheaper alternative**: the turn's bound alone (a few lines in `levels-on-demand.ts`): shorter gaps, no faster
settling. Contained in step 1.

**Step 1 built**: a turn at most 256 surfaces and 2^19 elements (`TurnSurfaces`, `TurnElements`), one batch. Why these:
on the full cell, headless, turns of 128 and 2^18 took 6.8 s (95% of the frames' gaps within 70 ms), of 256 and 2^19
6.3 s (106 ms at most), of 512 and 2^20 5.8 s (205 ms).

| full cell, low, 8 | before | now |
| --- | --- | --- |
| headless, to the last surface | 8.9–9.1 s | 6.1–6.3 s |
| headless, the longest gap | 4.2 s | 0.8–1.0 s |
| browser, to the last surface | 3.7, 4.2 s | 2.5, 3.3 s |
| browser, the main thread's longest block | 1.1, 1.1 s | 0.07, 0.46 s |

- The browser's frames came of a timer (12 ms), its window not in view: its frame rate is not measured. Headless
  overstates both times. The small pack: headless low 1.1–1.6 s (before 1.3–1.9), Auto 2.0–2.1 s (before 2.5–2.7); in
  the browser the runs spread too much to tell.
- **Fewer surfaces, the same picture**: the small pack one by one with turns of 32 leaves 199 of 3,216 targets without
  finer surfaces that one long turn makes, and no pixel differs: hidden targets, wanted by the first view alone.
- **The pixel differences are the dense texture's half floats**: the bricks' density rounded to half floats for a test,
  27,320 differing pixels became 2,221 (3 by more than 32). The batch's is the finer one; kept.
- **The cell's largest target made once**: 1.7 M elements, its density was computed twice, its estimate capped at 8.4 M
  drawn vertices of its 26.2 M. The cap is the device's now (`getMaxEstimatedTriangles`), the uncapped estimate 31.9 M:
  the cell settles in 5.5–5.8 s (6.4 s capped, the same day), the longest gap 0.5–0.6 s (1.0). Costs a larger first
  reservation, about 190 MB of triangles for it, trimmed once counted; the peak of memory not measured.
- **Fewer vertices an element estimated at coarse grids** (`estimateGaussianSurfaceVertexCount`): real sizes of 9,900
  surfaces against the estimate, by the median 0.9 at 2 Å, 0.5 at 8, 0.3 at 16, 0.2 at 32. Saves little: at 16 Å and up
  nearly all take the smallest range (1,024 triangles) whatever the estimate. The next coarser surface's count would
  tell better for large ones (5.4–5.9 times finer by finer), not taken: not at hand where both are of one batch.
- **Octahedra in batches at load (step 3: built)**: the load profiled (low, tolerance 8, single runs), the
  time until the list's update is done, all of it on the main thread:

  | | 3x3x3 | full cell | submits (3x3x3) |
  | --- | --- | --- | --- |
  | as it is | 10.9–11.2 s | 29.6 s | 3,246 |
  | octahedra 256 a batch | 8.6 s | | 38 |
  | and the box of the points' axes by dot products | 5.3 s | 16.4 s | 38 |
  | as built, the event loop let go on | 5.8 s | 18.0–18.3 s | 191 |

  The octahedra are a brick each of one extraction (`extractIsosurfaces`), the targets' updates of a window started
  together. The axes' box (`PrincipalAxes.calculateBoxAxes`) took 6.0 s of the cell's, three projections and
  normalizations a point; a dot product an axis gives the same. Images: 0–65 pixels differ. Left then on the cell: the
  copies' transforms 5.3 s (3.4 s of it the instance grid, which GPU culling may not need), the colors 1.1 s, the far
  starts 1.9 s. Without yields the
  longest block was 7 s.

  As built (`target-batches.ts`): what is started in 30 ms, 256 targets at most, is a batch; a target's object is made a
  turn's share too (`TargetBatches.turn`), the event loop let go on between two. The longest block: 3x3x3 0.65 s, the
  cell 1.3 s (7.5 s before). What is left over 100 ms on the cell (15 blocks, 6.4 s together): one target of very many
  copies (1.3 s and 0.7 s: transforms, grid, colors), a batch's extraction recorded (0.25–0.5 s, most of it buffers
  made, three a surface), 0.5 s once in the arena's table ranges (`allocateTableRange`, not looked into). The 1.7 s block after the
  update was mostly the harness's own (its profile and image written).

- **GPU surfaces' copies placed by poses (built)**: `isPosesGeometry` left texture meshes out, so each copy of an
  octahedron had a matrix and a place in a grid built on the CPU, though the GPU culls it. By poses as meshes are, the
  grid pending. Single or two runs, the batches as above before:

  | | matrices | poses |
  | --- | --- | --- |
  | cell, the list's update | 15.2–18.3 s | 9.1–9.5 s |
  | its longest block | 1.3 s | 0.45–0.5 s |
  | cell, the first frame (without the profiler's start, 0.26 s) | 0.73 s | 0.36 s |
  | 3x3x3, the list's update | 4.9–5.8 s | 4.7–5.3 s |
  | its longest block | 0.39–0.65 s | 0.37–0.42 s |

  A jump near on the 3x3x3: the same surfaces in the same time, GPU draws 435 against 431 ms, culling 13.2 against
  15.2 ms. The gain is with many copies: on the 3x3x3 within the runs' spread.

  Images: 3,374 pixels differ on the cell, nearly all by 2 of 255 or less, 42 single ones over 32.
  On the 3x3x3 the same 26 over 32 every run, two small shapes: a copy's level is by a hash of its placement in eighths of an Å
  (`levelSpreadAt`); a pose composed as f32 and a matrix round apart by up to 0.0004 Å, so a copy at a boundary hashes
  otherwise (166 of 195,614 by the CPU's composition) and may change level at another distance. Without the spread
  (`LevelSpread` 0) 1 such pixel is left. Neither is more right, no copy is lost: not changed.
- A grid's lone surface in a batch made a stack of its own: tried, no faster, not kept.

The trial is a patch outside the repository, `batch-trial.patch` in the session's scratchpad, its harness
`webgpu-yeast-jump.test.ts` beside it.

## Handed to lanes

None: built in the thread's own session, with the author.

## Decisions

- **Off the store everything is resident; the store is for more than the GPU holds** (the author: "for the
  off-the-store path the assumption is, all data can be gpu resident"): the merged path's CPU instance work is not
  kept for GPU geometry.
- **No member appending in place** (the author: "for gpu geo nothing should be reuploaded"): a growable merged object
  would still write copies on the CPU.
- **Eight levels a cull, not a member's levels over two objects** (the author: "Raise to 8"): a second object holds
  and culls every copy again.

## Measures

- `webgpu-yeast-prof12.test.ts` beside the harness below: the same on `yeast_atoms_3x3x3.mspk` (`YEAST_FILE` another
  pack, `YEAST_GPUCULL=1` GPU culling forced), about a minute a run.
- `webgpu-yeast-prof11.test.ts` (in the session's scratchpad): yeast's
  first settle, then turning whole, zooming to a protein and turning close, each with a CPU profile and the event
  loop's stalls (a 5 ms timer's gaps); `YEAST_STORE=1` the store, `YEAST_PROTEIN=1` the zoom. Run with
  `run-yeast.sh` beside it (raises the test worker's heap for the run, restores `bounds.mjs`). Its pass hooks cost 4–8%
  CPU.

## A target's atoms on the GPU

Built after the close. Within one zoom a target seldom has two surfaces made (the cell: 3,828 of 3,684 targets), so
atoms uploaded once would save little: gathering them on the CPU was the cost. A kernel (`atoms-gather`) decodes the pack's
own 8 bytes an atom into what the density's kernels read, so those and the units' path are unchanged; a list keeps the
packed atoms of its finer surfaces' targets, which a later zoom reads again.

Low, tolerance 8, a jump to a quarter, the old path and the new one in turns, two runs each or more:

| pack                        | before     | now        | longest usual gap (95%) |
| --------------------------- | ---------- | ---------- | ----------------------- |
| `yeast_cell_atoms`          | 4.4, 4.4 s | 2.3, 2.5 s | 69–76 to 32 ms          |
| the same zoom again         | 3.8, 4.1 s | 1.9, 1.9 s | 65–71 to 30 ms          |
| `yeast_atoms_3x3x3`         | 1.1, 1.1 s | 0.5, 0.8 s | 46–52 to 24–29 ms       |

The surfaces made end the same: no target a coarser one than before. The image of `yeast_atoms_3x3x3` differs in 669 of
1,024,000 pixels, 17 by more than 8 of 255 (float rounding; two runs of one path: none). Kept for the cell: about
126 MB. Not built: the molecular and blob surfaces' atoms, sites not quantized.

## Close

**The question's answer**: yes but for the atoms. Off the store a list of GPU surfaces draws with every copy resident
once, its level picked on the GPU, its surfaces made into one arena, the CPU told by readbacks alone, nothing written on
a still frame. A target's atoms were still gathered and uploaded for each surface made then: built since ("A target's
atoms on the GPU").

1. **Lanes**: none.
2. **Tests reached**: the whole suite at `7f68f4bdb`, and with the review's fixes WebGPU's (Dawn, 688 tests), the native
   GL medium lane of graphics (121), the quick lane of graphics, plugin, model and struct, the levels' and paged heavy
   tests (15), the visual cases on the three backends (1,391). Failing, none of them this thread's: the stylesheet tests
   of ui and struct and Seq*'s (nothing built, its fixtures), three of `tiles.test.ts` in a large run (they wait by the
   real clock; their package alone passes), one bloom case once on WebGPU, passing alone.
3. **The options across their range**: Gaussian surfaces by quality (lowest to high, `auto`) and `lodTolerance` (4, 8)
   on `isg_mature`, `MG_1184`, the yeast packs; the size class `auto`, 128 to 2,048 and off. Orthographic views,
   molecular and blob surfaces by tests alone, not measured at size.
4. **Measures**: above, by step. `yeast_cell_atoms`, low, tolerance 8: the list made in 9–9.5 s (29.6 s before
   batches), settled after a jump near in 5.5–5.8 s (8.9), the longest block 0.5 s (7.5), all GPU buffers 2,282 MB of
   the whole view (2,985 before the regions).
5. **A fresh review** of the last part ([its brief](../briefs/review-resident.md)): no copy lost by any path it read.
   Fixed, each with a test but the second and third: a representation destroyed while its list is updated went on and
   kept its surfaces (512 of 512 in the test; lists with templates too); a rejection of the read back of the nearest
   copies unhandled where the device went; a read back applied to regions laid out again since for a level's other
   class. Tests made to prove their names: full batches, octahedra in few passes, limits set back where one fails,
   regions short of room in the second phase alone beside the ghost's, a level of another class in small regions.
6. **Found by the visual cases**: the sphere and point cases with levels refused to draw in WebGL's debug mode: the
   level's uniforms told to every object (`uLodOffset`, `uLodView`) were not in its schema. Older than the thread (the
   surfaces' offsets), without effect outside debug mode. The stride and offset are in the base schema now, the view told
   to merged draws alone, a quick test holds the schemas to it.
7. **Records**: the findings row, the followups, the particle store spec's bullets.
