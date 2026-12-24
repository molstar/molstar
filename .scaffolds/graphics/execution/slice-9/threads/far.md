# Thread FAR: spheres as the far stage of tubes and meshes

**Started from**: the author, on yeast as surfaces: "when a model has only far instances its normal geo should not yet
be created". **Base**: `0e65c13d4`. **Status**: open. **Lane id**: FAR ([its brief](../briefs/far.md)).

## Question

Item 0 first: can a surface target's member draw its sites' spheres far, its surface made only where a copy wants it,
so a cell seen whole makes no surface at all?

## Steps

1. **Yeast reproduced** (the untiled pack, Dawn and the viewer, WebGPU defaults): Gaussian surfaces on the GPU settle in
   45 s, 4 GB above spacefill's 3.7; blob surfaces (no GPU path) are made on the CPU at load, every target's mesh with
   all its coarser levels (`setTargetSurfaceLevels`), and never finish. Kept: the cause is the member made whole at
   load (`paged.ts` `getMember`: a texture-mesh member its coarsest surface, a mesh member every level).
2. **Survey**: the cull already draws a member's stages by several objects (`getStageObject`: the first whose level `j`
   counts something; a stage's range that object's level `j`); stage make and let-go hooks exist
   (`setPagedStageHooks`) but nothing in the representation sets them; a member is in one object (`memberObject`) plus
   extras of other arenas of its own kind alone. No member is in a spheres object and a mesh object yet.
3. **Spheres in a second object tried, dropped**: a store member of a surface target made its sites' spheres at load.
   Yeast never reached it: a whole list with any surface target is drawn by its targets' visuals, not the store
   (`isPagedDrawable`), and a list not in tile order has no pages. The author: surfaces make their own far level
   instead, so the hand-off is a level boundary of the one mesh.
4. **Octahedra of blocks of points tried, dropped**: an octahedron a block of atoms, at the next grid's error: a
   protein a few dozen octahedra. The author: the far level is for an instance a few dozen pixels across, so one
   octahedron a target.
5. **One octahedron a target, its own start** (`surface-levels.ts`): a CPU surface's coarsest level one octahedron
   along its points' principal axes (out by their mean radius), of the finest surface's volume where closed, from
   where the target's bounds cover `FarOctahedronPixels` (6; a target's `lodFarPixels`) on; a grid level starting past that has no surface and
   no range (a lipid's none, not made). The levels marked `own` (`LodLevelsValue.own`): merged, a member's starts its
   segment's (a new texel 7, where the quads' own starts moved from texel 6, which a mesh's level offsets hold), the
   object culled by all members' ranges together (`getCullLevels`), its key the level count alone. In the store a
   member's stage rows are its own anyway.

6. **A target's surface made when a copy is near, off the store** (`representation.ts`): a flat list's targets with
   surfaces made on the CPU drawn as their far octahedron first (`TargetFarOnly`, one merged object of every target,
   its starts its own: `getTargetFarStart` of its points), standing in before its far level. A merged object's cull
   tells each member by its own levels (`MergedWants.memberLevels`); a copy within twice the far start has its
   target's surface made, in batches, as an object of its own (its levels without the octahedron), the stand-in then
   off in place: the far object is never laid out again for a target. Kept once made (no letting go yet). Yeast as blob
   targets (untiled, loaded whole, Dawn): built in 10 s, not 54 s; settled 16 s, not 22 s; 3.6 GB, not 6.3 GB; the
   surfaces made as the view nears (0.12 of the cell's radius: 5.5 M copies of made targets).

7. **The far start an advanced param** (`lodFarPixels`, default 6): at 16 the octahedron took over while a target
   still looked 40–50 pixels across (a radius, and an octahedron's tips past the body), its facets plain; at 6 it shows
   at HIV's far rim alone (by eye, the level tint).

8. **Near surfaces let go over a memory** (`lodNearMemory`, 256 MiB): the ones no view drew near for a while, the
   longest ago first, their octahedra back in place; a still view told again then. Shown by a Dawn test; on yeast not:
   at 6 px every target with a near copy draws its surface for all its copies (814 k at half the radius), and the JS
   heap runs out at a quarter, letting go or not.

9. **Near surfaces of the near copies alone**: the copies counted were a target's placements, not distinct targets
   (yeast: 5,639 targets, 31 M copies). A near surface holds its copies within a region of the view, by bucket of the
   distance it is made from (a power of 2: a large target's region not every small one's), the region code of the GPU
   levels (`near-copies.ts`). Every earlier yeast figure was of the headless default, orthographic: every copy the same
   size on screen, the region the whole list; perspective from here.

10. **What filled the heap, profiled** (sampled at each batch made): the near object merged whole every batch (a
    third of the live heap; now chunks of 64 targets, one made merging its chunk alone), and each target's copy grid
    keeping its query result as plain arrays as large as it ever found (350 MB of 890; now one shared result, emptied
    past 64 k). A target is made from the finest level a copy wants on, not its finest: at half the radius 220 of
    4,511 at their finest, 3,508 at the coarsest grid (indices 5.8 M → 3.7 M, settled in 42 s, not 85 s).

11. **Letting go during a draw**: the cull tells its wants while drawing; letting go over the memory merged again
    there and began a compute pass inside the render pass ("draw outside of a render pass"). Now after the frame.
    Yeast (blob, perspective, Dawn): in to an eighth of the radius and back out, JS heap at most 0.82 GB, RSS 5.6 GB,
    30–42 s a view to settle. Back out, the near objects keep 17 M copies: the memory counts surfaces, not copies, and a
    region does not shrink.

12. **Zooming out lets go**: the memory counts a target's near copies with its surface (80 B a copy); a bucket's
    region is made again where it is past twice the view's; a target with no copy in its region is let go, not kept
    by its nearest one. A wanted target is seen at the tell whether made or not: else one made after it was let go as
    never seen and made again, 290 a cycle, 23 s a step at a quarter of the radius. Back out to the whole cell: 836 k
    near copies, 2.5 M indices (was 17 M, 16.8 M), JS heap 0.52 GB; RSS stays 5 GB.

## Handed to lanes

## Decisions

- **Surfaces make their own far level** (the author: "Could surfaces produces their own far octahedron so there's is no
  special handoff"): octahedra as a surface's coarsest level, not spheres in a second object. Why: the hand-off is a
  level boundary of one mesh (ranges and bands as any level's), no kind change, WebGL and off the store alike.
- **One octahedron a target, from its size on screen** (the author: "far level is intended when an instance bounding
  sphere is just a few (dozens) pixels"): its start the target's own, not a grid's error shared by every target.

## Measures

The yeast cell (untiled pack, flat list) in the viewer, installed Chrome (159, RTX 4070 Ti, 1280×800), low quality, LOD
tolerance 8, solid interior off. Scale: the camera's distance, 1 the whole cell. Settled: the last submission before two
quiet seconds; blocked: the long tasks' sum, the longest one in brackets.

| Scale | Gaussian (GPU): settled, blocked | turning | Blob (CPU): settled, blocked | turning  |
| ----- | -------------------------------- | ------- | ---------------------------- | -------- |
| 1     | 1.0 s, 1.2 s (0.5)               | 56 fps  | 1.0 s, 2.3 s (1.6)           | 50 fps   |
| 0.5   | 1.2 s, none                      | 58 fps  | 8.1 s, 7.9 s (7.4)           | 6 fps    |
| 0.25  | 0.7 s, none                      | 58 fps  | 4.3 s, 5.3 s (2.9)           | 5 fps    |
| 0.08  | 0.5 s, none                      | 58 fps  | 2.0 s, 3.2 s (1.3)           | 5 fps    |

Made in 2.5 s and 1.9 s. Buffers 2.5–3.1 GB and 2.3–3.9 GB; the JS heap 1.4–1.9 GB and 1.6–4.2 GB. The display caps the
frames at 60.

Blob turning at 0.5, of about 130 ms of script a frame: 69 the wants told by a search of every copy on the CPU
(`tellWants`, `getNearestInstance`; the Gaussian's are read back from the cull, `MergedWants.drawn`), 50 the near
surfaces committed (`commitLevels`: their objects merged and their renderables made again as the region moves). Settling
there: 2.9 s making near surfaces (`makeNear`, two thirds fitting blobs: `groupAtomsByClustering`), 2.9 s in
`createOrUpdate`, 2.3 s the cull. So what is slow is the path of surfaces made on the CPU, not the far octahedra; surfaces
made on the GPU do not take it.

The same cell as cartoon (its pack made again with `--traces`: the old ones have none, so a cartoon of them draws
nothing), measured the same way, one
run; as spheres 55 to 56 frames/s at every scale:

| Scale | Cartoon: settled | turning        | longest gap  |
| ----- | ---------------- | -------------- | ------------ |
| 1     | 11.2 s           | 2 and 8 fps    | 1.0 and 0.2 s |
| 0.5   | 2.0 and 7.4 s    | 11 fps         | 127 ms       |
| 0.25  | 0.5 s            | 28 fps         | 55 ms        |
| 0.08  | 0.5 s            | 45 fps         | 37 ms        |

Buffers 3.4 GB, the JS heap 3.1 to 3.5 GB. The main thread is not blocked while turning: the GPU's time, not shown by
pass. `yeast_atoms_3x3x3`: 55 to 56 frames/s throughout. Tubes have a far level (`TubeFarItems`, a strip over
every fourth point), but it grows with the chain, and the points between are run and dropped: 4 vertices and 2
triangles a point, against an octahedron's 6 and 8 a copy. So an octahedron is worth trying for copies a few pixels
across. From reading: which level or pass takes the time is not measured.

### A cartoon's octahedron (asked for by the user; built)

First the cost, its gate met: the cell turned with every strip copy's draw cut to 24 indices (an octahedron's), against
as it is (one run each, Chrome, low quality, tolerance 8):

| Scale | As it is    | Cut          |
| ----- | ----------- | ------------ |
| 1     | 1 and 6 fps | 27 and 29 fps |
| 0.5   | 9 fps       | 32 fps       |
| 0.25  | 28 fps      | 60 fps       |
| 0.08  | 45 fps      | 60 fps       |

The most it can gain: cut at every distance of the strips, the octahedron only from its own start. What is left at 29 is
not looked at (the targets drawn as spheres are in it).

Then, drawn by the tubes' shader in the tubes' object:

- **Its data one control point more, the first of a target's tube** (3 texels, as any): the center, one half axis, the
  other two's lengths and their turn about it; hidden in the grids and strips (`TubeHidden`). First: a draw of one item
  starts at the geometry's own first vertex.
- **A pattern after the strips** of 8 triangles over 6 vertex ids of its own, and of one item a geometry whatever its
  points: the records' counts are by the points now (`writeRecord` in both merged cullers, the draws off them).
- **Its start the target's own** (`LodLevelsValue.own`), where its bounds cover `lodFarPixels`, as a surface's. Targets
  only: a structure's cartoon is one copy or few.
- **The levels one more than the four listed** (`getItemListLevels`; the cull holds 8), the strips kept between.
- **Its size**: of the area the strips cover where it starts, a pixel's at least (without it the cell's rim thinned out).

The same turn, one run each (a typecheck running beside the last column's first run):

| Scale | Strips      | Octahedra from 3 pixels | From 6 pixels (the surfaces' default) |
| ----- | ----------- | ----------------------- | ------------------------------------- |
| 1     | 1 and 6 fps | 33 and 34 fps           | 59 and 60 fps                         |
| 0.5   | 9 fps       | 14 fps                  | 35 fps                                |
| 0.25  | 28 fps      | 30 fps                  | 55 fps                                |
| 0.08  | 45 fps      | 45 fps                  | 60 fps                                |

Settled in 1.0 s at most, 3.4 before; buffers 3.53 GB, 3.44 before. At half distance the octahedra from 6 pixels read as
small blobs where the strips were an even texture, from 3 nearly as the strips. The author: "From 6".

## Close

**The question's answer**: yes. Surfaces and cartoons of targets both end in one octahedron a copy, from 6 pixels on,
by the same option (`lodFarPixels`, 1 to 64; hidden with the tolerance at 0).

1. **Tests reached**: quick (graphics, plugin), medium, WebGPU. Not run: heavy, native GL, visual.
2. **Measures**: above, one run a case.
3. **A fresh review** of the cartoon's octahedron ([its brief](../briefs/review-octahedron.md)): no copy with a trace
   lost in the visible passes. Fixed, each with a test failing without it: clip ghosts of near copies, culled on the
   GPU, not drawn (off the store) or as octahedra (on it); a level starting past the octahedron's drawn over its fade;
   the octahedron's point counted among the trace's for the finest grid.
4. **Records**: the findings row, the levels' spec, the changelog.
5. **Clip ghosts by distance, after the close**: near copies of surface targets were octahedra too, as the GPU's cull drew
   the ghost at one level. Now two regions (`getGhostLevels`): near and far off as culled on the CPU, on the store and
   off it, no copy missing about the boundary (`webgpu-surface-ghosts.test.ts`).
