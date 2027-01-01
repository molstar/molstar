# Plan: slice-29

The loop is [the method's](../../../_method/loop.md) with the graphics instance's rules
([principles](../../principles/README.md): the lighter loop); the items are [checklist.md](checklist.md); a first look
at the figures is in [drafts/trial.md](drafts/trial.md).

Work id `slice-29`. **Volumes drawn at the detail a view shows**: levels of detail for isosurfaces and direct volumes,
and levels of dots that keep the size of what they stand for. Asked by the author: "lod levels for volume isosurfaces
and direct-volumes. dots already have lod levels but could be more volume/area preserving if feasible".

## Where it stands

- **Isosurfaces** have one grid, the data's, at any distance: solid and wireframe, made on the GPU or the CPU. A volume
  that is a particle list's target is a CPU mesh of that grid in every copy.
- **Direct volumes** step by the data's cell at any distance, two steps a cell. Seen small, a ray reads many cells a
  pixel and skips past what lies between pixels. 3D textures here have no coarser levels on either backend.
- **Dots** have levels by `lodPixelSize`, off by default: every 7th, 49th and 343rd dot, larger by the cube root. That
  keeps the sum of the dots' volumes, not what overlapping dots fill together.
- **Structures' surfaces** have what isosurfaces need: levels by their error on screen, made as a view nears, the
  coarsest always drawn (`packages/graphics/_spec/levels-of-detail.md`, sections 1 to 8). Volumes do not use it yet.

**Measured** ([drafts/trial.md](drafts/trial.md)): the ribosome's map at its 353 places takes 27 to 88 ms a frame, its
structure's surface 3 to 9 ms. One volume alone takes about a millisecond, a direct volume seen near 3 to 8.

## The way

1. **Mip levels of a volume, made on the GPU.** The author: "mip levels" to "sample from for isosurface and dvr", "done
   fully on the gpu when possible". From half the size on, made on first use, shared by all that draw the volume. The
   finest level stays the buffer or texture it is today.
   - **Surfaces on WebGPU: a storage buffer a level, of means**, made from the level before by a kernel. Why not a
     texture: the kernels of the marching cubes read the finest from a buffer already, around a crystal's cell too, so a
     coarser level is read by the same code. Full floats: 0.6 bytes a cell of the data, beside the 4 of the finest.
   - **A direct volume: a 3D texture, of the opacity**: the transfer function's, averaged from the finest on (4), half
     floats, filtered, both backends, drawn a pass a layer. Another chain than the surfaces', since it holds another
     value.
   - **One isosurface alone on WebGL2** would be extracted from a 2D atlas drawn from a level: with SURFACES, if at all.
   - **Odd axes**: a mip level's size is half rounded down, so 135 points become 67 and a coarse point weighs three fine
     ones. 4v5a has such an axis at its second level.
   - **On the CPU the last level alone**, a few cells, to stand in (4), and all of them **where the surface is made
     there**: no canvas, `tryUseGpu` off, a floodfill, WebGL1, a volume past the largest texture. The same means, held
     to the GPU's by a test.
2. **Isosurfaces: a surface a level, down to a few cells, each with its own iso value**, the one at which it covers as
   much on screen as the finest. Why its own: at the same iso value nothing is left of the author's maps at the first
   level (99 % lost). Why by area: that is what a view sees far away. By volume the ribosome shrinks, 8 % less covered
   at the first level, 59 % at the fifth; by area it keeps its size and its hollows fill, twice to four times the
   volume. A pick or a mark on a coarser surface goes to the data's cells under it.
   - **The iso value from a count by value**, made on the GPU with each level: of the largest value along each line of
     sight of the three axes; its count from an iso value on is the area covered. The counts alone are read back, once a
     level, never the level. Why: another iso value is then looked up, with nothing counted again as a slider moves.
   - **On the level's own points, along lines between them**, not resampled: that cuts noise's peaks, and its first
     level then covers four times too much.
   - **A volume that fills most lines of sight** (a crystal) tells little there: its area is counted in slabs, halved in
     depth till at most half of the lines are covered. The depth goes with the iso value, so counts are kept by depth.
   - **A crystal's last levels** lose 18 to 28 % at the fourth, by the outer half cell a coarse grid lacks: GRIDS wraps
     them around the cell where the data does.
   - **The counts are over each level's own range**: the tomogram's fifth level has its iso values within 0.04 sigma.
   - **A negative iso value** (a tomogram's, where matter is dark) encloses what is below it: counted from that side.
3. **Volumes of a particle list scale as structures do**: 100,000 copies and more, of isosurfaces and of dots. The
   author: "Should have same scalability as structured targets. So also allow a placeholder." So what a structure's
   surface targets have, from the same code and with the same settings (`lodTolerance` 4, `lodFarPixels` 6,
   `lodNearMemory`):
   - **Levels on down to a few cells**, on WebGPU made on the GPU into the shared vertex arena as a view nears, merged
     and on the page store. Without WebGPU they are ranges of the one CPU mesh. Why the GPU: grids made there would
     have to be read back for a CPU mesh.
   - **A placeholder, in the same geometry**, drawn by the same shader in the same objects. The author: "Placeholders
     should be same geo not something extra so they can use same shader". It is also the last level. So the rule of
     `levels-of-detail.md` §6 holds: one more level of the kind's own geometry, never another kind's objects.
   - **An isosurface's is one octahedron**, along the axes of what the iso value encloses, covering as much: from the
     GPU a surface of the vertex arena as its levels are, from the CPU a range of its mesh. Both are made for structures
     already, from atoms; here from the cells enclosed. It is drawn from the first frame, before any surface is made.
   - **Sized by the area, not the volume** as a structure's is: by volume it covers 64 % less than the ribosome.
   - **Its axes from one pass over the data** an iso value, on the CPU. Why: it is there before the GPU has made
     anything, and needs no level.
   - **Dots end in about 700 large dots** a copy: four levels as every sphere has, the step between them by the volume's
     count of dots (7, as for structures, up to 240,000 dots, the ribosome's). Why not fewer: drawn down to eight, a far
     copy was a cluster of balls, and 100,000 copies of 700 are within the budgets ([trial](drafts/trial.md)). Why not on
     by 7 to as many levels as it takes: a sphere's data and both backends' shaders hold four levels, more of them would
     touch every sphere drawn. The price is a larger change of size at a switch, where a volume has millions of dots.
     Dots drawn as a mesh (no impostors) have none, as a structure's.
   - **Dots have their levels on** as targets, as `spacefill` targets do.
4. **Direct volumes: the ray samples the level** a pixel covers where it is, blended with the next, and steps by its
   cells, the opacity corrected for the longer step. No level by draw, so nothing switches at once. Empty bricks are
   skipped still, those next to a visible one kept for the first two levels (no table a level).
   - **Its last level is the chain's of 16 cells across**, read by the same shader in the same box: a direct volume is a
     box of 12 triangles already, only its rays get short. Not fewer cells: at 8 the ribosome's outline is a blur, 28 %
     too opaque.
   - **Its placeholder is a small grid, not that level**: at most 64³ of its cells, read by the same shader in the same
     box from the first frame, till the texture is filled. Why not the last level: levels are made on the GPU from the
     grid, and there is none yet.
   - **A level holds the averaged opacity**, made again as the transfer function changes, on the GPU: 3 ms (WebGL2) and 5
     (WebGPU) at 256³. Beside it the value, the opacity of what is lit and the slope of the values: lighting needs them
     ([drafts/trial.md](drafts/trial.md)). Why not the mean with the spread, which need no remaking: the ribosome is
     15 % too opaque by it at the third level and 89 % at the fifth.
   - **Drawn at half the resolution**, as by default, the level goes by the picture's pixels, not those marched: a pixel
     marched covers twice as much, but the picture is scaled up again.
   - **A program of its own draws the levels**, picked by the view: near views neither slower nor longer to compile.
5. **Dots: as many a level as today; a volume's own as large as measured, a target's by the cube root as today.** Drawn,
   the cube root is within 5 % at today's three levels of the maps for dots of a cell, but loses 9, 27 and 51 % of the
   tomogram's from the second on, and up to 65 % of smaller ones. Measured by the distance of lines of sight to the
   nearest dot, not by a count of cells, a crystal's no longer grow too large, so it is measured everywhere, not only
   where dots are few. Each level then starts later, as its finer one's dots are larger: more dots at a middle distance
   than today, no more time. Not a target's: 103,823 copies took half as long again on WebGL2 for 7 to 13 % of their
   area, and targets with distances of their own do not merge (`levels-of-detail.md` §7).

## Done when

- An isosurface's coarser level covers the finest's area on screen within 5 %: the ribosome's at every level, a crystal's
  at the first two; the tomogram's what is counted, within 15 %.
- A direct volume seen small differs less from the full one, averaged to the same pixels, than today's does.
- A level of a volume's own dots covers what all dots do within 10 %, at the first four levels, in no more time than
  today. A target's are as they were.
- Where the GPU makes a surface or draws a direct volume, no level but the last is made on the CPU, none read back.
- 100,000 copies of a volume draw within 1.2 times the time of as many of a structure's surface of like size, on the
  page store and off it, and take no more memory a copy.
- Each kind is drawn from its first frame, by its placeholder, in its own geometry and shader.
- Nothing goes missing for a frame as levels change; near views are the pictures of today.
- No scene is slower; many copies and small direct volumes are faster, by budgets set at Gate 1.

## Stages

Items are the orchestrator's, one after the other. Sizes as in the loop. The order is Gate 1's: copies, direct volumes,
then an isosurface alone.

### Stage 0: figures

- **TRIAL** (small): the author's volumes (Gate 0, 6) again, surfaces, spheres and direct volumes as
  drawn; the two ways of direct volumes as pictures.
- **TIMES** (small): benchmark cases for one large map (4v5a), the ribosome's map at its 353 places and at
  100,000 beside as many of its structure's surface, and a direct volume near, whole and far; their times, both
  backends.
- Gate 1: the ways chosen, the budgets; what the figures do not support is cut.

### Stage 1: copies

- **GRIDS** (core): the means of a volume's levels and their counts by value, on the CPU and by kernels on WebGPU; the
  iso values from the counts.
- **FAR** (normal): the last level and placeholder in each kind's own geometry: an isosurface's octahedron, strides of
  dots down to about 700.
- **TARGETS** (core): volumes of particle lists, isosurfaces and dots, their surfaces made on the GPU on WebGPU, merged,
  on the page store and off it; without WebGPU ranges of the one mesh.
- Gate 2: the author looks, many copies.

### Stage 2: direct volumes

- **RAYS** (core): the level and step by distance, the last level as placeholder, the opacity's levels and their
  remaking, bricks a level, all render modes, highlights and picks.

### Stage 3: an isosurface alone, and the dots' size

- **SURFACES** (core): the levels of the solid isosurface, GPU and CPU, with picks, marks and colors; off by default.
- **WIREFRAME** (small): cut. It needs more than a range by object, lines from each coarser grid, for the same picture:
  lines are wider than a level's cells where it starts.
- **DOTS** (small): the levels' measured size, of a volume's own dots.

### Last

The author's look, the times against stage 0's, the gate, FINALIZE.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| Copies at the ribosome's 353 places | `volume-levels/copies-places-*` | 1.2 times the structure's: 3.2 ms, zoom 8.3 (WebGPU); 3.6, 10.2 (WebGL2) | 1 |
| 103,823 copies | `volume-levels/copies-grid-47-*`, not before volumes have levels | WebGPU 1.2 times the structure's: 5, zoom 20 ms; WebGL2 20 ms | 1 |
| One isosurface | `volume-levels/isosurface-*` | no slower | 3 |
| One direct volume | `volume-levels/direct-volume-*`, `render/direct-volume/*` | no slower (met near and whole; a large map far away 0.1 to 0.2 ms more) | 2 |
| All levels of a volume, with their counts | a case of GRIDS, 256³ and 512³ | set in GRIDS, before TARGETS | 1 |
| The opacity's levels remade | `volume-levels/direct-volume-make-*` | one frame at 60 a second, 256³ | 2 |
| Area and opacity by level | GRIDS' and RAYS' tests | as in Done when | 1, 2, 3 |

All by `node scripts/benchmark.mjs --gpu-timing --filter '…'`, against stage 0's times ([trial](drafts/trial.md)).

## Gate 0

The author, on 2 to 6: "Other recommendations are good". 1 is left to Gate 1's pictures.

1. **What a level keeps: volume or area?** Both cannot be exact. **Recommended**: area, for isosurfaces and dots. It was
   volume with a limit on the area lost, which left the author's maps one level; asked "Why only one extra level",
   the limit is gone. TRIAL drew both: by volume the ribosome withers to a stub.
2. **A level for a whole volume, not by brick**: agreed. Near a large tomogram all of it is at its finest, as today;
   bricks at different levels leave seams to close. A work of their own if a use asks.
3. **On by default, at one pixel**: agreed for direct volumes (public: `lodTolerance`, 0 for none). A coarser level is
   drawn only once the finer one's cells are smaller than a pixel. An isosurface alone has the same param, off by
   default since Gate 1. Targets have the structures' default of 4.
4. **Volumes of particle lists are in**: agreed, their surfaces made on the GPU on WebGPU, which is new for them. Since
   then: with a structure target's scalability and a placeholder (item 3 of the way).
5. **Dots may be more in number**: agreed, and no longer needed: a measured size keeps the area with today's number.
   Off by default as now, on for targets.
6. **The volumes to judge by**, all the author's: `1tqn.ccp4` and `4v5a.ccp4` (`.benchmark/`), and from `meso-dev`'s
   ignored example data the tomogram of CryoET Data Portal's 10003 (232 × 232 × 113 points of 27.2 Å, matter dark), the
   ribosome averaged from it (EMD-13412, 256³) and its 353 places in the tomogram: many copies as they are used.
7. **Direct volumes as a kind of target**: not here, the author: "Dvr should not become target here but we should add
   the placeholder last level here". So they get their last level and placeholder (item 4), as the other kinds do.
8. **The go to build**: given for stage 0 ("Good to go"). Each commit is asked for; never a push.

## Gate 1

The author, by the pictures and times: "Copies, then direct volumes; a lone isosurface keeps full detail by default".

1. **What comes first**: copies, then direct volumes, then an isosurface alone. Why: the gain is in copies, 6 to 30 times
   slower than a structure's today. One isosurface alone is neither better nor notably faster by a level; one direct
   volume alone is better in noise (no moiré) and no faster on a large GPU.
2. **An isosurface alone keeps its finest by default** (`lodTolerance` 0 there), against question 3 of Gate 0. Why: its
   level is lighter and smoother than it should be, for no time saved. A weak GPU can set it.
3. **Cut or changed by the figures**: the mean of the squares (item 1), a measured size for all dots (item 5), a direct
   volume's levels below 16 cells (item 4), a surface's level by its volume (item 2).

## Gate 2

**The copies' default tolerance stays 4 pixels** (the author), as the structures': 3 kept the ribosomes' shape better
and was within the budget on this machine (12.9 ms against 8.3 for 103,823 copies zoomed in). Why: conservative, not too
slow on weaker machines, which are not measured.

## Risks

- **Noise has no good coarser surface**: averaged, it becomes larger grains that cover as much. At one pixel little of
  it is seen; TRIAL's pictures show it at four, as targets have it.
- **The iso value is dragged by a slider**: every level's surface drawn is made again. Its iso value is a lookup, the
  finest surface is most of the work, but the time is measured.
- **A larger step between a volume's dots' levels** (item 3 of the way) changes a dot's size on screen by the step's cube
  root at a switch: 1.9 times at 7, 2.8 at 22 (seven million dots). If it shows, a level starts later for it, at the
  cost of more dots.
- **Counts by value on WebGL2** have no kernel. Not needed for copies (their surfaces are made on the CPU there); with
  SURFACES points added up by blending is the way to try.
- **Values far outside the rest** leave most of the counts' range empty, an iso value then found coarsely. GRIDS tests
  such a volume.
- **Half floats** as a 3D texture drawn into are new here, and work on both backends. Without them there are no levels.
- **A program a view switches to as it moves** (`dLevels`), which `slice-28` worked against: compiled in the background,
  the grid itself drawn till it is there, so no frame waits. Why it is worth it: one program for both made near views
  slower or every volume's compile longer ([drafts/trial.md](drafts/trial.md)).

## Out of scope

- Levels by brick within one volume (question 2), and volumes larger than a texture or buffer can hold.
- Levels a file brings of its own (a zarr's): the chain could take them, once such a file is read.
- Direct volumes as targets of particle lists (question 7).
- Segmentations, slices, and the Gaussian density volume of structures.
