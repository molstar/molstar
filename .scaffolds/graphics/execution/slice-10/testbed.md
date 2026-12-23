# TESTBED: first figures

The viewer's "Visual Effect (test)" on the representative packs ([sources](../../sources/README.md#test-data)), colour a
layer. Presets: one layer (spacefill, cartoon, Gaussian surface); Banded (spacefill near, cartoon from 1,500 Å, Gaussian
surface from 5,000 Å, 300 Å overlaps); Overlay (cartoon under a Gaussian surface at 0.3 opacity, every distance).

A frame's time: drawn synchronously and waited on until the GPU's work is done (`onSubmittedWorkDone`), the view
turning half a degree a frame, 30 frames after 20 to settle; medians, ms, one run each, the browser pane not in view
(its own frames throttled, so not by `requestAnimationFrame`). Build: the action's update, ms. Views: whole (the
camera's reset), close (`isg_mature` and `yeast_atoms_3x3x3`: tilted 50°, inside the scene's bounding sphere; the yeast
cell: just outside it).

| Pack | Preset | Off: build | Off: whole | Off: close | On: build | On: whole | On: close |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `isg_mature` | spacefill | 18 | 15.5 | 10.3 | 98 | 4.3 | 14.0 |
| | Gaussian | 65 | 4.0 | 10.0 | 308 | 4.5 | 8.6 |
| | Banded | 60 | 13.9 | 14.1 | 333 | 5.5 | 14.5 |
| | Overlay | 66 | 4.0 | 19.1 | 327 | 5.0 | 9.4 |
| `yeast_atoms_3x3x3` | spacefill | 472 | 6.0 | 30.3 | 501 | 10.7 | 18.0 |
| | cartoon | 454 | 12.5 | 28.4 | 181 | 9.0 | 22.5 |
| | Gaussian | 1,133 | 4.1 | 9.0 | 9,966 | 11.5 | 23.7 |
| | Banded | 1,423 | 4.0 | 49.9 | 10,276 | 13.4 | 88.7 |
| | Overlay | 1,138 | 8.0 | 35.5 | 10,212 | 15.0 | 58.1 |
| yeast cell | spacefill | 478 | 31.1 | 24.1 | 5,187 | 70.7 | 64.0 |
| | Banded | 3,228 | 23.1 | 44.2 | 19,377 | 308.5 | 209.5 |

## What it shows

- **The bands are as set, on and off the store**: whole views draw the far layer alone, close ones the near and middle
  layers with the dithered hand-over between (images to the author). Spacefill hands over by copy, the cartoon by
  fragment: a spacefill copy across a boundary is drawn whole by one side.
- **Off the store a band culls its layer's copies**: Banded costs less than its layers' sum (`yeast_atoms_3x3x3` close:
  49.9 against 67.7) and the whole view as the far layer alone (4.0 against 4.1).
- **A layer past its band still costs, on the store and for surfaces off it**: a layer with its band wholly past the
  scene (min 1,000 km) beside a cartoon, `yeast_atoms_3x3x3` close: a spacefill layer adds about 11 ms on the store and
  none off it; a Gaussian layer about 10 ms on and off. The code agrees: the store's cull takes a member's stages from
  its levels alone (`getStoreStageRows`), and the band reaches only the draws' `uLod` (fragments discarded); the
  resident surfaces' levels take their ranges from their grids (`surface-gpu-levels.ts`), not the object's band. Off
  the store the CPU cull reads `uLodRange` for meshes and spheres. Single runs, noisy (one case 5.5 and 17.5 ms in two
  runs): the direction holds, the figures are rough; a count of culled copies needs a readback not built.
- **Building on the store is slow for surfaces**: 10 s for `yeast_atoms_3x3x3`'s Gaussian layer, 19 s for the yeast
  cell's Banded, against 1.1 and 3.2 off it.
- **Switching the store on resets the camera**: the store reports larger bounds for the same list (an example list's
  radius 746 against 513 Å).

## After CULL

The store's cull drops an item or copy wholly outside its object's range. `yeast_atoms_3x3x3`, medians of three runs:

| Case | Off: whole | Off: close | On: whole | On: close |
| --- | --- | --- | --- | --- |
| Banded | 3.5 | 35.0 | 4.7 (13.4 before) | 50.7 (88.7 before) |
| spacefill, cartoon, Gaussian alone | 7.5, 4.0, 3.5 | 34.9, 34.0, 8.1 | 5.7, 6.1, 4.5 | 19.5, 14.0, 22.6 |
| cartoon with a spacefill layer past its band | — | — | 5.5 | 19.3 (cartoon alone 18.5) |
| cartoon with a Gaussian layer past its band | 4.4 | 37.4 (cartoon alone 35.0) | 5.5 | 22.0 (cartoon alone 18.5) |

Banded on the store now costs less than its layers' sum (50.7 against 56.1). A spacefill layer past its band adds
under 1 ms; a Gaussian one about 2–4 ms on and off the store, within the runs' spread or a cost not of the cull (its
arena's per-frame work), not looked into.


## BUILD

A Gaussian layer's build (the update, ms; GPU readbacks), in the viewer (Chrome, WebGPU) and on Dawn:

| Pack | Off the store | On, before | On, batched | On, the list ordered already |
| --- | --- | --- | --- | --- |
| `yeast_atoms_3x3x3` (3,216 targets) | 600–1,200; 17–25 | 10,650; 3,216 | 700–740; 13–18 | — |
| yeast cell (5,639 targets) | 2,100–3,100; 55 | — | 4,800–6,500; 30 | 880–1,150 |

- **The store made its surface members one by one, each awaiting its readback**: 3,216 readbacks for
  `yeast_atoms_3x3x3`, about 3.3 ms each in Chrome (10.5 s of the 10.65), the main thread idle; Dawn answers faster
  (2.5 s there). Cut: the members made on the GPU are made in batches (`createTargetBatches`, 256 a batch, a readback
  a batch), a yield between batches; members made on the CPU one by one as before.
- **An untiled list's first build on the store orders it by tile and builds its catalog once** (kept per list; a
  pack written with tiles pays none). The ordered copy dropped the pack's targets' measures, so the catalog measured
  all 5,639 targets again (1.6 s); kept now (0.24 s). The ordering's pass over every copy inlined (a cell's Morton code
  once, not a copy's): 3.3 -> 2.0 s on Node, its rest gathering every copy's values in the new order. In the viewer the
  yeast cell's first build 6.5 -> 4.4 s, its longest block 4.8 -> 2.4 s; later builds 0.9–1.0 s.
- **The ordering yields** (`ParticleTiles.orderByTilesAsync`, in the update's task where the list is not ordered
  yet): a yield between its passes and every 2 M copies within one. The yeast cell's first build 4.8 s, its longest
  block 0.44 s (was 2.4); later builds 1.0 s, 0.2 s.

## RESET

- **The store's bounds**: a list's tile set took its tiles' spheres' sphere (a tile its particles' box's), up to half
  again the list's own (the example list 746 against 513 Å off the store). Now the list's own sphere where known (a
  pack's, or computed in a step of the ordering), its targets' reach added: 517 against 513, `isg_mature` 4,527 against
  4,240 (the largest reach of any target, at the coarse levels' scale: a bound of its copies, not their sphere).
- **The camera reset**: an object past the visible bounds before a commit reset a view zoomed off it, however little
  past: cartoon to spacefill of one protein (17.8 -> 19.6 Å) reset it as the store did. Now only past them by over 15%
  of their radius.
- **An empty scene**: the layers helper removed a list's layers and added the new ones, the scene empty until they were
  made (the first build on the store seconds), and an empty scene resets the camera. It updates them in place now.
- In the viewer, zoomed in off the center: `isg_mature`'s cartoon on, off and on the store, its first ordering
  included, and crambin cartoon to spacefill, molecular surface, cartoon, ball & stick: the camera unmoved.

## GATE 1

The action's presets after Stage 1, in the viewer (Chrome, WebGPU): Banded (spacefill to 1,500 Å, cartoon to 5,000,
Gaussian surface past it, 300 Å overlaps) and Overlay (its defaults), each run on and off the store in turn; build the
action's update, ms; frames a full draw waited on (`onSubmittedWorkDone`) turning half a degree a frame, the median of
30 after 20. Whole: the camera's reset; close: inside the scene, 0.6 of its radius from the center, tilted 50° (not
Stage 0's close views: the figures compare on with off, not with the table above).

| Pack | Preset | Off: build | Off: whole | Off: close | On: build | On: whole | On: close |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `isg_mature` | Banded | 610 | 4.0 | 12.6 | 316 | 6.4 | 8.6 |
| | Overlay | 275 | 4.0 | 9.5 | 226 | 5.1 | 10.8 |
| `yeast_atoms_3x3x3` | Banded | 2,298 | 16.5 | 27.4 | 1,059 | 33.4 | 128.3 |
| | Overlay | 1,213 | 47.6 | 42.4 | 879 | 33.3 | 93.6 |

`yeast_atoms_3x3x3` close, a layer alone (the One preset), off and on the store: spacefill 33.4 and 18.9, cartoon 14.0
and 19.3, Gaussian surface 16.4 and 59.5. Banded on the store, 128 twice over, costs more than its layers' sum (98);
off it 28–31.

- **Close on the store is slow for surfaces**: a Gaussian layer alone 3.6 times its cost off the store, and Banded more
  than its layers. Not yet diagnosed (the levels a store's surfaces draw near, or the cull's cost of three objects).
- **Spacefill copies near the view by element** (blue in a red layer): its color by element near the camera
  (`SiteColorParams`), as set, not a layer's color lost.
- The bands as set, on and off the store: the same image, the cartoon where the spacefill leaves gaps.


## PARITY

A Gaussian layer alone close on `yeast_atoms_3x3x3`, turning: the CPU's part alike (7.4 ms off the store, 6.9 on),
the GPU's 3.6 times; the same at a 70×330 canvas (not the pixels), the same copies drawn at each level
(`readDrawnLevels`). The draws: off the store about 1,850 indexed indirect a frame (two passes, about 310 a level and
the classes' few), on it about 142,000 (four passes, 1,800–3,000 a level twice over: a record a member and level,
nearly all empty). Why: off the store small surfaces are drawn by class (`IsoClasses`: a draw a class and level for
every segment of it), the store's culler has no classes, so every member is a draw at every level its sphere (its
copies' box, the whole cell inside it) reaches. A feature off the store the store lacks.

Re-measured with the multisampling off and the canvas ticked by hand (the GATE 1 figures a tick of several samples):
a render on the store two passes, about 17,700 draws each. Classes on the store (`drafts/parity-classes.md`), the same
close view of `yeast_atoms_3x3x3`, turning (ms a frame, draws a frame):

| Gaussian layer                 | ms      | draws  |
| ------------------------------ | ------- | ------ |
| off the store                  | 25      | 6,100  |
| on the store, classes off (0)  | 29–48   | 35,000 |
| on the store, classes (`auto`) | 9.1–11  | 2,130  |

The same image on and off the store, by eye. Banded in the same view: off the store 18–20 ms (about 1,860 draws),
on it 43–48 ms (about 48,000 draws). Its spacefill and cartoon layers have no classes: a record a member and level
still, every member predicted at every level close up (its copies' box the whole cell).

Draw calls of every kind a frame, Banded close as above: off the store 1,900, on it 47,922 (spacefill alone 23,172,
cartoon 23,194, the Gaussian layer 1,802).

Spheres by class on the store (`drafts/parity-items.md`), a fresh page each, the canvas ticked by hand, the
multisampling off, a close view inside the cell of `yeast_atoms_3x3x3` (its center, 0.3 of its radius out):

| on the store                | ms  | draws  |
| --------------------------- | --- | ------ |
| spacefill, no item classes  | 15  | 23,247 |
| spacefill, sphere classes   | 12  | 149    |
| Banded, no item classes     | 53  | 49,578 |
| Banded, sphere classes      | 17  | 3,373  |
| Banded off the store        | 26  | 3,499  |

The same image with and without them, by eye. Seen along the way, not of the classes: spacefill colored by the list
(`colorBy: 'list'`) is one color on the store where off it each target its own; switching an effect from off the store
to on it throws in the viewer's particle representation controls (`get color`), its panel gone, the canvas drawing on.

Tubes by class too, on `yeast_atoms_3x3x3` with polymer traces (its earlier copy had none, so no cartoon drawn), the
same close view, a fresh page each:

| case                     | ms    | draws  |
| ------------------------ | ----- | ------ |
| cartoon, off the store   | 24    | 11,013 |
| cartoon, on the store    | 14    | 575    |
| Banded, off the store    | 36    | 7,114  |
| Banded, on the store     | 23–34 | 3,995  |

Banded on the store once measured 112 ms with the same draws, right after its build: settled, 23 ms after half a minute
more.

### The store's index colors

Spacefill colored by the list (its default, by particle index) was in blocks on the store: an untiled list's copy
ordered by tile colored by its own indices, not the list's. Now by the list's (`ParticleTiles.getTileOrderOf`), the
cell's image as off the store by eye; colors by entity were right (a page's own entities).

### Draw calls split, in Chrome

The stats now count indirect calls and those of replayed render bundles (`GraphicsStats.calls`: `indirect`, `replayed`,
`replayedIndirect`). Installed Chrome by Playwright, throttling off, a fresh page a case, median of 9 frames, multisample
off; close at 0.3 r, whole at 2.2 r. ms, direct / indirect calls a frame:

| Case (close)                | off ms | off direct / indirect | on ms | on direct / indirect |
| --------------------------- | -----: | --------------------: | ----: | -------------------: |
| yeast_atoms_3x3x3 spacefill |    7.9 |           44 / 17,386 |   7.7 |             44 / 112 |
| yeast_atoms_3x3x3 cartoon   |   17.3 |       17,372 / 6,084 |  13.4 |             44 / 538 |
| yeast_atoms_3x3x3 Gaussian  |   19.8 |        7,508 / 3,952 |  10.7 |           42 / 2,106 |
| yeast_atoms_3x3x3 Banded    |   42.0 |          513 / 25,024 |  44.6 |           78 / 4,684 |
| yeast_atoms_3x3x3 Overlay   |   17.0 |       17,364 / 8,068 |  20.5 |           49 / 2,660 |
| isg_mature cartoon          |     23 |             120 / 886 |    39 |             42 / 340 |
| isg_mature Banded           |   23.4 |           84 / 4,408 |  49.3 |           42 / 1,078 |
| isg_mature Overlay          |     24 |           121 / 1,164 |    60 |           77 / 2,000 |

Confirmed by two runs more: the yeast Gaussian layer whole on the store 234–239 ms (off 17), `isg_mature` cartoon close
on the store 39 ms (off 23), Overlay 57–64 (off 24), spacefill whole on the store 17 (close 7.7, off 6). Whole views
otherwise a few hundred calls; cartoon and Overlay off the store whole about 10,800 direct (the CPU cull).

The store's ms above are from before the stage rows' fix (below), which slowed frames ticked by hand too: the Gaussian
layer whole 340 ms of CPU a frame before it, 2 ms after (14 ms a frame, 19 off the store). Images exported whole
(570 x 630, after the first): the Gaussian layer 100–130 ms on the store, 40–150 off it; Overlay 330 on, 780 off.

`isg_mature` close is not of it: after the fix still 41–45 ms ticked by hand on the store (cartoon, Overlay, Banded; 23–24
off it before), 2 ms of it CPU: a frame's latency, more than its interval in the canvas's own loop shows.

### Frame times by the canvas's own loop, in Chrome

A camera change each animation frame for 5 s, median interval; about 17 ms is the display's refresh, so a lower bound.
All 20 cases on and off the store: each at the refresh, but for these (ms):

| Case                            |  off | on, before | on, now |
| ------------------------------- | ---: | ---------: | ------: |
| yeast_atoms_3x3x3 Overlay whole | 17.2 |        525 |    17.3 |
| yeast_atoms_3x3x3 Banded whole  | 17.3 |        489 |    17.4 |
| isg_mature cartoon close        | 19.0 |       22.6 |    22.7 |
| isg_mature Overlay close        | 20.7 |       24.5 |    24.7 |
| isg_mature Banded close         | 17.5 |       21.5 |    21.6 |

The 500 ms: the stage rows written each frame (the view's scale differing in its last digits), a surface's classes read
once a stage, each over all its members. Read once a writing: 21–25 ms; the rows held for such a scale: the refresh.
`isg_mature` close: its cartoon drawn by class (below).

### Item classes by the count of targets, in Chrome

On the store, one layer, close (0.3 r), a frame ticked by hand, median of 11, two runs, by class / each target its own
draws (ms; indirect calls):

| Pack (targets)            | cartoon by class | cartoon own       | spacefill by class | spacefill own     |
| ------------------------- | ---------------: | ----------------: | -----------------: | ----------------: |
| hiv1 (66)                 |  6.1, 6.2 (398)  |  5.6, 10.1 (498)  |     5.1, 5.1 (112) |    4.7, 6.4 (414) |
| isg_mature (100)          | 47.1, 47.4 (340) | 30.7, 21.5 (946)  |   10.5, 10.6 (112) |    9.5, 9.8 (794) |
| MG_1184 (848)             | 10.5, 10.8 (420) | 9.9, 10.5 (6,814) |   13.2, 12.8 (112) | 12.0, 12.5 (6,168) |
| yeast_atoms_3x3x3 (3,216) | 12.2, 15.0 (538) | 15.2, 17.4 (25,790) | 13.5, 11.9 (112) | 16.6, 17.0 (20,862) |

So classes from 500 targets on (`AutoItemClass`). Not explained: why `isg_mature`'s cartoon alone doubles (a class's
items are at most twice a target's own).

`isg_mature` with the threshold, one camera for both paths (1,300 Å from its center), ticked by hand, median of 25, two
pages:

| Effect  | on, by class | on, now    | off        |
| ------- | -----------: | ---------: | ---------: |
| cartoon |     9.1, 9.2 |   7.6-8.6  |  12.1-15.6 |
| Overlay |   56.6, 58.3 |  40.0-41.1 |  23.5-24.0 |
| Banded  |   48.7, 48.6 |  31.9-33.1 |  20.6-21.1 |

Open: Overlay and Banded there still 1.5-1.7 times off the store; not diagnosed (the cartoon alone is not slower).

### The full yeast cell, in Chrome

`yeast_cell_atoms` (5,639 targets, 31.5 M copies), one camera for both paths, close (0.3 r of the cell, inside it) and
whole (2.5 r), ticked by hand, median of 25, one run; ms (CPU ms; indirect draws, replayed ones with them):

| Effect    | close, on         | close, off           | whole, on         | whole, off          |
| --------- | ----------------- | -------------------- | ----------------- | ------------------- |
| spacefill | 7.6 (3.5; 112)    | 20.7 (4.8; 87,768)   | 13.7 (2.4; 112)   | 11.5 (1.3; 0)       |
| cartoon   | 28.2 (10.2; 1,076) | 36.8 (5.3; 158,838) | 21.4 (10.9; 1,076) | 19.5 (2.0; 36,996) |
| gaussian  | 12.1 (8.0; 1,914) | 8.5 (1.3; 1,758)     | 17.6 (7.2; 408)   | 12.5 (1.1; 120)     |
| Banded    | 33.5 (21.4; 2,212) | 54.2 (9.8; 196,764) | 89.5 (19.3; 204)  | 21.3 (2.2; 240)     |
| Overlay   | 43.0 (18.8; 7,596) | 40.5 (5.2; 107,772) | 89.3 (18.4; 2,226) | 41.2 (3.1; 55,674) |

Frames ticked by hand here are not to be trusted: the same case jumps (off the store 19 to 31 ms within one run). By the
canvas's own loop (ms, median; one display frame is 17.5):

| Effect  | close, on | close, off | whole, on    | whole, off |
| ------- | --------: | ---------: | -----------: | ---------: |
| Banded  |      18.0 |       17.6 |         17.6 |       17.6 |
| Overlay |      36.0 |       17.5 | 35.6 to 71.5 |       17.5 |

So Banded is at off the store's; Overlay is not. Of Overlay's whole view on the store:

- Hidden objects are culled still, on and off the store (`gpu-culling.ts` `prepare` leaves out a hidden object only where
  it is the sphere raster's): both layers hidden 12 ms GPU and 7 ms CPU a frame, 0.1 and 0.3 with hidden ones left out (a
  patched build).
- CPU 7-20 ms a frame against 2-4: over half in `getLevelsMember` (`merged-levels.ts`), which goes through every member
  on each call for a page store (never kept).
- GPU: a layer's first cull phase 20-30 ms in some runs, 2.3 in others of the same scene; not explained. Not it: the item
  classes, the classed rows' count, which layer it is, groups outside a layer's band, the card's memory (10.1 of 12.3 GB).
  All 31.5 M copies culled without a pyramid take 4-6 ms.
- Its buffers 7.9 GB, off the store 5.2; the sphere raster's chunks 2 GB of them, off it 0.7.

Both fixed (hidden objects left out of the cull; the levels member found once a sync). Overlay on the store, before and
after, one run each (own loop's median and p90; CPU a frame ticked by hand; ms):

| View           | before         | after          | CPU before | CPU after |
| -------------- | -------------- | -------------- | ---------: | --------: |
| whole          | 52.6, p90 71.5 | 66.7, p90 100  |        8.8 |       4.8 |
| close          | 35.6, p90 72   | 50.0, p90 83.4 |       18.5 |      13.1 |
| whole again    | 71.6, p90 125  | 83.3, p90 100  |       20.4 |      14.5 |
| both hidden    | 18.0, p90 461  | 16.7, p90 16.7 |       17.2 |       0.4 |
| surface hidden | 71.6, p90 100  | 33.4, p90 50   |       21.2 |       9.8 |

Both layers shown it is no faster: the first cull phase's 20-30 ms (above) is most of it, and varies run to run more than
the CPU saved. The page of the build before crashed at the end of its run (not looked into).

The erratic first cull phase, explained: graphics memory. The machine's other programs hold 3-3.5 GB of the card's 12.3;
with Overlay's 7.9 GB of buffers Windows keeps 0.4-1 GB of the page's in system memory, and the passes that read those
are slow until they move back: steady within a page (31-33 ms, eight frames of eight), other passes in another page
(whichever buffers were moved). The clocks were full meanwhile. The same scene and settings, the sphere raster off,
before and after memory was let go: the second object's first phase 7.8 to 2.4 ms, its second 12.1 to 2.8, as the shared
memory fell from 1.15 to 0.65 GB. (The card's used figure alone, "10.1 of 12.3 GB", had ruled it out wrongly.)

Overlay's buffers, on / off the store (MB):

| Buffer                              |        on |  off |
| ----------------------------------- | --------: | ---: |
| cull poses (a store a layer)        | 2 x 1,257 |    - |
| cull tables, positions, slots       |     2,567 | 3,403 |
| culled instance indices             |         - |  627 |
| sphere raster chunks (at the cap)   |     2,048 |    0 |
| all                                 |     8,040 | 4,630 |

The raster's chunks are of the cartoon's sphere targets (16.1 M copies): room for 67 M rows, the most a buffer may hold.
Used, read back: 0.70 M whole, 0.20 M at 1.2 r, 0.05 M close (1% at most, 21 MB). Why at the cap on the
store: a level past the spheres' own (the store's tubes have one more) was laid out with the target's whole count, and
read as its coarsest; and the copies of the store's other objects were counted. In that page the whole view was at
16.7 ms until more was allocated, 50 after.

Both fixed: 681 MB (22.3 M rows; the most needed, a jump out from close, 14.0 M). Overlay on the store, before and
after, own loop's median, two pages each (ms):

| View           | before     | after      |
| -------------- | ---------- | ---------- |
| whole          | 50.0, 66.9 | 16.7, 16.7 |
| close          | 50.0, 50.0 | 33.3, 33.4 |
| whole again    | 50.0, 66.8 | 33.4, 16.7 |
| surface hidden | 16.7, 33.2 | 16.7, 16.7 |
| shown again    | 50.0, 66.8 | 16.7, 16.7 |

Left: close at two display frames (off the store one, earlier); memory still near the card's with the machine's other
programs (10.0-10.6 GB in use, once 0.5 GB of it moved out: the first page's whole again).

Reviewed: a count read back was kept as the room even where the least had grown since (the regions' rooms, copies
added), so instances could be left out for a frame; fixed (`getChunkCapacity`). The kernels' fall to a segment's own
coarsest level now has a GPU test. Room and frames as above after it (681 MB; whole 17.4 ms), close 52.6 in that run.

Then the older defect it uncovered: a region of the store starts with room for a share of its copies, and those past it
were not written that frame (every kind, not the raster alone: a first frame of 4,000 copies covered 3,118 pixels of the
9,073 it did once grown). Now laid out again on the GPU in the same frame and culled once more
(`drafts/region-room.md` A, `paged-cull-relayout`); that first frame covers 9,073. Overlay on the full yeast cell, the
slots a frame needed at most and those it had (millions):

| Jump            | needed | had  | laid out again |
| --------------- | ------ | ---- | -------------- |
| whole to close  | 3.2    | 12.6 | 2 of 5 culls   |
| close to whole  | 28.4   | 46.6 | 2 of 38        |
| whole to 1.2 r  | 9.0    | 16.1 | 8 of 17        |
| inside to whole | 30.0   | 46.6 | 2 of 22        |

The third fell short at first (4.2 had): the first rooms' budget halved and the slots kept free three times as many, the
buffers in all as before (7.0-7.2 GB, 6.9 without any of this). Frames as before: 17.5 ms whole and close, two pages each of
both builds. Close reads two or three display frames for the first seconds after a jump, on either build, one after:
the 33 to 53 ms above were of those seconds.

`isg_mature` close up again, the canvas's own loop settled, the same camera on both paths, two pages each in turn where
not held to the display's rate (ms a frame, the mean of 90; the first second or two of a run left out, the queue filling):

| Effect  | store, free | off it, free | store, at the display | off it, at the display |
| ------- | ----------- | ------------ | --------------------- | ---------------------- |
| Overlay | 13-14       | 16-19        | 17.4                  | 18.7                   |
| Banded  | 11-13       | 12-13        | 17.4                  | 17.4                   |
| Cartoon | 12          | 14-15        | 17.5                  | 17.5                   |

No gap: by finished frames neither (GATE 2, below).

The size classes off the store (`drafts/parity-items.md` A2), its spheres and tubes culled on the GPU; ms a frame not held
to the display's rate, the same camera before and after, one page each (draw calls a frame):

| Pack, effect, view              | before        | after       |
| ------------------------------- | ------------- | ----------- |
| yeast cell, spacefill, close    | 15.2 (43,916) | 5.2 (114)   |
| yeast cell, cartoon, close      | 17.7 (52,981) | 13.2 (687)  |
| yeast cell, Banded, close       | 28.6 (97,089) | 10.2 (939)  |
| yeast cell, all three, whole    | 9 to 16       | the same    |
| `yeast_atoms_3x3x3`, spacefill, close | 6.6 (17,430) | 1.7 (114) |
| `yeast_atoms_3x3x3`, cartoon, close   | 6.7 (11,633) | 4.9 (250) |
| `yeast_atoms_3x3x3`, cartoon, whole   | 14.3 (5,458) | 4.7 (383) |
| `yeast_atoms_3x3x3`, Banded, close    | 5.2 (24,118) | 2.0 (499) |

The yeast cell's cartoon close read 13.3 before in another run: its gain is uncertain. The cell's pictures are the same to the pixel, `yeast_atoms_3x3x3`'s but for under 0.1% of the pixels. The smaller pack's cartoon
is now culled on the GPU by default (`auto` counts a level's classes as draws, not its targets); `MG_1184` (848 targets)
culled on the GPU against the CPU: cartoon close 3.1 against 5.1, spacefill close 1.3 against 20.8.

Off the store is now ahead of the store on `yeast_atoms_3x3x3`: Banded close 2.1 against 9.6, Overlay close 5.4 against
9.0 (cartoon alone 4.6 against 5.1). Banded's is the CPU's: the store's `prepareCull` 7.2 to 7.4 ms a frame for its three
layers of 3,216 targets, 0.6 off it; the GPU's passes under 2 ms. By source line, ms a frame:

| The store's CPU work                                            | ms  | Inherent to the store                                   |
| --------------------------------------------------------------- | --- | ------------------------------------------------------- |
| each target and stage predicted, its stage wanted               | 2.6 | in part: stages are made on demand; the maps are not    |
| the lists' records written every frame, new arrays              | 1.4 | no: off the store only where the prediction changed     |
| the wanted stages' times kept                                   | 1.2 | in part, as the first                                   |
| the made stages past their cooldown asked to be freed           | 1.1 | no: asked every frame also where none can be freed      |
| the members' changes summed (`levelsVersion`)                   | 0.8 | no: one counter would do                                |

Cut (the lists' records written where the prediction changed, no wants kept of a made stage where no object of the store
frees any, none asked to be freed there, the members' changes counted as they come). Measured by finished frames: the
canvas's own loop without the display's rate counts its ticks, of which the full cell's GPU finishes fewer, and falls to
the display's rate by turns (Overlay whole read 13 before and 17.9 after, the finished frames the same). ms a frame, three
in flight, 120 frames (of it the CPU's, a frame alone); the pictures the same:

| Pack, effect, view               | Off the store before the port | Off it now | On it before the cut | On it now  |
| -------------------------------- | ----------------------------- | ---------- | -------------------- | ---------- |
| `yeast_atoms_3x3x3`, Banded, close    | 5.6 (4.4)   | 2.6 (1.2)  | 10.6 (9.5)  | 4.7 (3.0) |
| `yeast_atoms_3x3x3`, Banded, whole    | 1.6 (0.9)   | 1.9 (1.0)  | 10.0 (7.9)  | 3.4 (2.3) |
| `yeast_atoms_3x3x3`, Overlay, close   | 8.3 (6.8)   | 6.4 (1.5)  | 9.1 (7.2)   | 7.6 (2.6) |
| `yeast_atoms_3x3x3`, Overlay, whole   | 22.8 (16.1) | 5.7 (1.2)  | 9.6 (7.4)   | 6.1 (2.5) |
| `yeast_atoms_3x3x3`, cartoon, close   | 7.1 (6.4)   | 5.5 (1.1)  | 6.0 (4.1)   | 5.7 (1.7) |
| `yeast_atoms_3x3x3`, spacefill, close | 5.3 (1.9)   | 2.5 (1.1)  | 3.3 (2.1)   | 1.8 (1.2) |
| yeast cell, Banded, close        | 49.7 (6.3)  | 15.1 (1.8) | not measured | not measured |
| yeast cell, Banded, whole        | 23.9 (1.5)  | 24.6 (1.6) | not measured | not measured |
| yeast cell, spacefill, close     | 13.4 (3.0)  | 6.2 (1.2)  | not measured | not measured |
| yeast cell, cartoon, close       | 21.2 (3.4)  | 20.3 (1.3) | not measured | not measured |
| yeast cell, Overlay, close       | not measured | not measured | 37.3 (12.9) | 35.8 (4.7) |
| yeast cell, Overlay, whole       | not measured | not measured | 28.8 (13.4) | 29.1 (3.7) |

What the store still costs the CPU over off it (0.1 to 1.8 ms) is, read in the code and not profiled again, its stages
predicted by each target and stage for their making on demand: its own method's.

## OVERLAY: on the store as off it

Pictures of `yeast_atoms_3x3x3` from one camera, levels made; the
share of pixels off by more than 8 / 32 of 255:

| Overlay                                              | Close         | Whole         |
| ---------------------------------------------------- | ------------- | ------------- |
| before                                               | 16.8 / 0.49 % | 4.6 / 0.9 %   |
| the band by fragment in the target's own range       | 6.7 / 0.39 %  | 4.4 / 0.9 %   |
| the same, without the two inherent causes (a trial)  | 0.27 / 0.01 % | 0.07 / 0.01 % |

- The defect was off the store: a band taken by fragment (`lodFadeBy` fragment) used the merged object's range of a
  level, all its targets' together, not the target's own: a larger target drawn at its far level too, from the smallest
  one's start. On WebGPU and WebGL, meshes, surfaces and tubes.
- What is left is inherent (`_spec/levels-of-detail.md`): the level spread is hashed from other positions, so other
  copies of one distance change level; the store's nearest point is by a sphere about the particle, larger than the
  target's own, so a copy off its center is a level finer sooner.

Times of finished frames (three in flight, 120 after 20), the full yeast cell, one camera, each case a fresh page, two
runs in turn (off, on, off, on), the CPU's part of a frame alone in brackets:

| Yeast cell, Overlay, ms a frame | Off the store           | On it                   |
| ------------------------------- | ----------------------- | ----------------------- |
| close                           | 36.4, 35.3 (1.8)        | 34.9, 33.7 (5.2)        |
| whole                           | 32.2, 31.3 (1.4)        | 25.6, 26.1 (3.7)        |

### ALIKE: a copy across a hand-over

`isg_mature`, the same copies (a slab of distances about each boundary, `lod` with no overlap) drawn as each kind, the
list's colors, no fog, a canvas 800 px high. Coverage: the share of the image the copies cover; color: their mean.

| Kind                       | 100 Å: cover | color (hue, saturation) | 1,000 Å: cover | color    |
| -------------------------- | ------------ | ----------------------- | -------------- | -------- |
| spacefill                  | 72.9%        | 222, 0.23               | 100%           | 198, .66 |
| spacefill, no site color   | 72.9%        | 199, 0.55               | 100%           | 198, .66 |
| cartoon                    | 17.8%        | 204, 0.39               | 99.6%          | 198, .55 |
| gaussian surface           | 75.8%        | 199, 0.56               | 100%           | 198, .66 |
| molecular surface          | 70.2%        | 199, 0.55               | 100%           | 198, .66 |

- **On and off the store the same** (0.02% of pixels at most), but spacefill at 1,000 Å (28%, its mean the same: its
  level a copy's on the store, a sphere's off it).
- **Color, near hand-over**: spacefill is wholly in element colors there (`SiteColorParams.radius` 4 to 12 px; a carbon
  is 16 px at 100 Å), the cartoon in the list's. Without them the kinds are of one color.
- **Size, near hand-over**: a cartoon covers a quarter of what spacefill does, by its kind.
- **The far hand-over** (cartoon to Gaussian surface): the same color; the cartoon's gaps filled.
- **Found and fixed: copies hidden by ones not drawn, off the store.** A pack's density grid (`OccluderGrid`) primed the
  occlusion for all the list's particles; a representation with a `lod` range draws some alone, and those left out
  still hid what is behind: a cartoon at 850 to 1,150 Å covered 9.7% of the image, 99.7% with the grid off or since the
  fix (its rays march the distances drawn), by instance and by fragment. Banded, Overlay and a cartoon alone, where
  every distance is drawn, were right before.
- **The near hand-over's color**: the action's `siteColorRadius`, 24 to 64 px by default (the representation's own
  default as it was): no element color left at the hand-over on a canvas 800 px high, blending in nearer. In pixels, so
  a canvas twice as high starts them at the hand-over (an atom 32 px there).

## GATE 2

Finished frames, three in flight (`drafts/foldback-notes.md`), the plugin's animation loop stopped, one camera a pack, two
pages a case; ms a frame, both runs (its CPU part). Fade by fragment, tolerance 8.

| Pack, preset | Off: close | On: close | Off: whole | On: whole |
| --- | --- | --- | --- | --- |
| `yeast_atoms_3x3x3` Banded | 2.5, 2.6 (1.3) | 4.0, 3.5 (3.3) | 1.2, 1.2 (1.0) | 3.2, 2.8 (2.5) |
| `yeast_atoms_3x3x3` Overlay | 6.0, 6.0 (1.2) | 5.5, 5.5 (2.9) | 5.4, 5.3 (1.2) | 4.4, 4.4 (2.7) |
| `isg_mature` Banded | 16.5, 16.4 (1.0) | 15.7, 15.7 (1.5) | 1.5, 1.5 (0.6) | 2.1, 2.0 (1.2) |
| `isg_mature` Overlay | 19.5, 19.6 (0.9) | 17.6, 17.6 (1.4) | 10.2, 10.2 (0.7) | 6.6, 6.6 (1.2) |

- **`isg_mature` has no gap close**: first read here as 1.7 times (Banded 33 against 18.7, Overlay 40 against 23), a fault of
  the measuring. The canvas was paused, the plugin's loop (`PluginAnimationLoop`) not: a store's counts read back ask for a
  draw, that loop drew the scene once more, counted into the script's frame. The opaque pass took 14.4-15.4 ms on both.
  In the viewer the loop draws each frame of a moving view anyway; one nudge draws 5-7 frames on and off the store,
  then none (the cartoon alone 3-4 on it, 1 off it).
- What is left is Banded on `yeast_atoms_3x3x3`, 1-2 ms, the store's CPU part (stages wanted on demand).
- ALIKE costs nothing measurable: the builds before and after it in turn, two pages each, with that loop running for both.
- **The finished frames above, before this gate, had the loop running**: the store's read too slow by as much as a second
  draw, off it nearly right. Not measured again; where they say the store is as fast, it holds.
