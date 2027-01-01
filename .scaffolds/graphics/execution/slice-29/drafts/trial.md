# Trial: what a coarser level keeps, and what it saves

TRIAL and TIMES of the [plan](../plan.md), on the author's volumes, drawn by the renderer. The pictures were made by a
temporary benchmark file, not kept; the timed cases stay in `tests/src/benchmark/volume-levels.ts`.

- **ribosome**: EMD-13412, 256³ points, its authors' iso value (0.7, 4.45 sigma). Covers 20 % of its box.
- **1tqn**, **4v5a**: crystals, 80 × 100 × 144 and 128 × 270 × 384 points, at 2 sigma. Cover 85 % of their boxes.
- **tomogram**: CryoET Data Portal's 10003, `TS_01`, 232 × 232 × 113 points, dark matter, at 2 sigma. Mostly noise.

Level 1 has half the points an axis, level 2 a quarter, and so on. Unless said, a level's cell is four pixels wide, the
default of copies, and figures are against the finest at the same size, of 32 samples a pixel.

## Isosurfaces: the area covered, by how a level's iso value is chosen

| Volume | By | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| ribosome | area | 0 % | −2 % | −2 % | −3 % | −5 % |
| | volume | −8 % | −19 % | −32 % | −52 % | −59 % |
| 1tqn | area | +2 % | −1 % | −8 % | −28 % | −76 % |
| | volume | +1 % | −6 % | −13 % | −42 % | −72 % |
| 4v5a | area | −1 % | −3 % | −8 % | −18 % | −37 % |
| | volume | −2 % | −6 % | −10 % | −29 % | −48 % |
| tomogram | area | +12 % | +14 % | −12 % | −30 % | −91 % |
| | volume | −53 % | −77 % | −92 % | −98 % | −100 % |

- By area the ribosome keeps its outline down to 8³ cells; by volume it withers to a stub, its protrusion gone first.
- **A crystal's last levels lose area** at the box's faces, where a coarse grid has no surface in its outer half cell.
- **The tomogram's finest, drawn small, covers too much**: 14 % of the box at two pixels a cell, as counted, 35 % at
  an eighth of a pixel; its levels 1 to 4 cover 14 to 16 %. The cause is not looked into. Its last levels are a few grains.
- **The octahedron sized by area**: ribosome −6 %, crystals +14 to +25 %, tomogram +21 and −23 %. By volume:
  −64 %, −80 to −85 %, −96 to −98 %.

**How to count the area**, each found by a wrong picture:

- On the level's own points, along lines between them. Resampled to the data's grid, noise loses its peaks: the first
  level then covered nearly four times as much as meant.
- In slabs, halved in depth till at most half of the lines are covered. Counted over the whole box, a crystal's last
  levels never reach the finest's 85 % and get no iso value at all.
- Lines past the level's outer points count as free.

## Direct volumes: the opacity, by what a level holds

"Spread": the mean and the mean of the squares, the transfer function blurred by the spread. "Opacity": the transfer
function's opacity itself averaged. Opacity against the finest / mean difference of a pixel in 255ths.

| Volume | Function | Way | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|---|
| ribosome | default ramp | spread | +1 % / 2 | +5 % / 5 | +15 % / 13 | +39 % / 25 | +89 % / 38 |
| | | opacity | 0 % / 2 | +1 % / 2 | +3 % / 5 | +10 % / 9 | +28 % / 15 |
| | narrow peak | spread | +9 % / 5 | +14 % / 6 | +16 % / 7 | +15 % / 6 | +9 % / 5 |
| | | opacity | −2 % / 4 | −1 % / 3 | 0 % / 3 | +1 % / 3 | 0 % / 5 |
| 1tqn | default ramp | spread | −3 % / 4 | 0 % / 3 | −1 % / 6 | 0 % / 6 | −9 % / 7 |
| | | opacity | −2 % / 3 | 0 % / 3 | −3 % / 6 | −4 % / 6 | −15 % / 9 |
| | narrow peak | spread | −25 % / 6 | −24 % / 5 | −31 % / 6 | −35 % / 6 | −39 % / 6 |
| | | opacity | −4 % / 4 | 0 % / 3 | −1 % / 3 | −2 % / 3 | −18 % / 3 |
| 4v5a | default ramp | both | 0 % / 0 | 0 % / 0 | −1 % / 2 | −2 % / 3 | −3 % / 4 |
| | narrow peak | spread | −14 % / 8 | −12 % / 7 | −15 % / 8 | −18 % / 8 | −23 % / 9 |
| | | opacity | −4 % / 5 | +1 % / 5 | +1 % / 5 | +2 % / 4 | −2 % / 5 |
| tomogram | default ramp | both | ±1 % / 3 | +5 % / 4 | +3 % / 3 | −5 % / 4 | −10 % / 6 |

- The mean alone draws nothing of the tomogram (−95 to −100 %), nor of a narrow peak from the third level on.
- The spread fails where a cell holds a little matter in much nothing: no bell curve, which its table takes it for.
- The tomogram's narrow peak draws next to nothing at any level (2 of 255): no figure.
- The outline of the ribosome grows blurred at 8³ cells (+28 %): 16³ is the last that keeps it.

## Dots: as many as today (every 7th, 49th, …), larger by the cube root or by a measured size

Of a cell's radius; the area covered.

| Volume | Size | 7 | 49 | 343 | 2401 | 16807 |
|---|---|---|---|---|---|---|
| ribosome | cube root | 0 % | −1 % | −1 % | +2 % | −4 % |
| | measured | −1 % | −1 % | 0 % | +2 % | −7 % |
| 1tqn | cube root | +3 % | +5 % | +5 % | −4 % | −9 % |
| | measured | +2 % | +4 % | +9 % | +13 % | +12 % |
| 4v5a | cube root | +2 % | +3 % | +4 % | +7 % | 0 % |
| | measured | +1 % | +3 % | +7 % | +17 % | +27 % |
| tomogram | cube root | −1 % | −9 % | −27 % | −51 % | −69 % |
| | measured | +1 % | +3 % | +4 % | −5 % | −22 % |

- **Today's size is right for real maps**, within 5 % at today's three levels. It loses where dots are few and apart.
- Measured, those are right too, but a crystal's grow too large, counted in slabs or over the whole box.
- Strides on to 16807 look right: the ribosome is then 15 dots.

## One volume alone, in motion

One frame of one sample a pixel, a level's cell one pixel wide; the difference from the finest of 32 samples, in 255ths.

| Volume | Isosurface, today / level 1 to 3 | Direct volume, today / level 1 to 3 |
|---|---|---|
| ribosome | 14, 18, 19 / 18, 19, 20 | 1, 2, 3 / 1, 2, 3 |
| 1tqn | 20, 26, 30 / 25, 37, 43 | 3, 7, 3 / 2, 6, 1 |
| 4v5a | 15, 18, 23 / 19, 23, 30 | 3, 3, 3 / 3, 3, 3 |
| tomogram | 36, 36, 31 / 36, 34, 31 | 9, 7, 11 / 5, 4, 4 |

- **An isosurface alone is no better by a level**, a little lighter and smoother than it should be.
- **A direct volume alone is better in noise**: today's tomogram shows a moiré of its grid, a level's does not.

## Times

Milliseconds a frame, median of three runs, a large desktop GPU. "Zoom": three times as near.

| Case | WebGPU | WebGL2 |
|---|---|---|
| 4v5a's isosurface alone: near, whole, far | 1.1, 0.7, 0.6 | 1.7, 1.2, 1.0 |
| 4v5a as a direct volume: near, whole, far | 7.8, 2.7, 1.1 | 7.3, 2.5, 0.9 |
| the ribosome as a direct volume: near, whole, far | 3.1, 1.0, 0.8 | 3.0, 0.9, 0.6 |
| the ribosome's isosurface at its 353 places / zoom | 26.6 / 46.2 | 88.4 / 53.0 |
| the same of its structure's surface | 2.7 / 6.9 | 3.0 / 8.5 |
| 103,823 copies of the structure's surface / zoom | 4.1 / 16.7 | 86.4 / 466.7 |
| as many of the map's level 4 alone (660 triangles) / zoom | 5.1 / 11.1 | 7.1 / 20.5 |
| as many of the map's level 5 alone (156 triangles) / zoom | 7.3 / 7.6 | 7.4 / 10.2 |

- **Copies are where the time is**: 7 to 10 times a structure's on WebGPU, 6 to 30 times on WebGL2. 103,823 copies of
  the map as it is were not run: over a hundred billion triangles a frame, which can hang the GPU.
- **Alone, a far isosurface has little to save** here: 0.3 ms of its 0.6 are the surface. A direct volume costs near,
  where its finest is needed anyway: 6 of 7.8 ms, 0.3 far. A weak GPU is not measured.
- The 100,000 copies' WebGPU times vary by a third between runs.
- A structure's surface on WebGL2 is no measure for 100,000 copies: its own levels are too fine for as many there.
- CPU memory of the map as a target: 26.5 MB of mesh, 1.07 million triangles.
- Not measured: making the levels, and averaging the opacity again as the transfer function changes.

## Stage 1's times: copies with levels

At the GPU's full clock (runs of 100 and 30 frames), the structure's cases beside them, ms a frame. "Budget" is Gate 1's,
from the structure's times then: a lower clock, its caps drawn of every copy.

| Copies | WebGPU: whole / zoom | WebGL2: whole / zoom |
|---|---|---|
| 353, the map, 4 pixels | 0.7 / 1.3 | 0.4 / 1.0 |
| 353, 3 pixels | 0.8 / 1.7 | 0.4 / 1.4 |
| 353, 2 pixels | 0.8 / 3.6 | 0.4 / 3.0 |
| 353, the structure | 0.7 / 1.4 | 0.7 / 2.5 |
| budget | 3.2 / 8.3 | 3.6 / 10.2 |
| 103,823, the map, 4 pixels | 1.7 / 8.3 | 12.6 / 9.8 |
| 103,823, 3 pixels | 1.7 / 12.9 | 12.8 / 15.1 |
| 103,823, 2 pixels | 2.0 / 29.6 | 17.8 / 31.3 |
| 103,823, the structure | 3.8 / 8.7 | 86.2 / 466.4 (not again) |
| budget | 5 / 20 | 20 / – |

- **At 4 pixels copies take no longer than a structure's, at 3 within the budget** (1.5 times the structure's zoomed
  in), at 2 not. At 1 pixel 103,823 copies took 374 ms on WebGPU before the caps' fix, 119 on WebGL2.
- **WebGPU drew the same copies in more than twice WebGL2's time** close up. The cause: a solid interior's caps, their
  passes drawing every copy in view where the near plane cut one (on the GPU cull; WebGL2's CPU cull listed the cut ones
  alone). Now the cut copies alone, on the page store and off it. 2 pixels, zoomed in, ms a frame:

  | | every copy | the cut ones | no caps |
  |---|---|---|---|
  | 103,823, WebGPU | 87.3 | 32.7 | 26.7 |
  | 103,823, page store | 89.8 | 29.8 | 24.8 |
  | 103,823, WebGL2 | – | 38.0 | 36.1 |
  | 353, WebGPU | 7.8 | 3.5 | 3.3 |
  | 353, WebGL2 | – | 2.9 | 2.8 |
  | 103,823 of the structure, WebGPU | 21.9 | 10.0 | 7.0 |

- **The cut copies are now told apart by the GPU's cull off the page store too**, in regions of their own beside each
  level's, not looked for on the CPU: that took 93 ms for a million copies each time they moved, so more than that drew
  every copy's caps still, and slice-11 had taken the same search off the CPU once (a block of 2.9 s in a full yeast
  cell). 2 pixels, zoomed in, ms a frame on WebGPU:

  | | every copy | the cut ones | no caps |
  |---|---|---|---|
  | 103,823 | 61.0 | 22.9 | 19.3 |
  | 2,097,152 | 52.5 | 19.6 | 16.2 |

  (runs of 10 frames, medians: to compare within a row, not with the table above.)

  Structures' surfaces in the yeast cell, close up, what caps add: `yeast_atoms_3x3x3` 0.8 ms off the store and 1.0 on
  it, the full cell 0.7 and 0.8 (slice-11 had 4.1 off the store, its caps of every copy drawn). On and off the
  store the full cell's pictures are the same, the pack's differ in 2.8% of the pixels, with caps as without: not by
  them.
- **What is left between WebGPU and WebGL2 at 353 copies** (3.5 and 2.9 ms) is no one thing: 0.27 the occlusion (its
  levels made twice a frame, 0.08 each, and the passes split by them; as much for any number of copies, nothing hidden
  here, while of 103,823 copies it saves 6 of 29 ms), 0.05 the culling passes, 0.22 for the caps where WebGL2 takes
  0.08, about 0.1 in the surfaces themselves. With occlusion and GPU culling off WebGPU takes 3.1. Structures' surfaces
  have the same share and are faster than on WebGL2 (1.4 against 2.5) by their levels.
- **Light frames are timed at a lower clock**: ten frames of 353 copies left the GPU at a third of its clock in one run
  and not in the next (its antialiasing pass 0.16 or 1.2 ms), so stage 0's times
  of 353 copies are up to three times too long, by chance. Runs of 100 frames hold the full clock.
- **At 4 pixels copies look smoother than a structure's**, whose surfaces stop at grids of 8 Å; a volume's go on to 27.
- Dots of the ribosome, 103,823 copies, by the step between their levels: 7: 5.0 / 16.1 ms on WebGPU, 16.8 / 42.3 on
  WebGL2; 16: 7.5 / 12.7, 8.3 / 31.2; 32: 7.5 / 10.7, 1.8 / 25.5. At 353 copies no difference measured.
- **Making the levels with their counts on the GPU**: 256³ values 9 ms after 21 ms of upload, 512³ 43 after 118. Their
  kernels take 3.4 and 12.1 ms of that.
- GPU storage of a map's levels, 353 copies: about 78 MB, 96 at 103,823 copies.

## Stage 2: direct volumes, as built

Pictures at half the resolution marched, as by default, against the full one of 64 times the pixels, averaged: the mean
difference of a pixel (of 255) and the brightness. The volume is 230, 115 and 56 pixels tall, lit, its default transfer
function; WebGPU.

| Map | without levels | with levels, 1 pixel | brightness |
|---|---|---|---|
| 1tqn | 2.4 / 3.8 / 4.2 | 2.4 / 3.8 / 3.3 | 0 / +0.1 / -1.0 % |
| ribosome | 3.8 / 4.5 / 6.2 | 3.8 / 3.7 / 5.5 | 0 / +1.3 / +2.0 % |
| 4v5a | 3.7 / 4.0 / 4.8 | 3.4 / 3.3 / 4.1 | -0.5 / -1.5 / -1.4 % |
| tomogram | 3.8 / 3.6 / 3.4 | 3.8 / 2.4 / 2.0 | -0.2 / +2.3 / +2.4 % |

As reviewed (below); before, with levels, 1tqn was 4.8 off at the smallest, the ribosome 4.7 and 5.8, 4v5a 4.9 and 3.7,
up to 4 % darker.

- **The tomogram gains most** (a third less off): noise. The ribosome at 28 pixels: 10.4 without, 9.0 with, 6 % brighter.
- **Levels start at 1.5 cells a pixel, not at 1**: in between they made no picture better and crystals 2 to 4 % darker,
  and both grid and level are read: at 3 times the distance the ribosome took 0.40 ms instead of 0.27, 4v5a 0.88 instead
  of 0.62 (WebGPU). From 1.5 on: 0.28 and 0.61.
- **Opacity is averaged of values between the cells**, as the rays read them: at the cells themselves the tomogram was
  74 % too opaque, the crystals 7 to 11 %.
- **Samples under 0.01 opacity are not lit today**, so a level needs the share of it that is.
- **What a level has lost of the detail is lit the same from any side**, by a cosine of 0.25, and has no highlight. A mean
  normal toward the camera fitted the default light alone.
- **A hard-edged opaque shell is 11 to 25 % darker** at three to five cells a pixel: averaged opacity spreads it.
  The ribosome by a narrow opaque peak (3 sigma, 0.35 to either side), 115 and 56 pixels tall: 10 and 8 % darker; its
  difference 16.5 / 17.8 without levels, 16.3 / 15.4 with.
- **Samples of under 0.01 opacity without a gradient of their own**, lit by the mean normal alone: 0.05 ms less for 4v5a
  far away, the tomogram further off (2.2 to 3.0, 2.4 to 2.7). Not kept.
- **One loop for near and far made near views 19 to 33 % slower; two loops in one program** made WebGL2 twice as slow
  (reads by derivatives in a branch) and every volume's program two to three times as long to compile (WebGPU 156 to
  309 ms, WebGL2 362 to 1,063). As a program of its own: near and whole views as before.

The pass of the volume, ms, 30 frames turning, at 0.3, 1, 4 and 6 times the distance at which all of it is seen:

| near / whole / between / far | no levels | 1 pixel | 3 pixels |
|---|---|---|---|
| ribosome, WebGL2 | 2.61 / 0.66 / 0.29 / 0.27 | 2.61 / 0.65 / 0.34 / 0.27 | 2.60 / 0.62 / 0.16 / 0.18 |
| ribosome, WebGPU | 2.67 / 0.58 / 0.27 / 0.27 | 2.66 / 0.57 / 0.28 / 0.27 | 2.67 / 0.58 / 0.16 / 0.16 |
| 4v5a, WebGL2 | 6.90 / 2.12 / 0.53 / 0.52 | 7.01 / 2.22 / 0.61 / 0.69 | 6.92 / 2.47 / 0.25 / 0.24 |
| 4v5a, WebGPU | 7.30 / 2.18 / 0.57 / 0.58 | 7.31 / 2.19 / 0.72 / 0.71 | 7.34 / 2.73 / 0.25 / 0.25 |

- **Levels save no time at 1 pixel**: a sample of theirs reads eight times the bytes, and there are fewer only from about
  three cells a pixel on. 4v5a far away takes 0.1 to 0.2 ms more; at 3 pixels half the time.

- **Making the levels** (`volume-levels/direct-volume-make-*`), ms, WebGL2 / WebGPU: 128³ 1.6 / 4.0, 256³ 2.6 / 5.1, 512³
  5.4 / 11.3. They take 2, 16 and 128 MiB, as much as the grid's bytes and a seventh. Colored by value, as by
  default, as much again, and 1.5 / 4.5, 2.8 / 6.1 and 6.6 / 8.7 ms in the run where one color took 1.3 / 4.0, 2.5 / 5.1
  and 5.7 / 9.6.
- **The placeholder**: 4v5a's map is there after 46 ms, the rest in 150 ms in the background, 12 ms at most at a time;
  its bricks (112) and its texture (28) were waited for before. The ribosome's 50 and 104 (bricks 70, texture 26).

### What the review of stage 2 found

Two agents that did not write it, one for the GPU side and one for the volumes' side. Each defect was proven by a test,
which is now one of the suite's.

- **Colors by the mean value**: shifted by 0.01 to 0.2 of the palette on the maps, a ramp as a narrow peak. By averaged
  colors the three channels are within 3 (of 255) of the full picture's on every map.
  Blended in linear light they are as close (6 % a channel at most).
- **Odd sizes**: a membrane of 4 cells in 300³ gone at 16 cells a pixel; a thin grid twice too bright.
- **Light from the side or behind**: a third as bright as the grid (noise 24 of 73 to 83), now 72 to 73 from any side.
- **Thin grids**: 256 by 256 by 4 cells at 16 a pixel was noise (66.6 off, 7.0 without levels).
- **WebGL held the canvas's frames** while the levels' program was linked.
- **The size of a cell of a part of the unit cell** was that of the whole cell's, in 5.x too.
- Found in fixing them: the second target of the program that makes levels was not declared on WebGL2; only the visual
  tests in Chrome saw it, now a quick test does (`glsl-programs.test.ts`).

Left: a fill in the background that fails keeps the placeholder, its error in the console. While a large one is filled
its frames take longer (0.3 to 1.8 s in all); a second representation of it made at once reads the bricks again; marking
a brick's neighbors is 3 ms more a change of the transfer function at 512³.

## Stage 3: an isosurface alone, and dots

As drawn on WebGPU, against the picture of everything averaged to the same pixels. "Covered" is the difference in area,
"off" the mean difference of a pixel's light (of 255), without levels → with.

| Isosurface, tolerance 1 | 1.4 cells a pixel: covered, off | 2.8 cells a pixel: covered, off |
|---|---|---|
| 4v5a | 2.1 %, 30 → 41 | 2.1 %, 36 → 46 |
| Ribosome | 0.5 %, 23 → 31 | 0.4 %, 31 → 32 |
| Tomogram, below -2 sigma | -5.4 %, 39 → 38 | 20.7 % (7.2 without), 39 → 37 |

Drawn in one flat color, the pictures hid that a level colored by the volume's value had another color than the full
surface (the ribosome red for white): seen in the page's two views, fixed (`levels-of-detail.md` §12).

At 0.7 cells a pixel the finest is drawn, the same picture. As in stage 0: a level is smoother than the full surface
averaged, so no better alone. The tomogram's second level is past the plan's 15 %.

| Dots, covered: today → now | half a cell a pixel | one | two |
|---|---|---|---|
| 4v5a, dots of 0.5 Å | -45 → -1 % | -66 → 1 % | -66 → 1 % |
| Ribosome, 1 Å | -2 → 0 % | -7 → 0 % | -13 → 2 % |
| Tomogram, 13 Å | -22 → 1 % | -52 → 2 % | -71 → 2 % |

Times, ms a frame, WebGL2 / WebGPU, near, whole and far:

- **4v5a's isosurface**: without levels 1.65 / 1.23, 1.22 / 0.77, 0.97 / 0.59, as in stage 0; at tolerance 1 1.67 / 1.23,
  1.22 / 0.77, 1.04 / 0.60. Nothing saved on this GPU.
- **4v5a's dots, levels of 3 pixels**: 1.87 / 1.84, 0.77 / 0.80, 0.31 / 0.30, as by the cube root; without levels far
  0.45 / 0.45.
- **Dots of 103,823 copies**, whole and zoomed in: by the cube root 14.0 / 3.7, 25.7 / 7.4; measured 21.8 / 4.1, 35.1 /
  8.5; measured, starting by it too, 21.7 / 4.1, 40.6 / 10.3. So a target's stay as they were.

### What the review of stage 3 found

Two agents that did not write it, one for the isosurface's levels and one for the drawing and the dots. Each defect was
proven by a test, which is now one of the suite's.

- **A surface gone at some distances** after an iso value made it larger on the CPU (in perspective, 100 to 190 Å from a
  ball of 30 Å): the instance grid kept the bounds of the surface before. Without levels it was culled too early at the
  view's edge.
- **A surface gone for up to 150 ms** while an update gave it another look: stage 3's own fix had updated the finest
  object in the middle of the update, its program not compiled. Now the count read back tells the representation.
  Zoomed in meanwhile it was gone still: of up to 64 copies every level is drawn till the update ends.
- **Colors by position wrong** for values of another scale than 1: a CPU mesh's normals are not of length 1.
- **Levels picked by cell where the finest is by instance** (over 50 M cells of all copies).
- A point of a large grid had no surface at the coarser levels; a constant volume had one at them.
- An iso value moved measured what it encloses, which only a copy's octahedron needs: 57 to 198 ms on WebGPU for 288³
  cells, now 7 to 11 (3 to 16 without levels). The surfaces at a positive and a negative iso value of one map made each
  other's levels again: 930 to 990 ms a move on the CPU for 200³ cells, now 370 to 420.
- **Dots of a small size factor** became balls of up to 250 pixels at the first switch, now 8 at most; dots sized by
  value covered less than before, being measured as the largest; one or a few dots grew with the distance; a new size
  was drawn by the old one's levels till the next update.

Left: marks set before levels are turned on are not on the coarser ones till marked again; along an axis of the grid
dots cover up to 3.6 times as much; an object turned to x-ray shading is in no frame till its update ends (as before the
slice, with levels or without); a particle visual's instance grid has the first defect still (the graphics TODO has both).

## The last times, against stage 0's and the budgets

All on the finished code, ms a frame, WebGPU / WebGL2; whole, zoomed in for copies, near, whole, far for one volume.

| | now | stage 0 | budget |
|---|---|---|---|
| 353 copies of the map | 0.7, 1.2 / 0.4, 0.9 | 26.6, 46.2 / 88.4, 53.0 | 3.2, 8.3 / 3.6, 10.2 |
| 103,823 copies of the map | 2.7, 8.2 / 11.7, 9.5 | not run | 5, 20 / 20 |
| the same on the page store | 1.7, 5.6 | – | 1.2 times the structure's |
| 103,823 of the structure, off the store and on it | 3.7, 8.7; 3.3, 7.5 | 4.1, 16.7 | – |
| 103,823 of the map's dots | 3.8, 7.4 / 14.0, 25.6 | not run | 5, 20 / 20 |
| 4v5a's isosurface | 1.2, 0.8, 0.6 / 1.7, 1.2, 1.0 | 1.1, 0.7, 0.6 / 1.7, 1.2, 1.0 | no slower |
| 4v5a as a direct volume | 7.8, 2.6, 1.2 / 6.7, 2.4, 1.0 | 7.8, 2.7, 1.1 / 7.3, 2.5, 0.9 | no slower |
| the ribosome as a direct volume | 3.1, 1.0, 0.8 / 2.9, 0.9, 0.6 | 3.1, 1.0, 0.8 / 3.0, 0.9, 0.6 | no slower |

- **The 20 ms**: on WebGPU 1.2 times the structure's 16.7 in stage 0. That is 8.7 now, so 10.4 by the same rule, which
  the map (8.2) and its dots (7.4) meet. On WebGL2 the structure is no measure (467 ms) and the same number was taken
  over, with no reason of its own: dots zoomed in take 25.6 there. Not a fault to mend.
- The copies are faster than the structure's. 4v5a far away is 0.1 ms slower than without levels.
- **The opacity's levels remade**, 256³: 5.5 / 2.4 ms, colored by value 6.6 / 2.8: within a frame.
- **All levels of a volume with their counts**, WebGPU: 256³ 8 ms after 15 of upload, 512³ 46 after 121.
- **GPU storage a copy**: about 70 bytes, a volume's as a structure's. A map's levels hold some 73 MB more, once.
- **Other scenes against master** (`f22442cf1`), in turn on both backends: 1000 boxes, 7qpd, 300 k spheres, 60 copies of
  7qpd (three times each, 40 runs): no difference.
- Taken over a remote desktop, whose Chrome draws on the software renderer unless told the GPU by its LUID. One run lost
  its device as the connection closed; repeated five times without.

### What the review of the fixes found

An agent that wrote none of it, on what was changed after the reviews of the three stages.

- **After a lost context the page store drew nothing** till a prop changed, of structures too (older than this work),
  and then the lost one's surfaces for a frame (this work's). A store of another context is now made anew.
- **An iso value raised left an isosurface alone at half its area, or none, for a frame** at some distances, in
  perspective, made on the CPU: each level took the new bounds as its own surface was made. All take them at once now.
- **A representation destroyed while its levels were made** kept the ones made after.
- In the TODO: buffers made again for a volume disposed of are let go by the garbage collector alone; a count read back
  in an update that fails, or of a representation two canvases draw.
