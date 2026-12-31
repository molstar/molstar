# Findings: slice-26

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| MARK | the commit of this row | Marks as by the depth pass in seven views on both backends (`traced-marking.ts`); undone, each part fails a test: the jitter left out 16 pixels for 0, the transparent layer left out 6 tests of 18, the helpers not heeded 2. Images of 0.52 M particles, one in 40 marked: identical to the bit on WebGPU | none | none | the first open item |
| INPUT | the commit of this row | The input's color, normal and shading by the raster alone, held against the impostors', in ten views, on and off the page store and by an image's tiles (`webgpu-illumination-raster.test.ts`): at most 7 of 9,216 pixels off, on edges. Undone: the raster not prepared, all fail; not finished in a frame of one phase, the glow lacks 733 pixels; the pipeline not asked for, the first frame lacks the spheres | the glow's depth test (below), older, fixed here | none | the far plane (below) |
| THICK | the commit of this row | The farthest backs by the raster, held against the impostors' in 19 views: at most 2 of 724 to 5,883 drawn pixels more than 0.1 Å off. Undone: the nearest kept, 14 views fail; tested against the pyramid, 113 pixels; the cap from behind left out, 317; the clip of the backs, 1,446; what stands past it, 1,354; not finished, the glow lacks 733; the larger spheres left out as impostors, 436 | the raster took objects that `auto` leaves to the CPU, their pipeline not asked for (`webgpu-illumination.test.ts` found it): fixed, a test of its own | none | the largest packs' memory (below) |

| The review of INPUT and THICK | the commit of this row | One, by an agent that wrote neither; four findings, three reproduced by a test that failed: with `on`, copies that a jump reveals missing from the image (299 pixels); the glow of caps and backs (164 and 151 pixels); the raster not told of a cull that another object of its page store asked for, its room for the backs then the fronts' | the three, fixed | the tiles' test asks for input and thickness of each; two sentences of the spec | none |

| LOG | with QUALITY | The automatic quality frame by frame in a browser, and what each setting gives for its time (below) | none | none | a small GPU |
| The review of MARK and of those fixes | the commit of this row | One, by an agent that wrote neither, with tests of its own; no wrong depth found; three findings, two reproduced by a test that failed: the glow of caps and backs of objects not merged, with `on` and `only` (164 and 151 pixels still, the fix before reached merged ones alone); an image's marks up to a pixel off where something in front crosses them, with more iterations than samples (15 of 661 pixels; exact before MARK) | the two, fixed; a comment that gave a reason no longer true | none | none |
| QUALITY, its review and that of the fixes | the commit of this row | Rays and steps by the GPU's times, the canvas's loop waiting for the GPU; the figures below | nine by the review (Struct\* never timed nor held, a stall that capped the rest, a resize shown empty while held, a failed wait taken for 0 ms, …), four by the second (two views on one context stuck at the least, a manual clock no longer the same on every run, …); then a turn that gets closer, by measuring | none: all fixed | WebGL1 |
| QUARTER, its review and that of the fixes | the commit of this row | One pixel in four in a turn on both backends, its fill held against made up surfaces and against all pixels traced; the rule in 9 unit tests and through a canvas; the figures below | eight by the review (a frame filled in left in the image at rest with one iteration, a stall that left a fast GPU at it, one slow iteration that turned it on for good, a trial ended by one late frame, …), five by the second, all of guessing by noisy times: the rule made simpler, then held against 6,300 made up spins with stalls, which found a sixth (a failed trial made again by two stalls) | seven and the six, fixed | a scene changed at rest shows a frame of it too: kept, as any first iteration |
| BACK and its review | the commit of this row | The thickness culled from behind, on and off the page store: bit for bit as drawn whole in 38 views (raster, impostors, orthographic, part of the canvas, beside what is transparent, a page store), copies left out in each case; the figures below | four by the review, three reproduced: a view at rest after a commit lacked its page store's pages (0 of 4,284 pixels), the frame's cull held for the thickness', which asks for none; levels not drawn yet, cleared to the far plane, hid most of the thickness (0 of 16,384 pixels at worst) while their programs compiled; an object `auto` leaves to the CPU split for the raster in its first frame; two comments | the four, fixed, a test each that failed before; the impostors' case counts too what is left out | the thickness of an image and on WebGL is drawn whole |

**Kept, of the review of MARK**: on a canvas with multi-sampling `on` those edges stay as far off as without illumination
(some 300 of 1,407 pixels of the marks against the depth pass, 266 untraced): exact ones would keep the marks jagged for
24 frames. Not reached by any caller: in a viewport that begins left of or below the canvas, which the raster does not
draw, an object keeps the count of its chunks, so its caps the glow's margin; and a view offset of a host's own is taken
for a jitter, as without illumination.

**Kept, of the review**: the depth margin of what glows holds on every WebGPU device and with the raster off too, one
shader for both: at most a fifth of a pixel's size in depth, no visual test sees it. That of caps and backs is held to
the objects the raster draws: given to all, what glows inside a larger atom glowed through its cap at the near plane (a
test failed), and through a slanted one always, where it is by chance now (299 and 118 of about 404 and 270 pixels, as
before; with the raster all of them, 128 and 118 before): older, in the TODO. A cull asked for again of the same
view reads its records back to draw fewer (`compactRecords`), in a moving view without occlusion too, where that never
pays: older for meshes, with THICK for the raster's spheres.

## MARK's figures

`postsynstubby_2`, zoom 0.1, 2560 × 1440, turning; ms a frame, median (least), before and after:

| | Not hovered | Hovered, before | Hovered, after |
|---|---|---|---|
| WebGPU | 82 to 84 (75) | 132 (122) | 93 (79) |
| WebGL | 94 to 100 (90) | 133 to 136 (125) | 94 to 97 (90) |

Marking's depth on the GPU, WebGPU: 42.2 before, 0.05 after.

**What looks different**: where the input drew a transparent layer's depth, a mark behind a layer more transparent than
`transparentThreshold` is no longer drawn as hidden, and one behind any layer takes that layer's share. Both are as
without illumination now; the depth pass took all that is transparent for solid.

## INPUT's figures

The same model, 2560 × 1440, turning, WebGPU; ms a frame, median of 7 (`illumination-close/*`):

| Zoom | Without illumination | Impostors (raster off) | The input by the raster |
|---|---|---|---|
| 0.3 | 5.8 | 43 | 31 |
| 0.1 | 12 | 82 | 60 (hovered 60) |
| 0.03 | 12 | 74 | 52 |

At zoom 0.03 the input's two phases take 10.4 ms on the GPU, 31.9 as impostors; the thickness is still 32.

**The images**, raster off against on, pixels off by more than 13 levels of 255: 0.59, 0.06 and 0.008 % at the three
zooms. Without illumination, 1280 × 720, the raster's own are 0.29, 0.02 and 0.009 %: the same edges, of spheres a few
pixels large at 0.3, there about twice as many, as a pixel's light is read by those beside it.

**Older, fixed with it**: a glow (bloom of what emits) lacked 164 of 734 pixels of small spheres drawn by the raster,
without illumination too, up to 43 levels. The emissive draw tests with the raster's depth, its quads' rays a 256th of a
pixel off. It allows for that now, by the surface's slope; with illumination it would have been new.

## THICK's figures

As INPUT's; ms a frame, median of 7 (least), and the GPU's time for the thickness:

| Zoom | Impostors | Input by the raster | Both | Hovered | Budget | Thickness, before | After |
|---|---|---|---|---|---|---|---|
| 0.3 | 43.5 | 31.4 | 18.5 (17.1) | | 21 | 21.1 | 8.7 |
| 0.1 | 83.2 | 59.5 | 32.8 (32.0) | 33.1 | 36 | 40.1 | 16.4 |
| 0.03 | 74.4 | 51.7 | 30.3 (28.4) | | 33 | 32.2 | 13.1 |

Without illumination 5.9, 12.0 and 11.6: as before. The images are INPUT's, no pixel more than 13 levels off but a few
at 0.3 (0.0002 levels in the mean).

**Memory**: the storage after the runs is 262 MB at 0.3, 207 without illumination (every sphere of the view has a chunk
then, hidden or not); at 0.1 and 0.03 within 8 MB of it.

## LOG's figures

The built viewer in a window of the installed Chrome, 2560 × 1440, RTX 4070 Ti, every traced frame read from the pass.
"Large" is `postsynstubby_2` as the viewer opens it (surfaces and ribbons near, spheres far), at 0.1 and 0.3 of the whole
view's distance; "small" is 1cbs as spacefill. Taken with nothing else running. The logger is not in the repository yet.

**What the rays do** (WebGPU):

- Small: 68 rays in the first rest, then a turn at 5; 480, then 8: as read in the code.
- Large, at rest: the rays swing between about 3 and 16 a frame and a turn keeps what they were at last: 4 and 4, 6 and 4,
  in an earlier run 4 and 1. After a turn the iterations start over up to four times, as levels of detail arrive.
- A turn never adapts, by the mouse neither: 123 frames at 4 rays, 55 ms each.
- A small model's rests, then the large one: its first turn has 8 rays; after a rest of its own 3.
- The GPU ends a frame 110 to 320 ms after it was asked for wherever a frame takes longer than the display's 16.7, five
  or six frames late; without illumination too (129 ms at 20 a frame). So the rays follow times that are old.

**Time of a turn**, the same views each, ms a frame in the mean:

| Rays, steps (1 refinement) | 1, 12 | 1, 20 | 1, 32 | 2, 12 | 2, 32 | 4, 12 |
|---|---|---|---|---|---|---|
| Large, zoom 0.1 | 45.3 | 45.4 | 44.6 | 46.1 | 47.3 | 51.8 |
| Large, zoom 0.3 | 20.1 | 20.7 | 21.0 | 22.4 | 24.2 | 26.5 |

WebGL2 (Direct3D 11), large, zoom 0.3: 308 ms at 1 ray, 327 at 8, some 300 of them on the CPU; without illumination 168.

**What a setting gives**, by the mean difference to a converged image (4096 rays, 128 steps, 8 refinements) in levels of
255 over what is covered, and the GPU's ms a ray:

| 32 steps are the default | ms a ray | 1 ray | 2 | 4 | 16 | 512 |
|---|---|---|---|---|---|---|
| Large 0.1, 12 steps, 1 refinement (a turn's) | 2.8 | 6.4 | 6.3 | 6.2 | 6.2 | 6.2 |
| Large 0.1, 32 steps, 1 refinement | 4.0 | 3.7 | 3.6 | 3.5 | 3.4 | 3.3 |
| Large 0.1, 32 steps, 4 refinements | 4.3 | 3.6 | 3.4 | 3.3 | 3.2 | 3.1 |
| Large 0.3, 12 steps, 1 refinement | 1.8 | 6.1 | 5.1 | 4.3 | 3.3 | 2.7 |
| Large 0.3, 32 steps, 1 refinement | 2.7 | 5.8 | 4.8 | 3.9 | 2.6 | 1.7 |
| Large 0.3, 32 steps, 4 refinements | 2.9 | 5.8 | 4.7 | 3.8 | 2.5 | 1.5 |
| Small, 12 steps, 1 refinement | 1.1 | 1.5 | 1.4 | 1.3 | 1.3 | 1.2 |
| Small, 32 steps, 4 refinements | 1.8 | 1.2 | 1.0 | 0.9 | 0.8 | 0.7 |

- **Rays are noise, steps are brightness**: with 12 steps light passes what stands in its way, so a turning view is
  brighter in its depths and darkens as it stops. Against the image at rest it is 2.9 levels brighter at zoom 0.1, 1.2 at
  0.3; with 32 steps 0.1 and 0.3. Seen at once in a picture.
- **A first rest's image and a second's differ little**: 0.3 to 1.2 levels, for all their rays (30 to 82 against 309 to
  504).
- Fewer bounces change the light: 1 for 4 is 8.1 levels off at zoom 0.3 for a third of the time less, 2 for 4 is 2.5.
- Turns of different parts of the way are not to be compared: at 4 rays one took 52 ms, the next 39.

## Taking over

What the author asks of the rule: it works for small models and weak GPUs, and a view at rest is always taken over
without a hitch. A rest cut short by a move each display frame, 120 to 550 ms into it (500 and 1500 on the small GPU);
the time from the first move to the end of the frame that shows it, then how late a move is shown as it goes on, and the
time a frame. "Small GPU": integrated, 2 compute units, 1920 × 1080. **Candidate**: one unfinished frame at rest, two in
a turn, and the rule of the plan's Gate 2.

| | Without illumination | Today | Candidate |
|---|---|---|---|
| Small model | 28, then 28 late, 17 a frame | 130 to 160, 30, 15 | 29 to 47, 27, 17 |
| Large, zoom 0.1 | 41, 110, 22 | 200 to 330, 310 to 410, 45 to 59 | 69 to 79, 120, 48 |
| Large, zoom 0.3 | 28, 27, 17 | 170 to 220, 200 to 220, 28 to 32 | 48 to 53, 62, 25 |
| Small GPU, small model | 48, 167, 28 | 574 to 674, 780, 115 | 201, 268, 111 |

- **The display's sync was on**, as in LOG's figures (the browser's default). Without it (WebGPU, the same runs) today's
  rule is far worse, as frames start with no regard to the GPU and seem fast: the first move after 410 to 680 ms (small)
  and 1.7 to 2.0 s (large, zoom 0.1), and on the small GPU 16 rays and a backlog of 21 s. The candidate stays: 29 to 45,
  53 to 72 and 237 ms. The costs a ray and the small GPU's frame below are times of the GPU alone, the loop stopped.
- **Today's rule hitches already** once a rest has climbed: about five frames wait on the GPU, and a move comes after
  them. A first rest from a fresh start does not on a fast GPU: it hardly climbs. On the small GPU each does.
- Held at rest alone, the small GPU's first move is shown after 208 ms, those after it 662 to 778 late: a turn wants a
  limit too. Two unfinished frames cost no frame rate; one does (large, zoom 0.1: 63 ms a frame for 48).
- Rays of a second rest, today and candidate: 480 and 381, 274 and 140, 386 and 228. At half the time an iteration (14
  ms for 28) 176, 58 and 91, the first move up to 17 ms sooner on the small model, no sooner on the large.
- **A time is only good of a frame that ran alone.** A first candidate took the shortest time a ray it had seen; two
  frames ending together gave 3 ms, and the small GPU got 4 rays of 32 steps: 535 ms a frame. A frame whose pipelines
  still compile is as wrong. Hence two that agree, and a climb from the turn's quality in every rest.
- Carried from a small model to the large one, the candidate too turned at 4 rays, 61 ms for 48: start over there.

**A small GPU's frame** (ms, turning and at rest, one ray): 116 and 92 as now; 144 and 121 with 32 steps; 101 and 78 with
2 bounces; 69 and 44 with one; 105 and 80 without denoise; 108 and 90 with a fixed thickness; 29 without illumination; a
quarter of the pixels in all 30 and 22. So no setting makes a turn there smooth without another light; the trace at a
quarter of the pixels would come to about 50 (estimated).

**The built rule**, measured as above but over a remote desktop, whose display runs at 32 Hz: only comparable with one
another. Before and after, in ms: the first move shown, then how late a move is, a frame's time; the rays of a second
rest.

| | Without illumination | Before | After |
|---|---|---|---|
| Small model, WebGPU | 45, 46, 31 | 45, 44, 31; 480 rays | 41, 40, 31; 400 |
| Small model, WebGL2 | 45, 45, 31 | 44 to 56, 44, 32; 477 | 40, 40, 31; 338 |
| Large, zoom 0.1 | 53, 52, 31 | 109 to 422, 398 to 467, 66; 320 | 88, 121, 49; 161 |
| Large, zoom 0.3 | 43, 41, 31 | 74 to 226, 142 to 211, 31 to 36; 399 | 63, 60, 31; 228 |
| Small GPU, small model | 63, 60, 31 | 170 and 491, 672 and 785, 117; 32 | 148 and 174, 280, 111; 32 |

- **A GPU's clock falls where it has little to do**: at its lowest a ray of the small model took 18 ms, and the first
  version of the rule, which took twice the rays for twice the time and rounded down, stayed at one ray a pixel (32 a
  rest). By rays (1, 2, 4, 8, 16) an iteration takes 6, 10, 14, 18 and 27 ms. Hence rounded to the nearest, and a count
  that took too long twice not tried again in the rest.
- **Struct\* ticks synchronously**: as first built it was never timed and stayed at one ray of 12 steps. The review found
  it, no test did. Its loop says that it may wait (`mayWait`), and every frame is timed.

## Open items
- **Two views on one context** draw their input every iteration (the pass has the other's): as first fixed no iteration
  was timed and both stayed at the least. Timed with the scene now.
- **A turn needs a brake of its own**: zooming in on the small GPU, a ray took ten times what it had at the last rest.
  The longest frame and the latest move, in ms: before the rule 581 to 3003 and 3340 to 7147; with it 389 and 773; with
  less traced after two frames far too long 167 and 325. The large model's 48 ms a frame are not that: all steps stay.
- **Not measured**: WebGL1, which has no fence and never waits.

## QUARTER's figures

On the small GPU, 1920 × 1080, 1cbs, in a browser at 60 Hz. The first move shown once a view at rest is taken over, then
how late a move is, a frame's time, in ms:

| | Without illumination | Every pixel | One in four |
|---|---|---|---|
| Spacefill, WebGPU | 48, 211, 28 | 132, 283, 111 | 80, 153, 60 |
| Spacefill, WebGL2 | 46, 182, 26 | 114, 231, 94 | 80, 145, 59 |
| Cartoon, WebGPU | 31, 30, 17 | 63, 103, 42 | 46 to 63, 62, 25 |
| Cartoon, WebGL2 | 30, 29, 18 | 59 to 74, 93, 38 | 48, 66, 27 |

- The mean difference to the image at rest, in levels of 255 over what is covered, every pixel and one in four:
  spacefill 1.3 and 1.7, cartoon 2.1 and 2.3, the large model at zoom 0.3 6.0 and 7.9. The prototype, whose fill took the
  place of the denoise's first pass: 2.1, 2.6 and 8.2, some 3 ms a frame less.
- Seen: light mottled on dark, shaded atoms. Fine detail of a large model loses most (1 of 100 pixels off by 37 or more).
- **When it is on**: the cartoon by the rule itself, twelve turns at zoom 0.6 to 1.2 and back: up to 0.7, not from 0.8
  on, no two turns at one distance different. The large model on the strong GPU never (74 to 78, 121, 48 as before);
  asked for 120 frames a second, a scene slow to draw, on trial for four frames, then not.
- **Zooming in** on the small GPU: 162 ms a frame, then 84. The latest move 390 to 570 ms, and as much with QUALITY alone
  (410 to 530, two runs each): its 325 above was at 32 Hz, where the zoom is slower.

## LOOK's figures

RTX 4070 Ti, WebGPU, 2560 × 1440.

**The plan's budgets are met** (`illumination-close/*`, median of 7, ms a frame): zoom 0.3 19.2 of 21, 0.1 33.2 of 36,
0.03 29.9 of 33; hovered 33.5; without illumination 6.1, 12.2, 11.7 as before. WebGL2, zoom 0.1: 92.9, hovered 93.0.
A small model: the first move after 29 to 36 ms, 18 a frame, as without illumination.

**The largest packs miss by far, and it is the thickness.** In a browser at 60 Hz, turning, ms a frame; "fixed" is
`thicknessMode` `fixed`, which draws no back faces: the most that a cheaper thickness could gain.

| Pack | Zoom | Without illumination | Now | Fixed |
|---|---|---|---|---|
| Yeast cell, 31.5 M particles, off the store | 1 | 19 | 76 | 23 |
| | 0.3 | 22 | 93 | 30 |
| | 0.1 | 22 | 74 | 35 |
| The same, on the store | 1 | 32 | 91 | 37 |
| | 0.3 | 27 | 99 | 35 |
| | 0.1 | 18 | 62 | 22 |
| Four of it, a template and its copies, on the store | 1 | 32 | 690 or more | 37 |
| | 0.3 | 127 to 133 | about 1400 | 127 |
| | 0.1 | 23 | 108 | 26 |
| The isg cell, 64 of it, on the store | 0.3 | 17 | 80 | 24 |

- **On the GPU**, the yeast cell at zoom 0.3, one input drawn: 88 ms, the thickness 65 of them, both phases of the
  tracing input 13; the trace 4. On the store 93 and 65. Nothing is left out as hidden, so all of the view is drawn.
- **Four cells at rest**: the thickness overflows the store's rooms, they grow, the view is culled again: iteration 0 for
  20 s, up to 1.5 s a frame, then a rest as any other. Fixed: 2.3 s, 130 ms a frame. Older than the slice: the same
  frames of 1.4 to 1.5 s with the build before QUALITY.
- **Fewer steps for nothing**: such a turn is taken down to 1 ray of 12 steps, as its frames are slow, though the trace is
  4 of 93 ms (32 steps: 89 to 95). One pixel in four is tried and dropped, as meant. Gone with a cheaper thickness, but
  for scenes slow by themselves.
- **The image**: from the front to the farthest back face all counts as solid, in a cell its whole depth. So all but what
  is in front is black: a mean of 40 (zoom 0.3) and 34 (0.1) of 255, with a fixed 4 Å 101 and 93. Fixed 256 Å lies
  between (seen).
- The raster against impostors with the same rays, zoom 0.1: 0.66 % of the pixels off by more than 13 levels, 0 without
  illumination.
- Memory for the yeast cell: 3.3 GB loaded, up to 4.6 with all that was drawn.
- Not measured: the largest packs on WebGL, on the small GPU, and the yeast cell's flat grids (3 and 6 GB).

## BACK's figures

What lies wholly before the farthest backs is left out of the thickness: levels from the packed thickness, seen from
behind, in two phases as the front's, on and off the page store; the thickness drawn before the tracing input, so that
the passes after both draw the input's lists. Turning, ms a frame, as LOOK's table:

| Pack | Zoom | Without BACK | With | Fixed |
|---|---|---|---|---|
| Yeast cell, off the store | 1 | 76 | 42 | 23 |
| | 0.3 | 89 to 96 | 50 | 30 |
| | 0.1 | 70 to 74 | 64 to 70 | 35 |
| The same, on the store | 1 | 91 | 67 | 37 |
| | 0.3 | 99 | 71 to 74 | 35 |
| | 0.1 | 62 | 49 to 53 | 22 |
| Four of it, on the store | 1 | 690 or more | 75 | 37 |
| | 0.3 | about 1400 | 304 | 127 |
| | 0.1 | 108 | 40 to 42 | 26 |
| The isg cell, 64 of it, on the store | 1 | not measured | 35 | |
| | 0.3 | 80 | 38 | 24 |
| `postsynstubby_2`, off the store | 1 | 17.6 | 17.6 | 17.6 |
| | 0.3 | 24 | 23 | 18 |
| | 0.1 | 44 | 40 | 26 |

- **Four cells at rest**, zoom 0.3: done in 2.4 s, not 20: the store's rooms are no longer overflown by the thickness.
- **It is not the raster**: at zoom 0.3 the yeast cell is all surfaces of its coarse levels (97,000 copies, 70 M
  triangles in the thickness; the tracing input 12,000), the raster draws nothing there.
- **Levels of what is drawn alone hide little**: 91,000 of the 97,000 are drawn, as the view sees between the molecules.
  So does the front without its density grid (33,000 for 12,000). With the grid marched from the far side 62,000 at the
  viewer's threshold of 12, 36,000 at 5. The far side of a view holds more copies than its near one, so it does not reach
  the front's count.
- **The grid alone, in one phase**, is as fast or slower (ms a synchronous frame at 12: 52, 66 and 97 for 44, 58 and 95),
  and hides nothing where there is no grid.
- **The density grid off** (`hiZ.occluderGrid`, both sides), the yeast cell off the store at zoom 1 and 0.3: 66 and 73 ms
  for 42 and 50; without illumination 31 and 26 for 19 and 22.
- **A small model** (1cbs, spacefill) on the integrated GPU, 1920 × 1080: 114 ms with and without BACK. What the frame
  leaves to the CPU culling has no levels built for it: found by the test of what illumination compiles.
- **The threshold** is 7 at most: 12 leaves out little, 5 changes 3.1 % of the pixels, 0.016 % by more than 13 levels.
- **The image**, at the same rays: of the yeast cell 0.055 % of the pixels differ at most, 0.0006 % by more than 13
  levels, one by 68; on the store 0.008 %, by 37; of `postsynstubby_2` 0.05 %, by 47. Without a grid bit for bit the same.
- **Copies across the view's border** have to be tested too (their rectangle cut to the view): at zoom 0.1 those before
  the camera are most of the triangles (39 to 20 M). The farthest level drawn first gains next to nothing.

- **older, for the TODO**: a sphere whose center is past the far plane and whose front is not is drawn by the raster and
  not as an impostor, whose quad is clipped with its center. In the opaque pass too (14 pixels in a small orthographic
  view, 75 with the input's). The tests keep the far plane away.

- **failure, older, unexplained**: WebGL's image of this turning view, with illumination, is one of a few from run to
  run: up to 604 of 3.7 M pixels off by more than 13 levels of 255, at most 85, scattered over the whole image. Two runs of
  the code before this work differ so with nothing marked, so MARK is not its cause. WebGPU: none seen, in one pair of
  runs. Done when: its cause is named; to the TODO at the close otherwise.

## A thickness limited by the ray's reach (prototype, uncommitted)

The thickness drawn after the front, only of backs at most `rayDistance` (256 Å) behind it; copies wholly farther culled
by the front's levels. WebGPU, off the page store, about 190 lines. Turning, one ray of 32 steps, 2560 × 1440, RTX 4070
Ti; ms a frame:

| Model | Zoom | BACK (now) | Limit | Both | Fixed |
|---|---|---|---|---|---|
| Yeast cell (rays by the rule) | 1 | 42 | 35 | 33 | 23 |
| Yeast cell (rays by the rule) | 0.3 | 51 | 39 | 37 | 30 |
| Yeast cell | 0.1 | 47 to 57 | 40 | 38 | 28 |
| Yeast cell | 0.03 | 51 | 44 | 41 | 30 |
| `postsynstubby_2`, as the viewer opens it | 0.3 / 0.1 / 0.03 | 20 / 40 / 42 | 18 / 42 / 46 | 18 / 42 / 46 | 18 / 27 / 29 |
| `postsynstubby_2`, spacefill | 0.3 / 0.1 / 0.03 | 23 / 33 / 34 | 22 / 29 / 29 | 22 / 31 / 31 | 18 / 21 / 21 |

- **The image is far brighter**, brighter than with a fixed 256 Å: a pixel takes the farthest back *within* the reach,
  mostly far nearer than 256 Å. Mean level of the yeast cell at zoom 0.3: 40 now, 96 limited, 65 fixed at 256 Å; mean
  difference to now of `postsynstubby_2` as spacefill at 0.1: 13.4 limited, 2.1 fixed.
- **So a fixed 256 Å is both faster and closer to today's image** in crowded models; small ones it makes too thick.
  ("Fixed" in the table is of 4 Å; of 256 Å the yeast cell takes 27, 30 and 29 ms at 0.3, 0.1 and 0.03, for 57, 50 and
  52 now and 38, 42 and 45 limited in the same run, one ray; the spacefill 18, 21 and 22.)
- **The culling is not the cause**: limited with and without it 0.02 % of the pixels differ by more than 13 levels.
- **Why slower close up**: the fragments' test of the front costs about 4 ms (47 to 51 at zoom 0.1, no culling), more
  than the culling by the limit gains there over that from behind.

## What the light should be, close up in a crowded model

The author, of the pictures: "These all look wrong to me. First and last seem too dark with light coming from the front",
the limited one "odd because things in the back get much more light then things closer". Right on both, held against
light cast at the 20 M atoms in view themselves (`postsynstubby_2`, spacefill, zoom 0.1; paths of 4 rays, what they
reflect a gray surface's; nothing before the near plane, which is not drawn). Brightness by depth in Å, a share of the
picture without any occlusion, and the rms difference to the first row in levels of 255:

| Light | to 120 | to 160 | to 250 | to 400 | to 600 | past | rms |
|---|---|---|---|---|---|---|---|
| Exact, rays of 256 Å | 0.65 | 0.35 | 0.25 | 0.30 | 0.24 | 0.34 | |
| Exact, rays of any length | 0.64 | 0.34 | 0.21 | 0.20 | 0.10 | 0.15 | 11.1 |
| Now | 0.71 | 0.38 | 0.20 | 0.18 | 0.02 | 0.02 | 18.6 |
| Limited to 256 Å | 0.72 | 0.42 | 0.35 | 0.47 | 0.54 | 0.71 | 22.4 |
| Fixed, 256 Å | 0.71 | 0.38 | 0.20 | 0.19 | 0.09 | 0.27 | 15.6 |
| Fixed, 128 Å | 0.71 | 0.38 | 0.22 | 0.27 | 0.24 | 0.44 | 14.4 |
| Fixed, 64 Å | 0.71 | 0.39 | 0.26 | 0.37 | 0.37 | 0.57 | 16.8 |
| Fixed, 32 Å | 0.71 | 0.41 | 0.33 | 0.45 | 0.51 | 0.65 | 20.6 |
| Fixed, 4 Å | 0.74 | 0.54 | 0.57 | 0.68 | 0.72 | 0.79 | 32.1 |

- **Why**: a view's depth tells nothing of the space behind what is in front. Now it counts as solid down to the farthest
  back in the pixel, so a ray from deep down is blocked wherever it passes a nearer molecule on screen. Limited, it is
  empty past the reach: what is within it is blocked, what is behind it is not, so the back is brighter than the middle.
- **A fixed 128 Å comes closest here**, of one view of one model: the size of what is in front, by chance. Untried: what
  is behind the front taken from the density grid the culling has: below.
- **So today's image is no measure** of a thickness, which the figures above took it for.

## Hidden space by the density grid

A prototype, of the particles' occluder grid (`gl/occluder-grid.ts`), WebGPU: what is in front is 32 Å thick, with no
thickness pass. Where a ray is farther behind a front than that, nothing is known of it: its optical depth adds up, the
grid's density there times a factor, and the ray is blocked once it is past a random threshold (1 on average). The
differences to exact light of 256 Å rays, rms of blocks of 8 × 8 pixels in levels of 255 (without the reference's noise,
so lower than above), spacefill, five views of two models:

| View | Now | Fixed, 128 Å | Grid × 2 | Grid × 3 | Grid × 4 |
|---|---|---|---|---|---|
| `postsynstubby_2`, zoom 0.1 | 16.1 | 11.3 | 9.3 | 9.5 | 10.8 |
| The same, turned | 9.1 | 8.9 | 6.6 | 6.3 | 6.3 |
| The same, 0.03 | 16.4 | 12.3 | 9.6 | 10.7 | 12.0 |
| The same, 0.3 | 10.8 | 9.8 | 12.2 | 11.0 | 10.2 |
| Yeast cell, 0.1 | 27.4 | 24.8 | 19.9 | 19.0 | 18.9 |

- **Brightness by depth**, the first view, × 3: 0.71, 0.39, 0.25, 0.29, 0.19, 0.28 (exact: 0.65, 0.35, 0.25, 0.30, 0.24,
  0.34; now: 0.71, 0.38, 0.20, 0.18, 0.02, 0.02).
- **No better at zoom 0.3**: its surfaces are 15 to 27 % too bright (now: 12 % too dark to 13 % too bright). The yeast
  cell's middle distances stay too dark (0.25 for 0.53), its far ones get too bright (0.42 for 0.34).
- **The factor is fitted** to these views. That it is over 1 is expected: molecules are closer together than spread
  evenly, and a ray starts at one. The cells are 279 Å (`postsynstubby_2`) and about 690 Å (the yeast cell) wide.
- **Noise** of one ray against the image at rest, rms: 4.4 (now 5.8) at zoom 0.1, 9.2 (now 9.0) at 0.3.

Turning, ms a frame, RTX 4070 Ti, WebGPU, 2560 × 1440, one ray of 32 steps, two runs each; the first two spacefill, the
last on the page store in its own look:

| Model | Zoom | Now | Fixed, 32 Å | Grid × 3 |
|---|---|---|---|---|
| `postsynstubby_2` | 0.3 | 24, 24 | 18 | 18 |
| | 0.1 | 35, 32 | 21 | 24 |
| | 0.03 | 36, 34 | 22 | 24 |
| Yeast cell | 0.3 | 78, 77 | 28, 29 | 32, 33 |
| | 0.1 | 57, 57 | 28 | 33 |
| | 0.03 | 50, 50 | 27, 28 | 29 |
| Four yeast cells | 1 | 75, 75 | 36, 35 | 36 |
| | 0.3 | 178, 153 | 67, 66 | 69 |

Not covered by the prototype: images' tiles, clip objects and ranges of distance (GRID has them), the small GPU (the pack
did not load in 3 minutes), looks other than spacefill against exact light.

**Why 32 Å**: the rms of the same views by the thickness of the front, and the factor of the density. Between 16 and 64 Å
little changes; a thicker front and a higher factor do much the same. Close up they want a thinner one, zoom 0.3 a thicker:

| View | × 2: 16 Å | 32 | 64 | × 3: 32 Å | 48 | × 4: 24 Å | 32 |
|---|---|---|---|---|---|---|---|
| `postsynstubby_2`, zoom 0.1 | | 9.3 | 9.6 | 9.5 | 10.1 | 10.4 | 10.8 |
| The same, turned | 7.2 | 6.6 | 7.3 | 6.3 | 6.7 | 6.2 | 6.3 |
| The same, 0.03 | 9.8 | 9.6 | 11.2 | 10.7 | 11.7 | 11.6 | 12.0 |
| The same, 0.3 | 14.6 | 12.2 | 9.9 | 11.0 | 10.0 | 10.8 | 10.2 |
| Yeast cell, 0.1 | 19.3 | 19.9 | 20.4 | 19.0 | 19.5 | 18.5 | 18.9 |

## GRID: finished

- **By the material's density** (the author: "to distinguish spacefill and cartoon for example"): 32 Å is that of 0.5, a
  cartoon's 0.1 gives 6.4 Å. Particle targets had 0.2 whatever they are drawn as: now 0.5, a cartoon and balls & sticks a
  fifth of it. The five views of spacefill are as the prototype's (9.5, 6.4, 10.8, 10.8, 19.1). In the viewer's own look
  (ribbons and surfaces close up) the mean level at zoom 0.1 and 0.03 goes from 37 and 35 to 46 and 45: the ribbons lay in
  their own shadow. Without a grid the change from 0.2 to 0.5 shows in none of the five views (rms 0.1 at most); a small
  list without one gets darker, as solid as a structure's spacefill.
- **The page store's comparison culled from behind** failed now and then before this too (one run of six): a pixel of
  color by one level, where two copies' atoms meet at one depth. The test allows two such pixels.
- **Turning**, one ray of 32 steps, 2560 × 1440, WebGPU, ms a frame, two rounds; beside it a fixed 32 Å (no thickness, no
  grid):

| Scene | Zoom | By the grid | Fixed |
|---|---|---|---|
| postsynstubby_2, spheres | 0.3 / 0.1 / 0.03 | 19 / 24 / 24 | 18 / 21 / 22 |
| the same, own look | 0.3 / 0.1 / 0.03 | 17 / 31 / 32 | 18 / 28 / 30 |
| Yeast cell, spheres | 0.3 / 0.1 / 0.03 | 35 / 34 / 30 | 28 / 29 / 28 |
| Four yeast cells, page store | 1 / 0.3 | 36 / 127 to 166 | 35 / 122 |

- **The review** (one, independent) found nothing broken without a grid, and these, fixed with a test each: an image's
  iterations read the canvas's live grid (now a copy of its own, from its start); atoms, beads and ribbons of a list
  shared a material and so a density, on the page store and as meshes (now a material each, `getTargetMaterialId`);
  a shadow ray's dive beneath its own facets counted as hidden space. The density passed within a ray's first pixels
  was looked at late: now there; without a test, no view changes by it. Params say what `thicknessFactor` and
  `shadowThickness` do beside a grid. The five views are the same after it.
- **What the light is held against**: rays cast on the CPU at the atoms as spheres (no hydrogens), 24 to 32 a pixel each
  for ambient light, the light and up to 4 bounces off gray surfaces. By rays of `rayDistance`, as above, or of any
  length: there little is gained, and the widest view loses (rms, today and by the grid):

| Rays | Close | Turned | Closer | Wide | Yeast cell | Mean |
|---|---|---|---|---|---|---|
| 256 Å | 16.1, 9.5 | 9.1, 6.4 | 16.4, 10.8 | 10.8, 10.8 | 27.4, 19.1 | 16.0, 11.3 |
| Any length | 10.0, 10.1 | 9.1, 6.8 | 13.7, 9.1 | 10.6, 12.5 | 22.8, 22.5 | 13.2, 12.2 |

- `webgpu-level-bands-target.test.ts`, a band in the target's own ranges culled by the CPU, failed once of seven runs (3
  pixels of 178 missing in the first view); no illumination in it. Cause not found, nor whether it did before.
- Saved states with `density: 0.2` of a cartoon draw as 0.04: for the changelog at the close.

## With the display's sync off

Asked by the author at the last ("Can you measure with vsync off"): the frames drawn one after the other, at most two
unfinished, three rounds of 80 each; WebGPU, RTX 4070 Ti, 2560 × 1440, one ray of 32 steps, spacefill but the four cells.
Ms a frame, turning; without illumination the viewer's look has its ambient occlusion:

| Scene | Zoom | Without illumination | With |
|---|---|---|---|
| `postsynstubby_2` | 0.3 / 0.1 / 0.03 | 12.2 / 16.4 / 16.5 | 19.1 / 23.8 / 24.0 |
| Yeast cell | 0.3 / 0.1 / 0.03 | 23 / 22 / 23 | 35 / 33 / 32 |
| Four yeast cells, page store | 1 / 0.3 | 38 / 117 | 41 / 126 |

- With the sync on the first read 17.5 without illumination, the display's 60 Hz, and the last 131.
- **Off by a flag alone it is wrong**: without illumination nothing waits, frames pile up and spoil the next figure.
- **Where the time goes** on the GPU, the input, the trace and the denoise of a turning frame: `postsynstubby_2` at 0.3
  about 8, 7 and 1, at 0.1 14, 8 and 1; the yeast cell at 0.3 23, 11 and 1; four of it 120, 9 and 1. Of the input about
  half is culling on the yeast cells; two thirds the raster close up in the first.

## The author's words

- "the combined sphere illu perf work should be done as a slice": this folder.
- "small, both backends, nothing else yet", of MARK, then at Gate 0 "Go as recommended": INPUT and THICK; "rays decided
  by pictures".
- "Revisiting the automatic adjustment should be a separate step in the slice", "along with general quality settings":
  stage 2 of the plan. Of the limit to a slow turn's rays, at Gate 1: "In the quality step".

## Gate 1's figures

Fewer rays while slow frames move: in the quality step. The same model, 2560 × 1440, turning, WebGPU; ms a frame, median
of 7, and the mean difference to 8 rays in levels of 255:

| Zoom | 1 ray | 2 | 4 | 8 |
|---|---|---|---|---|
| 0.3 | 18.9 (5.9) | 21.9 (4.5) | 25.3 (2.9) | 34.2 |
| 0.1 | 32.8 (4.1) | 35.4 (2.9) | 41.8 (1.8) | 53.5 |
| 0.03 | 30.4 (0.8) | 33.1 (0.6) | 38.2 (0.3) | 48.2 |

A ray takes 2.6 to 2.9 ms. A view turns with half of what its last rest climbed to, however slow: 5 after one rest
whose frames were all fast, 8 after two. In this view 16 rays alone take about 43 ms, past the 33 a rest climbs to, so 5
or 6 are expected here (by the rule and these times, not logged): 2 rays then save about 10 ms at zoom 0.1, not the 18
of the table.
