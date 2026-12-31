# Findings: slice-27

## Lanes and gates

| Item | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| PATHS | the commit of this row | Fourteen quick tests of `model`, `ui`, `struct`, `seq`, `scripts/workspace`, `apps/docs` and `test-harness`; two of the scripts themselves were wrong on Windows (`ui-sheet-ties.mjs`, `guides.mjs`), not only their tests | none | none | `scripts/refresh-workspace.mjs` compares a path the same way: seen, not changed |
| HELPERS | the commit of this row | `createWebGPUPlugin` at one sample, `drawSettledView`, `identifyRead`, `stepClock` | a far copy under a pixel across missed by one sample: 16 from there on (`samplesFrom`) | none | none |
| TELL | the commit of this row | `createLateTell` in place of three timers | none | none | none |
| WAITS | the commit of this row | 34 files of WebGPU tests; the mutations below | one, by the software renderer (below) | none | none |
| COST | the commit of this row | the option sweeps, targets' cartoons, the page store's slots, the illuminated tiles, the traces, the ladder and eight more files | two, by the software renderer (below) | none | `webgl-illumination`, `color-smoothing-instances` |
| LANES | the commit of this row | the WebGPU tests of a second or more medium, a quick one kept in each file; two files of `packages/graphics` | one, by the quick lane run alone: the medium test made what the quick ones after it read, quick again | none | none |
| HEAVY | the commit of this row | `--mode webgpu-heavy`, a job of its own; the tiles and the traces at full size | none | none | two files by hand, on a GPU |

**Six more came with `master`** (#2156), merged for the pull request: five tests of `cli/app` (four compared paths with `/`, one
makes a link, which Windows refuses without Developer Mode: a test of its own now, skipped there) and `page-files`. That one
was the script's fault: `scripts/esbuild/light.mjs` looked for `/` in paths, and left the particles and the sequence viewer
in the light file on Windows (9.8 of 10.1 MB; under nine tenths now).

## Each converted test still fails for what it is about

The source broken in one place, the tests run, the source put back by its hash:

| Broken | Tests that fail |
|---|---|
| levels never let go | 5 |
| a late tell not tracked | 1 (24 for 0) |
| a store's stages never let go | 5 |
| records never compacted at rest | 2 |
| the raster's chunks never grow | 1 (1,824 for at most 184) |
| a trace cut at 2,048 points | 1 (97 for 0) |
| a warm-up after the canvas is disposed | 1 |
| scratch never released | 1 |
| a store's grids ending before its far surfaces start | 17 of the 20 options |
| a store's far surfaces not drawn | 1 of the 20 options, the same copy in three runs of three; none in five with the source whole |
| a target's molecular surface on the GPU by another probe | 5 (0.19 to 0.31 off the CPU's for 0.15 allowed) |
| a target's cartoon at the coarsest grid always | 3 (0 pixels apart for 200) |

## "Two frames alike" is not "settled"

A loop that ended at two frames alike with nothing newly tracked passed on a GPU and failed four times of four on the
software renderer (4,962 values off): there a finer surface was made within one frame, and the frame after still drew the
one before. The three sleeps it replaced had hidden it. `whenLevelsMade` first, then frames: 17 of 18 at once, the last
by counting the culls that the wait itself makes.

## Without a GPU, on this machine

Windows' software renderer runs Dawn (its adapter forced, four shards of four threads and two workers, as CI has them).
Files left as they were take 1.7 times CI's time by their sum (1.54 to 1.73 over three runs; a test's own from 0.8 to 2.3
times): a guide to what is costly, not CI's time. The sphere raster's 64-bit kernel compiles there in some 100 s, so that feature was hidden and the
raster's tests returned early. Seven tests fail there still, by the driver or for that feature: `ladder` (two popping
sums, 0.01 over), `partial-view` (one pixel for none), `image-tiles`' bloom (a line of 10 for 8), `splat-light` (0.071 for
0.05), `motion-blur` (channels off by one), `level-change` (counts what the raster resolves). None is changed: CI's driver
holds them. **Not so for `splat-light`**, seen on the pull request's first run: its file was not touched, but one sample an
image is the default now, and a peak of 55.50 of 255 is 55 on a GPU and 56 there and on CI. Peaks 196 to 55 (3.564) and 196 to 56
(3.500) are both right, of 3.571 with 0.05 allowed; at 16 samples 195 to 55 on both. 0.1 is allowed now, a length not counted
is 2.6 off.

The WebGPU lane's time on CI, before by its jobs' logs and now estimated from the software renderer by those files:

| | Before | Now |
|---|---|---|
| tests, summed | 2,982 s | about 1,600 s (1,500 to 1,800 by the run) |
| its shards | 1,004, 547, 819, 613 s | 442, 373, 457, 319 s, two workers each |

The lane runs 551 quick tests and 731 medium ones. The slowest shard is 1.15 times the mean: no sequencer (the plan's limit was 1.3).

**CI's own times** (one run of `master` at the commit the pull request began on, the pull request's first and last), by the
jobs' logs:

| | `master` | First | Last |
|---|---|---|---|
| tests, summed | 2,714 s | 1,973 s | 1,615 s |
| the 107 files not touched | 372 s | 418 s (1.12 times) | 341 s (0.92 times) |
| the 66 touched, added or split | 2,342 s | 1,554 s | 1,274 s |
| shards, summed | 743, 462, 751, 758 s | 508, 517, 498, 450 s | 406, 433, 402, 375 s |
| slowest job | 8.2 min | 5.4 min | 4.5 min |
| tests over 20 s, the longest | 23, 46 s | 7, 37 s | 2, 30 s |

A third less by a runner as fast (35 % in both runs), not the half estimated: `master`'s run was faster than the ones the estimate was
taken against, and the software renderer said too little of illumination, whose files gained nothing
(`webgpu-hidden-light`, `webgpu-illumination-raster`, `webgpu-illumination`).

## The heavy lane's WebGPU tests

Run whole on a GPU: 17 tests in 5 files, all pass, 40 s. Their full-size versions: the illuminated tiles at 32
iterations, the 35 traces at 16 samples an image, from the same case lists as the cheap ones.

On the software renderer the bounds of time do not hold, so two files stay out of the job (the reason beside it in
`tests-heavy.yml`): `webgpu-ladder`'s frame times, 2 to 20 times their bound on five of six scenes (a frame is there what it
draws), and `webgpu-paged-stages-time`, a cull 15 % slower for the 10 allowed (one run). They are run by hand, on a GPU.

Not given a full-size version: the option sweeps (every option runs on each pull request, on the surfaces the options
make; more copies or samples show no more of an option), the ladder (its counts and popping are whole as they are).

## The costliest tests: what they paid for

| Paid for | Where | Now |
|---|---|---|
| a scene made anew for each part of a sweep | the blob and molecular options, 7 parts of 20 options | one scene a file, a test an option |
| frames till two alike, to count what a view draws | the ladder | the levels made, then one frame: every count and popping sum the same |
| 300 copies where the grids are told | a target's cartoon | 20 |
| a fine grid where the points are told | the tube of 2,048 points and more | the coarsest |
| 16 samples, a medium surface, a frame of 240² | the levels of color, the page store's parity, the raster's tiled image | one sample, a low one, 160² |
| 32 iterations of light a case | the illuminated tiles | 8, bounds by the figures with the frame's context left out; 32 in the heavy lane |

Left as they are: `webgl-illumination` (51 s) and `color-smoothing-instances` (15 s). Their jobs end within 3.5 min, so a
trim shortens nobody's wait.

## What the whole lane without a GPU showed

- **A count of frames is a clock too.** The canvas's loop at rest drew 200 frames and took the view for finished; on the
  software renderer they ran out before the pipelines were compiled, a frame waiting for one drawing nothing. It waits
  for the pending work before each frame.
- **A worker's context holds what others left.** Two tests that count a target's surfaces found 48 more: the tests of the
  blob surfaces make geometries and keep them, and a plugin disposed with a structure's surface still shown leaves its
  pages (on the TODO before this work; the cause is now beside it). They count from what is held at their start.

## Every lane at the end

On Windows: the quick lane (two runs; the first found the medium test above, and two tests of files not touched failed in
it once, neither in the second run nor alone), the medium lane with native GL and Dawn, the WebGPU lane on the GPU
(1,283 tests) and the heavy WebGPU job's own command pass. Lint and the types too. The heavy lane without WebGPU was not
run: its failures are older and outside this work.

## The review

One, of the whole change. Held and fixed:

| Found | Fixed by |
|---|---|
| a following view's last assertion ran before the pass that steps it to the full pick | waiting till the view is not behind that pick |
| the heavy tests' 600 s never applied: a tag's time wins over its `describe`'s and the command line's | the time by the lane, in `vitest.config.ts` |
| an image pass's samples were no longer released and made again in any test | that test asks for samples |
| the spec said more than `whenReady` does: a view told late is asked for by the next cull | the spec's words |
| a settled view gave up in silence after 8 frames | it throws after 20 |
| an option that fails failed those after it | each case begins with what the last left cleared |
| the wait for levels raised for every later file of the worker | set as a plugin is made, put back after the file |

Not so: timers set before the stepped clock can be cleared while it runs (Vitest's default clears them). Left: the
harness's default wait is shown past Vitest's second, no longer to its 10 s, which took 10 s of the quick lane.

## The second review

Asked by the author, after the first commit: two readers who knew nothing of the first, one of the library, the helpers
and CI, one of the tests. No defect of the library. Each found held against the code and fixed:

| Found | Fixed by |
|---|---|
| one sample by default took the raster's check under samples from a test this work never touched | 16 samples there; see below |
| the scene of the option tests cleared the errors before every case, so late ones were lost | cleared after a failed case alone |
| the heavy WebGPU job passes having run no test | a step that reads the count: `passWithNoTests` is of files, not of tests their tags leave out |
| the stepped clock stopped in silence with timers left | it throws, a test of that |
| the default wait shown past 1.2 s only (the first review's too, then left) | its options tested as a function; the wait itself medium |
| the spec told tests to set times that are constants now | the spec's words |

Left: the two new files of medium tests alone have no quick one; twelve older files are the same.

**The raster's test never drew by the raster.** `webgpu-sphere-resolve` compared impostors with impostors, before this work
too: a merged object is split per instance, and its one instance reached through the near plane. Seen because breaking
the source changed nothing. It draws a plain object now and asks the renderer whether the raster drew. Pixels off, of a
bound of 41, with the source whole and with every sample rastered by the unjittered projection: at one sample 0 and 0,
at 16 samples 1 and 127.

**The other tests that turn the raster on** (24 files), by the pixels it wrote in each draw: in the nine that did not seem
to ask, it draws wherever it is the subject; five prove it in ways of their own. In two others it wrote none, though one
counted its resolves, which are counted where they are empty too:

| Test | Was | Now |
|---|---|---|
| `illumination-raster`, the larger as impostors: copies | every copy above the limit, 0 pixels | 250 of 1,092 |
| the same: atoms | drawn, behind what fills the canvas: seen in the thickness alone | 472 of 1,092 |
| `sphere-raster-split`, copies without room | three copies, their spheres another level's: 0 pixels | 3,396 of 4,618 |

`watchRasterPixels` (`raster-pixels.ts`) counts the pixels; six files and `sphere-resolve` ask it. Each fails with what it
is about broken: the raster's radius 1.1 times (17 to 191 pixels off, 0 whole, of a bound of 12), the object's scale
left out, the first data buffer kept, the impostors leaving out what was not resolved, a copy's marker not read, no
second phase; copies without room left out fail two neighbours of the split's test. No defect of the library: the raster
covers what the impostors do at seven limits from four views (2 pixels of 4,620 off at one).

**Tests that failed by the files before them.** Every lane once more on the commits: six tests of `webgpu-pose-sets`
failed, in the next run nine of `webgpu-between-frames`. They counted every set of poses of the worker's context, and
`webgpu-gpu-culling` leaves four (scenes never cleared); which files share a worker differs by run. All older than this work.

| | Before | Now |
|---|---|---|
| sets `gpu-culling` leaves | 4 | 0 |
| the four files that count sets, with two foreign ones held | 18 of 57 fail | none |
| scratch of an earlier plugin (512 KB) let go by its timer in the middle of a count of bytes (`kernel-data-layers`, seen once, without a GPU) | fails | released as the next plugin begins |

**Failures now and then on Windows**, each by what else runs, each shown with its cause forced:

| | Cause | Before | Now |
|---|---|---|---|
| a worker's access violation, `webgpu-scene-cells` named | a Dawn instance collected while its device works (#2125 keeps it, a day after the entry in the TODO); the file named is the one that runs | without the keeper 3 of 3 runs, other files named | with it 0 of 3 |
| `placed-webgpu` not settled after 30 s | the sequence viewer's code imported within a settle: 1.2 s alone, 11.2 s in a full lane | a settle of 0.8 s: 4 of 10 fail | none: imported with the file |
| `webgpu-pass-target-bytes`, 4 B/px over, once | illumination's quality by the GPU's time: one pixel in four traced, into a target of its own | a GPU of 1 s a frame: fails | passes: no times told |

**The software renderer is an option** of `scripts/native.mjs` (`--software`), the scratch file's by a module found before
`webgpu`: the whole lane there in 5.3 min, six workers, the seven tests above failing as before.

**A case that fails to compile a shader** (`tests/src/visual/framework/runner.ts`), with a shader broken: a pass's fails
its own cases alone, a geometry's every case after it. The volumes' broken, the geometry cases of four profiles: 113
failed, 26 (those that draw volumes) with new canvases after a case that throws.
