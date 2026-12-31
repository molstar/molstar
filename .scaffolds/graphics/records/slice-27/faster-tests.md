# slice-27: the graphics tests on Windows, by the thing and not the clock, and cheaper without a GPU

## Asked

- "Fix all the tests that always fail here on windows. Review graphics tests for performance. Make sure they are in
  correct lane and are narrow and targeted. Check GitHub ci for runtimes in a slow no gpu environment."
- "Can still have more comprehensive things in addition in the heavy tests as needed"; "check for time dependent graphics
  tests and see if the time dependence can be dropped by calling more explicit api".
- "also fix scripts/visual-tests.mjs"; "Independent review of new code"; "look into the other 9 test files" that turn the
  sphere raster on; "check The two occasional Windows failures".
- "do a pr via a squash branch".

## Decided

- Every case of a sweep stays on each pull request and is made cheap; not representatives with the rest nightly, and no
  case cut: as recommended. The root `AGENTS.md`, "Tests".
- A WebGPU test's image is of one sample unless it asks for more. The same place.
- A view told late is quiet pending work, which `whenReady` covers; no new API. `packages/graphics/_spec/canvas.md`,
  section 1.
- The full-size versions run nightly in a job of their own, not in the heavy job, which has no Dawn. `tests-heavy.yml`.
- No assignment of files to shards by their time: the slowest is within 1.3 times the mean.
- The heavy lane's older failures: left out, taken up at the end, and dropped again: "Out of scope".
- The fold-back's two rules merged: "Add both rules".

## Delivered

All in the pull request molstar/molstar#2157, the slice's own commits squashed into its first, `76cc7c4dd`.

| What | Commits | Verified by |
|---|---|---|
| Twenty quick tests that always failed on Windows, six of them new with `master`; three scripts that were wrong there themselves | `76cc7c4dd`, `ea42d8483` | the quick lane on Windows; a link to a file, which Windows refuses, by CI alone |
| Levels, picks and pipelines waited for, a stepped clock where time is the subject, in 34 files | `76cc7c4dd` | the source broken in twelve ways, each seen by a test |
| The costliest tests made cheap, those of a second or more medium | `76cc7c4dd` | the table below; the same twelve |
| `--mode webgpu-heavy` and its nightly job | `76cc7c4dd` | the job run once by hand on GitHub |
| `pnpm test:native -- webgpu --software`, the tests without a GPU on Windows | `76cc7c4dd` | the whole lane there in 5.3 min, the same tests failing as by the scratch file before it |
| The raster's tests ask whether it drew; two cases where it had not | `76cc7c4dd` | the raster and the culling broken in seven ways |
| A visual case that throws no longer fails those after it | `76cc7c4dd` | a shader broken: 113 cases failed before, 26 now |
| A splat's bound at one sample | `ea42d8483` | both renderers; CI |

The WebGPU lane on CI, `master` and two runs of the pull request:

| | `master` | First | Last |
|---|---|---|---|
| tests, summed | 2,714 s | 1,973 s | 1,615 s |
| the same by a runner as fast as `master`'s | 2,714 s | 1,755 s | 1,762 s |
| slowest job | 8.2 min | 5.4 min | 4.5 min |
| tests over 20 s, the longest | 23, 46 s | 7, 37 s | 2, 30 s |

So 35 % less, by the files not touched. The plan's targets: under 2,000 s and a slowest job of 6 min are met; no test over
20 s is not.

## Cost

Outside the scaffold 122 files, 2,515 lines added and 1,798 deleted, 94 of the files tests. No lanes; two reviews, the
second by two agents that had written none of it. Hours were not counted.

## Learned

- A GPU hides what fails without one: four faults passed on it every time, among them "two frames alike" taken for
  settled. So a drawing test is run once without a GPU: a principle now, and `--software` for it.
- The gain was estimated as a half and is a third. The estimate stood on the software renderer and on a slower run of
  `master`; the files a change does not touch say how fast a runner was.
- A default changed for all reaches tests that nobody opened: one sample took the raster's check from one and a splat's
  bound from another. The second was seen without a GPU before CI, and wrongly put down to the renderer's driver.
- A test can pass and draw nothing of its subject: the raster's compared impostors with impostors. Seen only because
  breaking the source changed nothing.
- A test split on Windows and skipped there was wrong and seen by CI alone.

## Left open

- `packages/graphics/TODO.md`: six tests that fail on Windows' software renderer and pass on CI's; a plugin on a shared
  context that leaves the surfaces it still shows.
- The illumination tests (`webgpu-hidden-light`, `webgpu-illumination-raster`, `webgpu-illumination`) cost what they did.
- `webgpu-ladder`'s frame times and `webgpu-paged-stages-time` run by hand on a GPU: their bounds do not hold without.
- The heavy lane without WebGPU has failed on each of the thirty nights looked at, in `core`, Seq\* and Struct\*. Not
  looked into to the end, nothing changed: the author.
