# Plan: slice-27

The loop is [loop.md](loop.md); the items are [checklist.md](checklist.md).

Work id `slice-27`. **The graphics tests**: none that always fails on Windows, the WebGPU checks of a pull request at
half their time on a machine without a GPU, no test decided by how fast the machine is. Asked by the author: "Fix all the
tests that always fail here on windows. Review graphics tests for performance. Make sure they are in correct lane and are
narrow and targeted. Check GitHub ci for runtimes in a slow no gpu environment."; and "check for time dependent graphics
tests and see if the time dependence can be dropped by calling more explicit api".

Before it: `slice-25` (large packs open faster). `slice-28` (shader compile time) runs beside it, in other files.

## What is wrong

- **Fourteen quick tests always fail on Windows**, thirteen by comparing paths with `/`, one by the clock.
- **The WebGPU jobs decide how long a pull request waits**, and grew with the tests: 866 tests took 2,074 s in all (the
  slowest job 6 min), 1,267 take 2,984 s (12.6 min). Every other job ends within 3.5 min.
- **What a test pays for and does not ask about**: 16 samples an image, images drawn only to warm up, a fixed count of
  frames to settle, meshes finer than the subject needs.
- **About 80 fixed sleeps or timed polls**: on a slow machine they fail, or skip what they should check.

## Done when

- No quick or medium test always fails on Windows.
- The WebGPU tests take under 2,000 s in all on CI, the slowest job about 6 min, no test over 20 s.
- A graphics test outside the heavy lane waits for the thing, or steps the clock where time is the subject.
- Every case still runs on each pull request; each cheaper test still fails for what it is about.

## Decided

- **The sweeps stay on pull requests, made cheaper** (the author: "Keep all, make cheap"); more comprehensive versions
  may be added to the heavy lane as needed.
- **The heavy lane's failures stay out** (the author): 20 files, none in graphics or the engine.
- **Images are of one sample unless a test asks for more.**
- **A view told late is quiet pending work**, so what waits for a view (`whenReady`) has it told at once. No new API.
- **The clock is stepped where time is the subject**, faked from outside; no clock is passed through the context.
