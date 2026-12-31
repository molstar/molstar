# Plan: shader compile time

## Status

- **Current**: reopened by `slice-28`: with every kernel and pass compiled, 44 WebGPU pipelines take over 200 ms, the
  sphere raster and illumination's trace the longest (Measured again). The raster's kernels are split by what a frame
  draws, the trace compiles the density grid only where one is drawn. Done before: solid-interior cylinders (their cap
  functions at one call site each: WebGPU 955-1327 -> 522 ms). WebGL2's slower slowest programs stay open, ANGLE's side.
- **Why**: the compilers inline every call site with what it calls (FXC on D3D12, ANGLE's on WebGL), so a large function
  reached from several exclusive branches is compiled that many times.

## How to measure

Every unique program of `shaders/coverage` compiled alone, one after the other, with a unique comment in its text, on the
RTX 4070 Ti. Timing pipelines while they compile together misleads: what is queued in one batch reads alike. Nothing else
may run alongside. A WebGPU case's reference page is WebGL2's: both write to what logs the times.

## Measured

- **Clip object count matters little**: slowest pipeline at 1, 2, 4, 8 and 16 objects, ms: WebGPU, cylinders interior 238,
  248, 256, 294, 347, spheres interior 172, 182, 186, 185, 193, without interiors flat; WebGL2, cylinders interior 872,
  851, 875, 972, 988 and 822, 797, 830, 821, 818 in two runs, spheres interior 539, 531, 543, 512, 535.
- **WebGPU**: 2019 pipelines (unique with their state), 103 s in all, median 45 ms, slowest 260 ms, one over 200 ms:
  cylinders with solid interiors and pixel clipping, 260 color, 200 marking, 186 pick; spheres alike 168, 148, 136.
- **WebGL2**: 950 programs, 84 s in all, median 64 ms, slowest 882 ms, 87 over 200 ms. Direct volumes are the most, 25 s
  of 99 programs (median 243 ms, 83 ms on WebGPU).

## Measured again: every pass and kernel too

`node scripts/shader-compiles.mjs --time all` (Chrome, a page alone, each text made unique; the machine otherwise idle).

- **The same text compiles once**: the first pipeline of a text takes 126 ms (median of 70), each further one of it 1 ms
  (134 pipelines), whatever its key, state or targets. So texts are counted, not pipelines, and programs keyed by their
  text would gain nothing.
- **WebGPU**: 1344 pipelines, 146 s, median 106 ms, 44 over 200 ms. The slowest: `sphere-raster-wide` 1277, `trace`
  1256, `sphere-raster` 1209, `paged-cull` 507, cylinders for DPOIT 424, `instance-copy` 351, spheres for tracing 324.
- **WebGL2**: 503 programs, 54 s, median 88 ms, 38 over 200 ms. The slowest: `trace` 1421, cylinders for DPOIT 884.
- **The sphere raster** by what a kernel holds (medians of 3, ms): all 1036; the fronts without clipping 272; the
  farthest backs without clipping 276. So it is four kernels: fronts or backs, clipped or not, each compiled when first
  drawn. Measured as built, both widths: 208 to 236 without clipping, 648 to 783 with. Frames before and after (the
  raster's scenes, medians of 3 rounds): the same or faster.
- **`trace`** (WebGPU, medians of 3, ms): as it was 1334; without the density grid's reads 611; without shadow rays 809;
  one call of `rayMarch` for all bounces 790; one call and no grid 448. The grid is behind `dDensityGrid` now. Two calls
  stay: the second's bounds are the first bounce's own, an eighth of a frame's time (`_spec/effects.md`).

- **A pack opened** (`MG_1184`, WebGPU, every shader new, medians of 6 runs in swapped order): everything made after
  3.48 s, 2.41 with the raster's kernels split; the first picture as before (0.27, 0.29 s). WebGL2 has no raster: 6.6 s
  both.
- **When the pack is first seen** (the same, medians of 6 runs, by the canvas's pixels): 1.86 s, 1.77 with the kernels
  split. With its surfaces' programs told right too, 1.60 against 1.88 (runs of their own, the machine slower), and
  everything made no later. Two causes: the surfaces' signatures lacked the classes and the band by fragment, so their
  programs were compiled when first drawn; a define named in a comment made a second text. The frames held for the
  second layer's programs cost another 0.3 s (the package's TODO, Canvas).
- **No gain**: asking for all layers' programs before the second update (4 runs, without that hold: the same, the
  longest gap 291 → 338 ms).

## Dropped

- `clipExit`'s intervals computed once per object, not within its loops: no gain (cylinders 955 -> 1251 ms, spheres 328
  -> 324 ms, WebGL2 unchanged).
- Noise (`fbm`), wiggle, FXAA and marching cubes: far from the 200 ms worth pursuing.
- Spheres' cap functions: one call site each already in the color, pick and marking variants, the back cap behind
  `dRenderVariant_depth`.
- Cylinders' back cap compiled into the depth variant only: three runs each, WebGPU 252 -> 224 ms, WebGL2 862 -> 865 ms.
  Too little for another branch of the preprocessor.
- Direct volumes by forward differences instead of central: three runs each, WebGL2 231 -> 232 ms, WebGPU 96 -> 93 ms.
  The doubled reads cost no compile time.

## Not reproduced

About 6 s (WebGPU, 3 s on WebGL2) with an empty cache for a scene of solid interiors with pixel clipping, seen once; no
pipeline takes close to that, and it did not come back. In the same period `renderer/clipping/impostor-interior` stalled
in the GPU process for minutes and `renderer/marking/direct-volume` drew wrongly on WebGPU, repeatably. All three are gone
on the same commits and the same Chrome, without a reboot: the machine's state, by inference. If it comes back, before a
reboot: `chrome://gpu`, the GPU process's stack, a run at a known commit.

## Open

- Why WebGL2 takes 2.5-3.5 times WebGPU on the slowest programs (solid-interior cylinders 862 against 252 ms, direct
  volumes 231 against 92 ms), though about the same at the median: ANGLE's translation, not inlining the shaders avoid.

## What a change must show

Only branches merged so that one call site remains, where one branch runs anyway; work moved ahead of an early exit needs
a runtime measurement. Compile time clearly better, repeated with fresh text; frame time unchanged on the matching
benchmark; images identical before and after.
