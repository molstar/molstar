# State: slice-28

Branch: `graphics/slice-28`, from `origin/master` at `5f99b8120`. `master` merged at `97daff2b2`. Local, nothing pushed.

## Where it stands

Closed: every gate, the author's look ([plan.md](plan.md)). Every item is committed, a commit each.

- **SWEEP**: done. Every program and kernel compiles on WebGPU, every program on native WebGL but `hi-z` and
  `splat-light` (WebGL2 only) and `hi-z-occluder` (never drawn there); in Chrome on both. Shader errors fail. A source
  takes 2 to 4 minutes.
- **COUNT**: `scripts/shader-compiles.mjs` (what compiles, by content; each alone) and `scripts/first-uses.mjs` (the
  viewer, a setting's first use). The figures are in [shader-compile-time.md](../../plans/gl/shader-compile-time.md).
  A second pipeline of the same text costs 1 ms, the first 126, so texts count.
- **KEYS**: WebGPU leaves out the defines a variant does not use, by WebGL's rule. The sweep's texts 674 → 620; pick 70
  → 51, marking 72 → 52, depth 56 → 41.
- **GUARD**: `program-count.test.ts`; fails on the code before KEYS.
- **BACKS**, with the raster's part of **RASTER**: four kernels in place of one (fronts or backs, clipped or not): 1036
  → 272 ms for the first picture.
- **RASTER**, the trace: the density grid behind `dDensityGrid`: 1334 → 611 ms without a grid.
- **IDLE**: the toggles compiled at rest (`packages/graphics/_spec/canvas.md` §5). The first frame of illumination after
  a rest: 1072 → 21 ms on WebGPU, 1726 → 21 on WebGL2 (cold, 1cbs).
- **PREDICT**: a particle list's programs told by the instances of each object, as its renderables decide.
- **PACK**, not in the plan: a pack's surface programs told right, no second text by a define in a comment. `MG_1184`
  is seen after 1.60 s, 1.88 before. Left out: frames not held for the next layer's programs, 0.3 s more, as its review
  found objects missing from frames (the package's TODO).

- **From LOOK**: illumination turned on with nothing compiled was black after the hold's second, on the original too: the
  view goes on without it till it is compiled (`_spec/canvas.md` §1). On from the start, a slow compile can still be black.

Found on the way: a precompile list has no direct volume on WebGL1 (its step count is a define there, from the data).
WebGL's emissive variant ignores x-ray shading.

## Checked

- One review (KEYS to PREDICT, reading only): its findings are fixed, each with a test. The quick and medium tests of
  graphics, engine and `tests` pass but for the next item; every sweep, lint, the workspace's check; each patch alone
  typechecks. 414 images on both backends differ as two runs of the original do.
- Two more reviews, of what was new after it: 11 findings, the important ones fixed, two small ones on the TODO.
- **Runtime** (medians of 4 to 13 rounds): the raster's scenes, post-processing, direct volumes, a large pack's frames
  (8.7, 3.3 ms), the mesoscale model illuminated at most 1 % slower; on WebGPU illumination without a density grid 12 %
  faster, one direct volume 1.9 % slower, within its spread.
- **Compile time**: `MG_1184` on WebGPU, all made as slice-25 measured it: 1.89 s, 2.44 before (budget 2.2), on a later
  day 2.27 and 2.97; every shader new 2.41 s, 3.48 before; on WebGL2 as before, 6.6 s.

## Next

Nothing. The [fold-back](foldback.md)'s two rules are merged; what is open is in `packages/graphics/TODO.md`. No further
settings are compiled at rest for now (the author's decision).

Closed: records/slice-28/shaders-sooner.md
