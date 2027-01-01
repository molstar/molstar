# slice-28: shaders compile less, and sooner

## Asked

1. "Slice on shader performance: runtime, precompute, state of variants complexity", with "any todos open".
2. "This is less about runtime perf and more about compile time perf but runtime perf should not suffer".
3. Of the samples of ambient occlusion, shadow steps, bounces and the like as constants: "agreed and this are good
   examples for things that unlikely to change during app use and don't need realtime performance".
4. Of the look: "on a load with a fresh shader cache, switching to illumination for the first time shows black geometry
   for a bit".
5. "do independent review of unreview new code".

## Decided

- A setting that rarely changes stays a constant; no define was made a uniform: the author.
- `idlePrecompile` is a public setting, on in browsers, off in headless: the author ("Agreeed").
- "Add no more settings compiled at rest now": illumination, the effects, the transparency mode and the camera mode are
  all.
- Two small items that save no compile time are cut: the order of color varyings (in the package's TODO) and the check
  of `uDoubleSided`: the author, as recommended.
- Frames not held for the next layer's programs: left out, 0.3 s, as its review found objects missing from frames: the
  author, as recommended. In the TODO, "Canvas".
- While illumination compiles the view goes on without it, not held on the last image: the author, as recommended.
  `packages/graphics/_spec/canvas.md`, section 1.

## Delivered

RTX 4070 Ti, every shader new, unless a row says otherwise.

| Item | What | Commits | Verified by |
|---|---|---|---|
| SWEEP | every program and kernel compiled, a shader error fails | `e35a84765` | both backends, native and in Chrome |
| COUNT | `scripts/shader-compiles.mjs`, `scripts/first-uses.mjs` | `c4a8b9c39` | a second pipeline of the same text costs 1 ms, the first 126 |
| KEYS, GUARD | WebGPU leaves out the defines a variant does not use | `440069a7f` | the sweep's texts 674 to 620; a test holds the count |
| BACKS | the raster in four kernels: fronts or backs, clipped or not | `b71b5c2b0` | 1036 to 272 ms for the first picture |
| IDLE | the likely toggles compiled at rest | `533e8aa56` | illumination's first frame 1072 to 21 ms on WebGPU, 1726 to 21 on WebGL2 (1cbs) |
| RASTER | the density grid's reads in the trace behind a define | `5f688658d` | 1334 to 611 ms without a grid |
| PREDICT | a particle list's programs told by object | `14be2b1e5` | lists nearer to what is drawn |
| PACK | a pack's surface programs told right, no second text by a comment | `d3fe0a5a1`, `35cce5161` | `MG_1184` seen after 1.60 s, 1.88 before |
| The look | no black image while illumination compiles | `c0bbb47e0`, `0bce424ad`, `d197f27fd` | the trace held back, on WebGPU; Struct\* by its own command |

`MG_1184` on WebGPU, original and at the close (medians of 6): seen after 1.80 and 1.43 s, all made after 2.97 and
2.27. The budget for all made, 2.2 s, was met by 1.89 (2.44 the original) and is missed by these: the same two builds
were slower on the later day, for no cause found, the gain the same (23 and 24 %).

Runtime: no scene over 1 % slower but one direct volume by 1.9 %, within its spread; WebGPU's illumination without a
density grid 12 % faster. 414 images on each of WebGL2 and WebGPU as the original's, but for what two runs of it differ
by.

The last gate, on the code merged with `master`: of some 28,800 quick and medium tests of every package two failed, both under
load, and pass alone: a story's of Struct\*, and one of this work's own, which hung on the clock and no longer does. The
heavy tests of graphics, engine and `tests`, the heavy WebGPU ones, and the image cases on seven browser profiles pass.
Not run: the other packages' heavy tests. The work's WebGPU tests pass on a software renderer, which has no sphere
raster.

## Cost

Outside the scaffold 79 files, 4,360 lines added and 447 deleted, 34 of the files tests. No lanes; four reviews by
agents that wrote none of it. Hours were not counted.

## Learned

- The fold-back: merged, its two rules: drawing is looked at with the compiles held back; a fix from the author's look is
  reviewed too.
- The defect the author saw first was older than the work and in no figure of it: a time to the first frame drawn does
  not say that the frame is black. It showed once compiles were held back, frame by frame.
- Its fix, written after the review and passed by every lane, had three faults that only a second review found: the
  view without illumination could itself lack programs, and it waited for any pending work, an image that loads too.
- What a pack's prediction gained was lost for a cartoon drawn as a mesh, a path that the pack does not take.
- Another session's work merged while this one ran, on the same tests: its rule (a drawing test run without a GPU) was
  met at the close.

## Left open

- `packages/graphics/TODO.md`, "Canvas": frames held for the next layer's programs; a commit while frames are held; a
  projection set by the camera alone. "Switching representations": what a list is told by that it is not drawn with.
- On from the start or in a new context, illumination can still be black while a slow compile runs.
- On WebGL a lit view could be drawn unlit for a frame: fixed from reading the code, not reproduced.
- `idle-shader-precompile.md`: its tiers 2 to 4 (themes, layers, representations), not to be taken up for now.
