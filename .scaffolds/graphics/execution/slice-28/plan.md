# Plan: slice-28

The loop is [the method's](../../../_method/loop.md) with the graphics instance's rules
([principles](../../principles/README.md): the lighter loop); the items are [checklist.md](checklist.md).

Work id `slice-28`. **Shaders compile less, and sooner**: fewer programs for the same scene, the slowest ones cheaper,
the likely next ones compiled before they are asked for. Asked by the author: "Slice on shader performance: runtime,
precompute, state of variants complexity", with "any todos open", then: "This is less about runtime perf and more about
compile time perf but runtime perf should not suffer".

Before it: `slice-25` (large packs open faster), whose load on WebGPU waits for the sphere raster's pipelines, and
`slice-26` (illumination of large models), which made them slower to compile. After it: `slice-7`. It resumes
[idle-shader-precompile.md](../../plans/gl/idle-shader-precompile.md) (not started) and what
[fewer-defines.md](../../plans/gl/fewer-defines.md) and
[shader-compile-time.md](../../plans/gl/shader-compile-time.md) left open.

## The two rules

1. **Runtime does not suffer.** GPU time per pass before and after, both backends, three interleaved rounds; an item that
   makes a scene more than 1 % slower is dropped.
2. **A setting that rarely changes stays a constant**, and compiling when it does change is fine. The author, of the
   samples of ambient occlusion, the steps of shadows, bounces, FXAA's iterations and SMAA's search steps: "good
   examples for things that unlikely to change during app use and don't need realtime performance". By the same rule,
   as read here: the thresholds of FXAA and SMAA, linear color, the environment and the orthographic view stay defines.
   So this work turns no define into a uniform.

## Where it stands

The sweep ran on this branch's base, WebGPU by Dawn in Node; the defines were counted in a build some hours older.

| Source of the sweep (`tests/src/shader-variants`) | Signatures | Canvas props | Pipelines compiled |
|---|---|---|---|
| Presets | 43 | 3 | 372 |
| MolViewSpec documents | 68 | 36 | 301 |
| Mesoscale scenes | 21 | 9 | 171 |
| Each define alone | 302 | 1 | 1,532 |
| Each canvas option alone | 100 | 159 | 3,195 |
| Frames prepared, then drawn | | 207 | 27, then 16 |

These count requests, 5,614 in all, and may count a pipeline twice; the 2,019 of
[shader-compile-time.md](../../plans/gl/shader-compile-time.md) are unique ones, so the two are not compared.

- **WebGPU keeps defines a variant does not use.** WebGL leaves them out (`ignoreDefine`), WebGPU's program key has all.
  In depth, pick and marking of meshes, spheres, cylinders and tubes, 8 defines WebGL ignores are still in the WGSL:
  `dLinearColor`, `dEnvironment`, `dColorType`, `dUsePalette`, `dOverpaint`, `dEmissive`, `dSubstance`, `dCelShaded`.
  With one define changed from a plain baseline, 22 of 52 changes give a mesh's depth the same text and layout under
  another key. Whether Dawn finds them equal itself is not known.
- **The sweep fails, and looks away.** It never compiles 54 registered programs and kernels: 34 of blob surfaces, 9 of
  the page store, 3 that sort splats, `gaussian-splats`, `splat-light`, `clip-ghost`, `hi-z-back`, `hi-z-occluder`,
  `ses-write`, `atoms-gather`, `packed-bonds`. That case logs shader errors and does not fail for them: `cylinders`
  does not compile with `dCylinderSites`, without `dSecondGroup`, with sizes of a texture. No scene draws that
  (`Cylinders.fromSites` sets both); the sweep changes one alone. It runs on demand only.
- **The raster**: its two pipelines take 1.3 to 1.5 s, 0.7 to 0.9 without the branch of the farthest backs
  (`uDepthBack`), which illumination alone draws. `MG_1184` with everything made: 2.55 s, 2.05 to 2.18 before.
- **First uses**: illumination compiles 11 pipelines, the last after 315 ms.

## Done when

- The sweep names and compiles every registered program and kernel, and fails for a shader error.
- On WebGPU, depth, pick and marking have no more programs than on WebGL for the same objects; a test holds the count of
  a fixed list of scenes.
- The raster's first picture waits for no pipeline of illumination's; the budgets below are met.
- After 3 s at rest, illumination and the other camera mode compile nothing at their first use and hold no frame.
- Images are the same on every profile, and no scene is slower (rule 1).

## Stages

All items are the orchestrator's, one after the other.

### Stage 0: figures

- **SWEEP** (small): the 54 covered, by scenes with splats, clip ghosts and the occluder grid, and by kernels in the list;
  `dCylinderSites` changed with `dSecondGroup`, as clip objects with their count; shader errors fail the case; a quick
  test, compiling nothing, that every registered name is in the sweep.
- **COUNT** (small): one way of counting (unique pipelines, unique programs) on both backends, by variant and by canvas
  option; each compile alone and cold, thin sticks and the cylinders' quads too, not timed since they changed; first
  uses cold and warm; WebGL's 900 ms link at illumination's first use; how far a precompile list is over what is drawn
  (about 2.5 times when last counted); rule 1's baseline.
- Gate 1: the figures; what of stages 1 to 3 they do not support is cut.

### Stage 1: fewer programs

- **KEYS** (core): on WebGPU a variant's source and key leave out the defines it does not use, by one rule for both
  backends. Not `dClipObjectCount`: WebGL's is a uniform, WebGPU's a constant that stays. The bind group layouts of an
  object's variants can then differ: CPU time a frame is measured too.
- **GUARD** (small, after KEYS): the count of programs of a fixed list of scenes, by variant and backend, in a test.
- Small, cut at Gate 1 as they save no compile time: color varyings set before `vModelPosition` (in the package's
  TODO); the check of `uDoubleSided` in the mesh's vertex shader (a comment there).

### Stage 2: cheaper programs

- **BACKS** (normal): the raster's farthest backs in a pipeline of their own, compiled with illumination.
- **RASTER** (normal): the 0.7 to 0.9 s that stay, by what in the kernel costs them. Then what else COUNT finds over
  200 ms.

### Stage 3: compiled sooner

- **PREDICT** (small): a type's programs predicted by object, not for its instances together
  (`representation-support.ts`); lists nearer to what is drawn.
- **IDLE** (core): [idle-shader-precompile.md](../../plans/gl/idle-shader-precompile.md), its steps 2 to 4 and of the
  candidates the toggles alone: illumination, effects on or off, the transparency mode, the camera mode. Two compile at
  a time, none while something moves. `idlePrecompile`, an attribute beside `warmUp`: on in browsers, off in headless
  canvases and where `requestIdleCallback` is missing.
- Gate 2: first uses with and without IDLE; whether layers, kernels and representations follow.

### Last

Rule 1's comparison whole, the author's look, the gate, FINALIZE.

## Measurements

| What | Command | Budget | Stage |
|---|---|---|---|
| Programs of depth, pick and marking, WebGPU | the sweep, `SHADER_VARIANTS=1 pnpm native:run -- pnpm test:unit tests/src/shader-variants` | at most WebGL's | 1 |
| The raster's pipelines, cold | COUNT's, alone and with a new profile | 0.9 s, from 1.3 to 1.5 | 2 |
| `MG_1184`, WebGPU, all made | as `slice-25` measured it | 2.2 s, from 2.55 | 2 |
| Illumination, camera mode: first use after 3 s at rest | COUNT's | 0 pipelines, no frame held; from 11 and 315 ms | 3 |
| The longest gap between frames, a drag begun while IDLE compiles | COUNT's | set at Gate 1 | 3 |
| Frame times: the 300k globule, the 60 copies with occlusion, illumination, post-processing, direct volumes | `pnpm benchmark --gpu-timing --filter 'render/*'` | within 1 % | 1 to 3 |
| Frame times: a large pack | `node scripts/frame-times.mjs --pack <file.mspk>` | within 1 % | 1 to 3 |

Nothing else runs on the machine while a time is read.

## Gate 0

Answered by the author:

1. **What it is for**: compile time; runtime must not suffer.
2. **Loop counts** stay constants, by rule 2 ("agreed").
3. **`idlePrecompile`** is a public setting, on in browsers, off in headless ("Agreeed").
4. **Before `slice-7`** ("Agreed to ahead of 7").
5. **From `origin/master`** ("Create from origin/master").

6. **The go to build**, stage 0 first, with commits on this branch, an item each, never a push ("Yes").

## Risks

- KEYS changes what is bound by variant: more bind groups, or a layout an object's variants no longer share.
- A compile in flight cannot be stopped: IDLE can delay one a frame needs by the two before it.
- `slice-27` (tests on Windows) runs beside this. It keeps `scripts/visual-tests.mjs`; `tests/src/shader-variants` is
  this work's. Both write `packages/graphics/TODO.md` and `status.md` at their close.

## Out of scope

Each stays on the TODO or in its plan, with its reason:

- Runtime: conservative depth in WGSL, values by draw moved out of the lighting, the occluder pass's 3 to 5 ms, half
  precision, `strictMath`.
- The shading switches and the layers' presence as uniforms: they cost every frame, or bind textures always.
- A page of the visual tests that goes on after a failed shader: left to `slice-27`.
- The depth bias of caps; float textures and clipping of direct volumes: features.
