# Plan: Modular passes and effects

## Status

In progress: steps 0–10, 12–16 and 20 done, 11 measured (its programs per context not needed), 17 and 18 deferred, 19
moved to [material-layers.md](material-layers.md), 21 and 22 done. Priority: the composition interface and video export, after
the effect chain they build on (steps 0–10). Shadow maps deferred: kept possible, not planned in steps. Joined with an
outside review (views, frames and products, §2): its additions are taken in, the decisions they change are open below.
Reviewed against the code: the corrections are in, the choices the review raised are open below. Goals: new scene
features (transmission with IOR and thickness; shadow maps later) and screen effects (chromatic aberration, motion blur,
screen-space reflections, custom ones) added as modules, each optional to bundle and optional to compile and allocate;
the passes callable per view, into an output the caller gives, so that many views share one context and a host can draw
between them; compositing: labels, annotations and other GUI drawn by the host, not through `Canvas3D` but over a small
overlay interface (§2); video export rendered and encoded without the CPU round trip it takes now (§3). The material
layers as kinds (once §7 and step 19 here) are a plan of their own: [material-layers.md](material-layers.md).

## Today

The code before the plan (the starting point of the steps; their changes are in Steps and the Design's "Built" and
"decided" notes; the code is the truth for what is built): a `toDrawingBuffer` argument, one static effect set,
programs in the backends' tables, history in the passes, video export through the CPU.

### Passes

- `DrawPass` owns and constructs every pass up front: WBOIT, DPOIT, marking, `PostprocessingPass` (SSAO, shadow,
  outline, bloom, background), `AntialiasingPass` (FXAA, SMAA, CAS), DOF, volume (`passes/draw.ts:47-160`). `Passes`
  adds pick, multi-sample and illumination; every `ImagePass` builds a second set (`passes/image.ts:105-115`).
- The order is hand-written: `planEye`, `_renderBlended`/`_renderWboit`/`_renderDpoit` and `_renderOutput`
  (`draw.ts:521-824`) choose targets by flags (`postprocessingEnabled`, `antialiasingEnabled`, `dofEnabled`, …), and
  `getColorTarget` repeats the chain's order. `IlluminationPass` has a second copy of the output chain (outline, SSAO,
  bloom, background, antialiasing, DOF, marking) that reaches into `drawPass.postprocessing.*`
  (`illumination.ts:185-290, 460-680`).
- One compose program (`postprocessing`) folds SSAO, screen-space shadows, outlines, bloom, fog and the background
  into the scene color, switched by defines (`postprocessing.ts:40-82`).
- Props are one static `PostprocessingParams` (`postprocessing.ts:142-215`); `limitToSupported` turns off the effects
  the backend lacks, effect by effect (`supported-props.ts`).
- Programs: GLSL by name in a module-level map filled at import of `gl/webgl/programs.ts` (`registerGlslProgram`);
  WGSL in a module-level registry too (`gl/webgpu/shader/program-registry.ts`, `registerWgslProgram`). Both are
  global, not per context. Every effect's sources ship with its backend; `check:backend-bundles` keeps the backends
  apart, nothing keeps effects apart.
- Compile: WebGL render items create their programs on construction (`webgl/render-item.ts:541-544`,
  `resources.program`), so building `DrawPass` starts compiling every effect's quad program, used or not. WebGPU
  creates pipelines on request (`pipeline-readiness.md`).
- Memory: pass targets already take storage only when written and are released when the plan stops using them
  ([pass-targets.md](pass-targets.md)). What is left is the JS objects, render items, uniform buffers and, on
  WebGL, the programs.
- The renderer's passes are a closed union (`Renderer.Pass`, `renderer.ts:576-593`) over a `PassDraws` table, and
  render variants a closed set (`color`, `pick`, `depth`, `marking`, `emissive`, `tracing`; `render-item.ts:23`): every
  geometry program is written for each variant on both backends.
- Lights are directions in view space (`renderer.ts:1171-1180`): they turn with the camera, so a shadow map would
  have to be drawn again on every rotation.
- The existing `shadow` effect is a screen-space ray march over the opaque depth ("Simplistic shadows").
- Multi-sampling runs the whole draw plan per sample, antialiasing, CAS and DOF included (`multi-sample.ts:201, 284,
  309`); antialiasing on every sample is decided ([graphics-review.md](graphics-review.md) P5: the average without it
  has feathery edges at level 2). Illumination in an image pass runs its whole output chain per iteration and
  averages the results (`illumination.ts` `renderMultiSample`). An effect runs per sample under both.
- Of the quads of the longest plan (14 render passes, 9 quads, of 71 distinct plans over 192 effect combinations,
  recorded on the fake WebGL context), only FXAA and CAS go colour to colour; SSAO, its blurs, outlines and shadows
  read depth or their own output, compose and DOF read both.
- `PassBuilder` has `begin`, `renderer`, `quad`, `clear`: no compute. `prepare` lists its kernels by hand (culling,
  sphere raster, denoise; `prepare.ts:271-285`); a compute effect would bypass it. `b.drawing` guards are on 133
  lines of `passes/`: a missing one is a silent bug under `prepare`.

### Output, frame, views

- Output: `toDrawingBuffer` on 60 lines of `passes/`, `'drawing-buffer'` in 6 passes and `pass-targets.ts`.
  `Framebuffer` targets exist; a texture from outside does not. WebGPU's `createWebGPUContext` takes an outside
  device and runs without a canvas; `Canvas3DContext.fromGraphics` takes a canvas, though the headless renderer
  already builds a context without a visible one.
- `RenderContext` (`canvas3d/util.ts`) has `renderer`, `camera` (a `StereoCamera` per eye in stereo and XR), `scene`,
  `helper`, `frame` (the cull cache's token: the name is taken) and `occlusion`.
- Depth: tested `GREATER` against depth cleared to 0 (reversed-Z); on WebGL the clip range set to 0–1 once
  (`EXT_clip_control`) and never reset. The helpers' overlay (gizmos, axes) draws after DOF when DOF is on
  (`draw.ts:777`), so DOF does not blur it.
- Reads: `createTextureReader` (`gl/texture-reader.ts`) reads rectangles synchronously or asynchronously on both
  backends (pick, Hi-Z), in `rgba8` or `r32f`: not a depth-stencil format. `Canvas3D.identify` answers a point or a
  ray from the pick pass, whose ids are drawn lazily, at its own reduced resolution. On the fast path the opaque
  depth texture may hold an earlier frame's depth.
- Frame: `flush` at the end of `DrawPass.plan` (`draw.ts:805`, so once per multi-sample sample), of illumination
  (`illumination.ts:420`) and of marking's redraw (`marking.ts:431`); WebGPU submits in a microtask after the first
  encoder (`webgpu/context.ts:1012`).
- Views: `Passes` is per `Canvas3DContext` (several `Canvas3D` on one context share it), but frame-to-frame state is
  split: `sampleIndex` per `Canvas3D` (`MultiSampleHelper`); the colour and compose targets on the shared
  `MultiSamplePass`; the accumulate target, the compose target (the average) and `_iteration` on the shared
  `IlluminationPass` and its tracing; marking's `base` on the shared `MarkingPass`. No previous view-projection is
  kept anywhere. Two views on one context accumulating at once write each other's history (read from the code, not
  run).
- Rectangles: passes set viewport and scissor by hand, some `uBounds` (`ssao.ts`, …); FXAA, SMAA, CAS and bloom take
  no bounds and sample their whole input, so two views in one target would bleed into each other there. `plan` takes
  no rectangle.
- Results: members of `DrawPass`, no encodings stated (depth reversed-Z or packed RGBA, colour premultiplied rgba8;
  `linearTosRGB` is defined in `common.glsl.ts` and never called, so colour is display-referred).
- Kept results: marking's redraw over `base` is the one case; `ImagePass` builds a second full set of passes.
- `limitToSupported` returns the names of what it turned off (`supported-props.ts:37`); the callers log them.
- Idle: `isIdle` is set by a tick that found nothing to do; a tick with `manualDraw` never finds that, so a host
  driving the loop never sees it.

### Video export

`encodeVideoAnimation` (`extensions/video-export/src/encoder.ts`), per frame, all serial:

- `loop.tick` (`manualDraw`: the canvas does not draw), then `ImagePass.getImageData` on the screenshot helper's
  image pass: `setSize`, then `render`, which runs `prepare` every frame (the background updated, the plan walked,
  `whenReady` awaited).
- The image pass draws with multi-sampling `'on'` at `sampleLevel` 4 where float targets exist, else 2
  (`viewport-screenshot.ts` `createPass`): 16 (or 4) full scene renders per video frame, SSAO in each
  (`reuseOcclusion: false`), and the whole chain per sample, FXAA or SMAA, CAS and DOF included. Illumination, when
  on, traces its iterations per frame instead, the chain per iteration.
- Read back: `readRenderTarget` (WebGL a blocking `readPixels` and `flipY` on the CPU; WebGPU a copy, `mapAsync`, the
  bgra swap), `divideByAlpha` on the CPU, a copy into `Uint8ClampedArray` for an `ImageData`, then Mediabunny's
  `VideoSample` over the RGBA bytes (it copies them), a `VideoFrame` made from them (one more copy, uploaded again
  for a hardware encoder). `source.add` is awaited, but it resolves once the frame is queued, not encoded: encoding
  already overlaps the next frame's render, bounded by the encoder's queue.
- No canvas element on the way: Mediabunny draws into an `OffscreenCanvas` only for transforms (size, crop, flip),
  which the backend does not set. An asynchronous reader exists for both backends (`createTextureReader`, above) and
  is not used here.
- Measured (`benchmark.mjs --filter 'video/*'`, `tests/src/benchmark/video.ts`: 7qpd as cartoon and ball-and-stick,
  default postprocessing, 1920×1080, mp4/avc, RTX 4070 Ti), ms per frame, WebGL2 / WebGPU:

  | Stage                                          | Level 4     | Level 2     | Samples off |
  | ---------------------------------------------- | ----------- | ----------- | ----------- |
  | tick, prepare                                  | 0.3 / 0.3   | 0.3 / 0.3   | 0.3 / 0.3   |
  | samples (the render, the GPU done)             | 10.1 / 10.4 | 4.8 / 6.1   | 1.6 / 4.3   |
  | readback (`readRenderTarget`)                  | 10.3 / 5.7  | 10.8 / 6.0  | 10.3 / 6.7  |
  | CPU (`divideByAlpha`, the `ImageData` copy)    | 21.0 / 20.2 | 21.5 / 21.2 | 21.1 / 21.8 |
  | encode (`addFrame` awaited), finalize per frame | 9.4 / 8.3   | 10.1 / 8.7  | 10.6 / 9.4  |
  | frame                                          | 51.3 / 45.3 | 47.5 / 42.7 | 44.0 / 42.1 |

  The CPU trip is three quarters of a frame and `divideByAlpha` alone about 40% (three divisions a pixel, also by an
  alpha of 1); the samples are a fifth, prepared state costs nothing worth saving. A heavier scene moves weight to the
  samples; this one is the default view of a medium entry.

### Material layers

In [material-layers.md](material-layers.md) (Today).

## Design

### 1. Screen effects as modules

An effect is a descriptor, not a field of `DrawPass`:

The sketch as designed; the code's shapes are in `effects/effect.ts` (`param`, the groups of `EffectStage`, `classes`,
`after`, `before`, `reads` of `FrameProductKey`, `programs` and `programsFor`; `EffectIO.view` in place of
`previousView` and `history`; no `writes` or `createHistory` yet).

```ts
interface ScreenEffect<P extends PD.Params, H = undefined> {
  readonly id: string;                      // also its props key
  readonly params: P;
  readonly stage: 'image' | 'antialias' | 'final'; // 'compose' is internal (below)
  readonly order: number;                   // within the stage, ties broken by id
  readonly phase?: 'sample' | 'output';     // default 'sample': per accumulation sample, as today
  readonly reads: readonly ProductKey[];    // 'depthOpaque' | 'depthTransparent' | 'normals' | …
  readonly previousView?: boolean;          // needs the previous view-projection (the view's history, §2)
  readonly writes?: readonly ProductDecl[]; // products it adds, with kind and encoding
  readonly programs: readonly EffectProgram[]; // ShaderCode with the sources per backend (§4)
  isEnabled(props: PD.Values<P>, scene: Scene): boolean;
  create(ctx: EffectContext): EffectInstance<P, H>; // transient targets through `PassTargets`
  createHistory?(ctx: EffectContext): H;    // per view and eye (§2)
}
interface EffectInstance<P extends PD.Params, H> {
  plan(b: EffectBuilder, io: EffectIO<H>, props: PD.Values<P>): void; // reads io.input, writes io.output
  setSize(w: number, h: number): void;
  dispose(): void;
}
interface EffectIO<H> {
  readonly input: Texture;
  readonly output: RenderPassTarget;
  readonly products: Products;              // §2
  readonly viewport: Viewport;
  readonly camera: ICamera;                 // this sample's or eye's, jittered under multi-sampling
  readonly scene: Scene;                    // bounds, for DOF's focus and the like
  readonly previousView?: Mat4;             // when declared; absent on a view's first frame
  readonly history: H;
}
```

- **`EffectBuilder`**, not `PassBuilder`: the effect's narrow face of it (no `Renderer.Pass`, no
  `ComputeRenderable<any>`), with a `fullscreen` helper (render state, viewport, scissor, clear, quad) and
  `updateBounds` for `uBounds`, so most effects never test `b.drawing`. A `compute(kernel)` call on both builders: `prepare` collects kernels as it collects
  pipelines (the hand lists in `prepare.ts` go), and an effect needing compute is unsupported where there is none.
  Chromatic aberration is the test that it is wide enough.
- **`phase`.** `'sample'` effects run per accumulation sample (multi-sampling's samples, illumination's iterations),
  `'output'` effects once on the accumulated image. Antialiasing stays per sample (P5, decided: in the live view,
  stills and video); DOF and CAS run at `'output'`, DOF per sample where something is drawn over the image after it
  (`phaseOf`: the helpers' overlay, the screen layer); new effects choose.
- **`compose` is internal.** Its slots are closed (the compose program stays in core), so an outside effect cannot
  use the stage: SSAO, shadows, outlines and bloom are compose producers inside graphics, not `ScreenEffect`s of the
  public API. Opened later if a slot API is designed.
- **Declarations checked in debug** (open, not built): a `PassBuilder` decorator comparing declared reads and writes
  with targets begun and textures bound (as `createTargetCollector` does for writes), warning (bound is not read:
  compose binds more).
- **Replacing a built-in**: `effects.replace(effect)` (by its id); `add` of another descriptor of a listed id is an
  error, the same one again counted.

- **One chain for every output path.** The draw pass and illumination produce the scene color and the products
  (§2); an `EffectChain` plans the enabled effects in stage order over them, ping-ponging between chain targets from
  `PassTargets` (the last writes the view's output), then marking presents. `_renderOutput`,
  `getColorTarget` and illumination's copy of the chain become the chain's. Why: one place decides the targets, and a
  new effect works under illumination, multi-sampling and image passes without edits there.
- **Stages.** `compose`: producers whose result the compose program folds into the scene (SSAO, screen-space or
  mapped shadows, outlines, bloom); the compose program and its slots stay one program (they interact: occlusion
  before fog, outlines over transparency, bloom over the background) and stay in core: its slot code is small, the
  producers are the cost. `optics`, `color`, `look` (the image groups, `ImageStages`): full-screen passes on the
  composed image (DOF, motion blur, grading, chromatic aberration, SSR, custom). Then the helpers' overlay (gizmos,
  axes; internal, not an effect), so the image groups do not blur it. `antialias`: FXAA or SMAA (one). `final`: CAS.
  The order before the plan is the default's.
- **Order** (decided, step 20): by group, then class constraints, then the user's priority, then id. A fixed number
  per descriptor (`order`, today) is arbitrary between effects of different authors; constraints by effect id need
  each extension to know the others'. Modelled on the standard chains (Unreal, Unity HDRP: camera optics, light,
  colour, lens and film look, antialiasing, sharpening and grain), the meaning of an effect places it.
  - **Groups**, fixed, the stages of the chain: `image` split into `optics` (DOF, motion blur), `color` (exposure,
    tone, grading) and `look` (chromatic aberration, vignette, distortion), then `antialias`, `final` (CAS, grain,
    dither). They keep the invariants (antialiasing after colour, sharpening last), no constraint crosses them, so no
    cycle does; the helpers' overlay before `antialias` (where `image` ended). Bloom stays a compose producer.
  - **Classes**, not unique, an open vocabulary: an effect declares its classes (standard ones documented: `focus`,
    `motion`, `glow`, `tone`, `grade`, `fringe`, `distortion`, `vignette`, `grain`, `antialias`, `sharpen`) and
    `after`/`before` lists of classes, ordering it within its group (a topological sort). An extension refers to
    meaning, not to other effects' ids; a class no listed effect has constrains nothing. A cycle (two extensions
    contradicting) drops the edges of the effect listed last, with a warning.
  - **Priority**, the user's: a map in the canvas props (`postprocessing.priority`, by effect id; empty: the
    descriptor's `order`), breaking what the constraints leave open; kept in snapshots, set in the settings
    (advanced). It cannot override a constraint or a group: the effect authors' orders stay.
  - **Id**: last, deterministic.
  - **The resolved order is shown** (`EffectList.screen`, the settings): a priority that moves nothing is seen to be
    decided by a constraint or the group.
- **One quad per effect**, no fusion of cheap effects into one program for now: a quad over an rgba8 target is a read
  and a write per pixel; fusing brings back define combinations. Revisit if measured.
- **Inputs on demand.** An effect declares what it reads; the chain makes it available: `normals` runs the tracing
  input pass (normals and emissive, already a G-buffer) unless illumination did; `previousView` keeps the last frame's
  view-projection (without jitter) and time in `EffectIO.view` (`ViewHistory.previous`). Every chain pass reads within
  the view's rectangle (`uBounds`, FXAA, SMAA, CAS and bloom included), so views sharing a target do not bleed. Built: the
  transparent depth drawn where an enabled effect of the view's chain reads it (`readsProduct`, DOF and an outside
  effect alike); the depth is drawn wherever the chain draws; `normals` is not a product yet.
- **A list per view.** Each `Canvas3D` has its effects in an `EffectList` (`Canvas3D.effects`: `add`, `remove`,
  `replace`, `has`, an event on change), the compose producers among them (internal descriptors, listed as the
  effects are); the instances and programs are the context's, one per descriptor, shared by its canvases, and the
  chain and the compose program draw the list of the view planned (`RenderContext.effects`). Why per view, not per
  context: plugins and canvases sharing a context never conflict (no effect registered twice), a behavior adding
  an effect reaches its own canvas only, and the props are per canvas already; the views' state is theirs since
  step 13. An `ImagePass` draws its canvas's list. What is listed is up to the app: the plugin lists its spec's
  effects and behaviors add or remove effects at runtime, as they do for other providers
  ([../../designs/plugin-composition.md](../../designs/plugin-composition.md)); `DefaultCanvasEffects`
  (`@molstar/graphics/canvas3d/effects/default`) is today's set, the default where none is given. An effect not
  listed is neither bundled (unless imported elsewhere) nor run. Built-in and outside effects are listed the same
  way. The optional passes (§4) are per context: single objects of the context's `Passes`, each canvas's props
  choosing among those composed.
- **Props built from the list.** `postprocessing` is a group generated from the listed effects
  (`getCanvas3DParams(list)`), keyed by effect id, rebuilt on change; the list's event tells UIs and the plugin's
  canvas params to rebuild. The built-in effects keep their ids and param shapes, so snapshots, MVS and the UIs keep
  their paths when the defaults are listed. Props of an effect not listed are kept as given (in `Canvas3D.props`)
  and applied when it is listed (snapshots load before behaviors run; `EffectList.apply`, the value turned off where
  drawn, an effect's off value being its `PD.MappedStatic`'s `off`); `limitToSupported` turns off listed effects
  whose programs the backend lacks, from the descriptors (`programs`, or `programsFor` its value's: FXAA's or
  SMAA's) instead of its hand list, returning their ids.
- **Public API.** `ScreenEffect`, `EffectInstance`, `EffectBuilder`, `EffectIO`, the products, the effect list,
  `PassTargets` and the program registries (`registerGlslProgram`, `registerWgslProgram`, `gl/extend/*`) are public:
  effects are written outside the workspace. They get docs
  (`apps/docs`, v6) and example effects in an extension package (`packages/extensions/screen-effects`: chromatic
  aberration and motion blur, step 16). Stable from 6.0: the example effects are written against them before the
  release, to find what they lack while they can still change.

### 2. Views, frames and products

No render graph: no edges and no compile step, order is the code's (`PassBuilder`'s single plan already gives what a
graph's setup gives). Walking a plan costs 3–5 µs and about 3 KB, and [pass-targets.md](pass-targets.md) leaves little
to alias (22–66 MiB of 252 MiB at 1872×1536; WebGL cannot alias across texture objects): nothing to cache or compile.
Taken from render graphs: declared inputs and outputs and lifetime classes.

- **A view frame**: `RenderContext` grows `output` (the drawing buffer, a target, or a wrapped outside texture),
  `history`, `frameId` (a counter per view; `frame` is the cull cache's token already), `effects`, `phase` and `view`
  (`EffectView`: the frame's time and view-projections), replacing `toDrawingBuffer` and the implicit canvas; the
  rectangle stays the camera's viewport. One type, not a second `ViewFrame` beside `RenderContext`.
- **Products** (step 3): `DrawPass.plan` (and illumination) return a table of what this frame drew: `get(key)` →
  `{ texture, kind: 'color' | 'depth' | 'normal' | 'id' | 'data', encoding, frameId }`, the encoding naming
  premultiplied rgba8, reversed-Z float, packed depth. A product the frame did not draw is absent, not a texture
  holding an earlier frame (the fast path's opaque depth). Effects add theirs (`writes`). Ids are not drawn per
  frame (the pick pass is lazy, at reduced resolution): they are a query (below), not a product. Raw depth compares
  only under one projection (`updateClip` fits near and far to the scene): a host reads the view's matrices or
  linear depth.
- **Lifetimes.**

  | Class | Owner | Lasts | Today |
  | --- | --- | --- | --- |
  | transient | `PassTargets`, per context and size | a frame; storage released when unused | every chain and scene target |
  | history | `ViewHistory`, per view | across frames, until the view goes | multi-sample's average and seed; illumination's iteration and averages; tracing's; the previous view-projection |
  | imported | the caller | the caller's | the drawing buffer; an outside colour and depth |
  | kept | the caller, after asking to keep one | until released | marking's `base`, a view's last frame |

  N views share one transient set sized to the largest; only history multiplies, and only for views that accumulate.
  Marking's base is shared: the last view's samples are finished before another view draws (`Passes.claim`). The kept
  lifetime is not built (open).
  Budgets callable: `releaseNow` beside the 1 s schedule, byte counts per view.
- **Frame scope**: `graphics.beginFrame({ encoder? })` / `endFrame()`; the flushes stay per sample (measured, step 6:
  a flush hands the sample to the GPU while the next is recorded; one a frame left the GPU idle until the last). On
  WebGL bookkeeping only. On WebGPU an optional caller's `GPUCommandEncoder` (`FrameScopeOptions`): the whole frame
  recorded into it, nothing submitted by the context; the caller submits it after `endFrame`, before the context is
  used again, which the context takes as the submit. The per-submit bookkeeping holds (prototyped, step 6): the
  uniform ring grows within a submission and is uploaded at `endFrame`; render bundles and the mid-frame copies
  record in order; releases and page reclaims wait for the caller's submit. Reads started in the frame copy into the
  encoder and map once the context is used again (a frame later at most: the readers poll); awaited reads throw
  inside the scope (they could not resolve); a queue write (upload) inside it lands before the whole encoder (warned
  in debug), as does a host's `writeBuffer` inside a callback.
- **Outside output**: `graphics.wrapTarget({ color, depth?, width?, height?, stencil? })` (or `{ framebuffer, width,
  height, stencil? }` on WebGL) returning a `RenderTarget` over an outside texture (a `GPUTexture`, its size and format
  its own, or on WebGL a texture or framebuffer of the context: raw handles carry no size or stencil, so they are
  given), `Canvas3D.setOutput` drawing frames into it, and `Canvas3DContext` without a canvas (the headless
  renderer's, generalized). Only the drawing buffer is drawn into directly (its depth is the scene's); a target gets
  the finished image, as the drawing buffer does under marking, until a target's depth can stand in (step 8). On
  WebGL a host's own calls leave the cached render state stale: the composition interface resets it (below). A new
  format recompiles pipelines (`describeTarget` keys them), so the format may be fixed at context creation.
- **Public calls**: the default frame is one caller of exported parts, an embedder another (step 15: the draw pass's
  `planFrame`, `planScene`, `planHelpers`, `planOutput`, `planAfterChain`, `presentMarking`; a host's frame by
  `renderView({ plan })`):

  ```ts
  function planView(b: PassBuilder, view: RenderContext, props: Props) {
    const products = pipeline.scene.plan(b, view, props); // draw or illumination
    pipeline.helpers.plan(b, view, products);
    pipeline.chain.plan(b, view, products, props);
    pipeline.marking.present(b, view, products, props);
  }
  ```

  Multi-sampling and illumination are callers too: the scene and the `'sample'` effects per sample, the `'output'`
  effects once. A host's layer after the chain or after marking is drawn between the calls; one inside the scene
  (`'afterOpaque'`) or inside a sample is a callback of the part, not a seam.

What it allows besides compositing: many viewers on one context (a grid of search results, a notebook), several views
of one structure, figures and video at a fixed size from one code path (no second set in `ImagePass`), hover over a
still image (kept products), XR owned by the host, temporal effects (`previousView` has an owner), gizmos with the
depth product.

**The overlay interface.** Labels, annotations, measurement lines and GUI are the host's, drawn by its own code (DOM,
a 2D canvas, its own WebGL or WebGPU renderer), not as render objects of `Canvas3D`. What it needs from Mol\*, and no
more:

- **The frame drawn**: an event per drawn frame of a view with its camera (view and projection without jitter, near
  and far as `updateClip` fitted them, viewport, pixel ratio; per eye in stereo and XR). Marking's redraws (hover)
  are frames too. Enough for anything drawn over or beside the molecule: the host projects its anchors. Both
  backends; overlays stacked as elements.
- **Depth and ids at points**: `queryDepth(points)` and `queryIds(points)`, batched, asynchronous, both from one
  read of the pick pass at its resolution (`PickHelper.query`): the ids and the view depth (the distance along the
  view direction, an eye's in stereo), so the host need not know an encoding. Not from the depth product: the fast
  path draws straight to the drawing buffer and has none; the pick pass is on every path and backend. What is not
  pickable hides nothing there. `queryIds` is the batched, asynchronous form of `identify`. Enough to hide or fade a
  label behind the molecule and to resolve a click across layers. Both backends.
- **The depth product and a layer slot**: the host's draws in the same frame, depth-tested against the scene's depth
  per pixel, inside the scene (between opaque and transparent), between the scene and the chain, or after the chain.
  Over the composition interface below, on both backends.

**The composition interface.** Arbitrary composition both ways with a host that knows WebGL or WebGPU and nothing of
Mol\*: every type in it is the platform's (`WebGL2RenderingContext` or `WebGLRenderingContext`, `WebGLTexture`,
`WebGLFramebuffer`, `GPUDevice`, `GPUCommandEncoder`, `GPUTexture`, `Float32Array` matrices, plain rectangles and
numbers), none of `GraphicsContext`, `RenderTarget` or `Texture`. One entry (`createCanvas3DComposition(canvas)`,
`canvas3d/composition.ts`, a module of its own so a viewer not composing bundles none of it; `Canvas3D.layers` holds
the callbacks in Mol\*'s types), the same shape on both backends with the raw handles differing.

- **Sharing**: Mol\* on the host's context or device, as today (`createContext(gl)`, `createWebGPUContext(device)`),
  and the host on Mol\*'s (`composition.raw`: the `gl` or the `device`). Sharing is what makes per-pixel depth and
  same-frame order possible; without it, transfer (below).
- **Into Mol\***: the host gives raw textures for Mol\* to read (an imported product: colour, depth with its
  encoding declared, on the context or device) or to draw into (the output, `wrapTarget` over a raw
  texture or framebuffer). And a layer callback at a named point of the frame, called with the raw handles of that
  point: the target (WebGL a framebuffer and viewport; WebGPU the encoder and the colour and depth views, with formats
  and sample count), the frame's camera (the sample's, the eye's: called per eye), and the products' textures. The
  host draws with its own code; the points are places in the plans (`LayerPoint`, `Canvas3DLayers`), callbacks of
  the public parts once the default frame is written on them (step 15), the contract the same. The points
  (`GraphicsContext.hostDraw` hands the target over; drawing only, nothing prepared for them):

  | Point           | Draws into                                                   | Host content gets                                                                                                       |
  | --------------- | ------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------- |
  | `'afterOpaque'` | the scene's colour and opaque depth (written)                | Mol\*'s transparency over it, then SSAO, outlines, fog, the chain; per sample                                           |
  | `'afterScene'`  | the scene's image after DOF, with the helpers' overlay; depth read-only | depth-tested against Mol\*; never blurred; antialiased as the overlay (the image effects per sample while it is drawn) |
  | `'afterChain'`  | the finished image before marking stores `base`; depth read-only | depth-tested against Mol\*; kept across hover redraws, highlights over it; once a frame (on the average)              |
  | `'afterFrame'`  | the output after marking, no depth                           | over the finished frame; called again after every marking redraw (hover)                                                |

  `'afterOpaque'` is inside the scene: in every transparency mode after the opaque pass (and its second culling
  phase) and before the transparent depth pass, so blended, WBOIT and DPOIT all treat the host's opaque content as
  Mol\*'s (occluding by the opaque depth, seen through the transparent); in the blended path the transparent pass
  begins again after it. Not where depth is packed into a colour target (no depth textures): the packed depth pass
  would miss it. Under illumination it draws into the transparent layer with the traced scene's depth read-only (the
  tracing reads that depth on every iteration), composited over the trace: no shadows or global illumination on it,
  Mol\*'s transparency over it also where it is in front; with the input (once per restart). No `'beforeScene'`:
  `'afterOpaque'` gives what it would, the order within the opaque pass aside. Where multi-sampling or illumination
  would draw `'afterChain'` into an accumulating target (the compose target), the average is copied first; the lazy
  first temporal frame is not lazy then. Images (`getImagePass`) draw the layers too, `'afterFrame'` aside.
- **Depth conventions** stated, not left to the host: reversed-Z, the test `GREATER`, depth cleared to 0; on WebGL
  the clip range 0–1 (`EXT_clip_control`, set once by Mol\*, set again after a host's calls); the depth format per
  backend; the projections handed over converted to the context's clip depth (`GraphicsContext.depthRangeConversion`,
  `CompositionCamera.clipDepth`), with the near and far of this frame: the host's depth compares with Mol\*'s as
  written. The planes are fitted to the scene: content outside its bounds is clipped unless the host fixes them
  (`Camera.setFixedClip`).
- **Out of Mol\***: the products as raw textures with their encodings (colour premultiplied rgba8, depth reversed-Z
  float or packed), valid for the frame they belong to (`frameId`), their storage while the `generation` holds
  (`GraphicsContext.rawTexture`); kept beyond it: not built (the kept lifetime, open). For a host on another
  context or device, transfer: `composition.transfer()` gives an `ImageBitmap` of the last frame: of the drawing
  buffer a copy taken in the frame's task (`createImageBitmap` of the canvas, a GPU copy, both backends), of an
  output target a readback. Order through the browser: an `ImageBitmap` is complete when given. No depth: it cannot
  travel as packed colour (premultiplied alpha corrupts the packing); a host on another context asks for depth at
  points (`queryDepth`). An `OffscreenCanvas` output on the device is step 9's.
- **WebGL state**: Mol\* caches GL state (`webgl/state.ts`: program, enables, blend, depth, stencil, masks, viewport,
  scissor, vertex attributes, uniform buffers, bound textures; the WebGL context's bindings). Around a host's
  callback (by `hostDraw` itself), or after any host call between frames (the host's: `composition.invalidateState()`),
  the cache is reset: every cached value unknown, so the next set applies; the vertex array unbound, the scissor test
  as Mol\* last set it, the clip control and provoking vertex set again. Mol\* hands over a documented state
  (`WebGLHostDrawTarget`: no program, no vertex array, the framebuffer bound, viewport and scissor at its rectangle,
  blend, depth and stencil tests, cull and scissor test off, the colour mask on, the depth mask by the access). State
  Mol\* never sets is assumed at its default, the host leaving it so (sampler objects, the depth range, polygon offset,
  dithering, sample coverage, the line width, the pack alignment), listed there; the unpack pixel store is Mol\*'s, set
  before each upload (`UNPACK_ALIGNMENT` 1, not the default). A reset costs a set of every cached state once; per
  callback and per host call between frames, not per draw. Checked by a visual case changing every cached state at
  every point (`composition/state-reset`): the frame with it and the one after, the bytes of Mol\*'s own.
- **WebGPU state**: none shared but the encoder and the queue. Inside a callback the host records passes on the given
  encoder (Mol\* has none open); outside, its own encoders submit in its order. Mol\*'s microtask submit is off in a
  frame scope; `endFrame` submits (or leaves it to the caller's encoder, under the frame scope's limits above);
  completion through `waitForGpuCommandsComplete`, not a promise per frame (a fence, on WebGL1 a `readPixels`).
- **Sync with what `Canvas3D` does.** Already there: `tick(t, { manualDraw })` and `requestDraw` (the host drives the
  loop), `didDraw` (a timestamp only), `commited`, `resized`, `contextChanged`, `wake` and `isIdle`, `prepare`.
  Added:
  - frame events with their payload: `frameStarted` and `frameDrawn` (the view, its camera without jitter, per eye,
    the rectangle, the products drawn, `frameId`), beside the timestamp-only `didDraw`;
  - `wantsFrames`: whether the view needs further ticks without changes: drawing (temporal multi-sampling,
    illumination converging, an animation) and pending work a tick completes (hover picks, Hi-Z and other
    asynchronous reads, programs compiling), with progress. A host driving the loop ticks while it is true. `isIdle`
    fixed to hold under `manualDraw` too, or replaced by it;
  - `renderView(view)`: one frame of a view drawn now, synchronously recorded, for a host's own loop (the default
    `tick` a caller of it);
  - resource generations: a product's texture changes on resize, release, backend switch or lost context; each
    product carries a generation and `productsChanged` fires, so a host holding raw handles re-reads them, never
    reuses a stale one (`contextChanged` already says when everything goes);
  - camera in: the host sets a view's camera per frame through the snapshot (`Camera.setState`; linked cameras,
    its own scene's), the clip planes fitted by Mol\* reported back (the frame events' views), or fixed by the host
    (`Camera.setFixedClip`) so both depths compare raw. Raw view and projection matrices from the host (host-owned
    XR) with the composition interface (step 8).
- **Limits stated**: host transparent content is not sorted or weighted with Mol\*'s (the transparency modes are
  closed): drawn at `'afterScene'` it lies over Mol\*'s transparency, depth-tested by the opaque depth only; picking
  and marking do not see host content (`queryIds` answers Mol\*'s ids, the host resolves its own); depth is
  single-sample against antialiased colour after the scene, edges may fringe by a pixel; the host's formats must be
  the declared ones or a pipeline compiles for them (WebGPU keys by format).

A canvas copy (`drawImage`, `copyExternalImageToTexture`) composites colour without depth; sharing a context or device
is for depth per pixel and same-frame order; transfer is the route between contexts.

### 3. Video export

- **Prepared per frame, as now**: `prepare` measured at 0.25 ms a frame, not worth versioning.
- **Straight alpha on the GPU**: an opaque frame needs no division (alpha 255: premultiplied equals straight); where
  alpha is kept (a transparent background, VP9 with alpha, PNG), a last quad of the image pass divides by alpha and
  flips into the rgba8 target read back, from the accumulation's float target where there is one (before the 8-bit
  rounding: less banding at low alpha than today's division after it; transparent images change, judged by eye).
  The CPU division stays for paths without that quad (headless, a readback elsewhere), skipping alpha 255.
- **Pipelined**: frame `i + 1` renders while frame `i` reads back; two colour targets in turn, read through
  `createTextureReader` (asynchronous on both backends, synchronous where it cannot be), not a reader of its own.
  Encoding overlaps already (`source.add` resolves when queued); the export waits on the encoder's queue size
  instead, so memory stays bounded. The gain is the read's overlap: measured in step 0 before it is counted on.
  Measured in step 1: none (the encoder's work holds the GPU process), not taken.
- **Less CPU**: no `divideByAlpha` on the CPU (above), the flip in that quad, no `ImageData` copy (the backends
  take bytes); the `VideoFrame` made from the read bytes directly where the backend allows, not a `VideoSample`
  copy first.
- **Fewer samples**: antialiasing stays per sample (P5); CAS and DOF to `phase: 'output'` (§1) if the comparison
  allows, run once per video frame; SSAO reused across samples where the comparison allows; the sample level a video
  option, not the screenshot's.
- **No readback, WebGPU**: the output (§2) an `OffscreenCanvas` configured on the same device at the video's size,
  `new VideoFrame(canvas, { timestamp })` straight to the encoder: the frame stays on the GPU. A canvas here is the
  fast route: `VideoFrame` takes a canvas, not a `GPUTexture`. Opaque frames only: VP9 with alpha goes through the
  CPU in the encoder path anyway, and keeps the readback. A crop becomes the camera's (a sub-rectangle of the
  projection rendered at the video's size), not Mediabunny's crop transform, which would draw through a 2D canvas.
  WebGL cannot do this without drawing into the visible canvas (one context, one canvas): it keeps the pipelined
  readback. The WASM backend and headless keep the readback too.

### 4. Optional to bundle

- Programs per module, not per context (decided: `GraphicsContext.registerProgram` not needed): the module-level
  registries (`registerGlslProgram`, `registerWgslProgram`) stay, the passes' and effects' programs registered by
  their own modules (below). What per context would add is only isolation of two plugins on one page registering
  different programs under one name; the bundling goal is met without it.
- Sources per backend, resolved at build time: a pass's programs registered by its modules of each backend
  (`passes/programs/<x>.glsl-programs.ts`, `<x>.wgsl-programs.ts`, imported by the pass, registering through
  `gl/extend/*`; the backends' tables keep the geometry and core programs); the backend-set builds resolve the other
  backend's modules to an empty stub (`getBackendSetPlugin` next to `getBackendSetAlias`, by file suffix). Outside
  builds that don't use the plugin bundle both, as they bundle both backends today. Not `import()` on first enable: the
  app builds are single files, and enabling would turn async.
- `check:backend-bundles` checks the antialiasing modes apart: a Canvas3D of WebGPU and FXAA only has no SMAA code
  (its lookup images, `smaa-lookup.ts`), one of WebGL and SMAA only no FXAA code; the other effects' absence is the
  slim bundle's check (below).
- **A minimal viewer**, the acceptance target: the slim plugin (`examples/slim-plugin`, checked by
  `scripts/workspace/slim-bundle.mjs` against `slim-exclusions.json`, split ESM and single file) with no effect
  registered and the optional passes left out bundles none of: the effects (DOF, FXAA, SMAA, CAS, bloom), the compose
  producers (SSAO, outline, shadow: optional to register as the effects are, not only to enable), the optional
  passes (WBOIT, DPOIT, the volume pass, the clip ghost, illumination with tracing and the denoiser, multi-sample) and
  the default lists; marking stays (below). Why: a viewer that shows a structure pays for no effect or pass it never
  draws.
- **Passes composed as effects are listed**: `Passes` and the draw pass take the optional passes from what the app
  composes (a pass set per context, beside the effect lists), not by import. Absent, each falls back as an unsupported
  one does today: the transparency modes to blended (`resolveTransparency`), multi-sampling off, illumination
  unsupported, volumes at full resolution in the transparency mode, no clip ghost; their props kept, as an unlisted
  effect's, not reported by `limitToSupported`.
- **Marking stays required** (decided, measured): without the pass, marks would be drawn in the material (as with
  `marking.enabled` off: `isMaterialColorMarker`) and a hover would be a full frame (no `base` to redraw over). Its
  bytes: 36 KiB of the slim bundle (step 11). The hover without it (`marking/postsyn-zoom-hover-*-material`, PetWorld
  zoomed, 1280x720, RTX 4070 Ti; WebGL2 / WebGPU, against the redraw): back to back 10.7 / 1.36 ms against 0.50 / 0.88,
  at idle clocks 14.8 / 6.29 against 1.97 / 4.72, multi-sampled 26.2 / 4.16 against 0.81 / 1.19; rotating the same
  (9.68 / 2.04 against 9.82 / 2.34). Why kept: on WebGL2 a hover would cost a frame bound by the CPU (submit 10.4 ms),
  multi-sampled more than a frame at 60 Hz, for 1% of the slim bundle; the marks in the material also lose the
  outline and the ghost edges.

### 5. Optional to compile and allocate

- Instances are created when the effect is first enabled (`create`), not with the draw pass: no render items, so on
  WebGL no programs compiled for effects never turned on. Kept once made, not disposed: their targets' storage is
  released by `PassTargets` when unused (a second after the last props change), their programs are cached per
  context; disposing them would gain their render items only, and a producer released would need its compose slots
  set back to the null textures.
- `prepare` plans the chain like any pass (`PassBuilder`), creating instances for hypothetical props as needed (kept
  where the props are not applied, as above); precompile lists cover effect programs as they cover the compose
  program now, and kernels through `compute` (§1).
- The same holds for the non-effect passes that are optional: DPOIT and WBOIT, illumination and tracing,
  multi-sample, volume, the clip ghost: created on first use, and left out of a bundle that does not compose them
  (§4). Marking is required: made with the draw pass, its programs linked with the first structure.

### 6. Scene features: renderer passes and variants

Transmission and shadow maps change how geometry draws, so they are not screen effects. The render variants stay a
closed set (each variant is a program per geometry per backend); new renderer passes are added to the union.

**Shadow maps**, deferred: not in the steps; what the steps build keeps room for them as sketched here
(`shadow: 'screen-space' | 'map' | 'off'`; today's `'on'` read as `'screen-space'`).

- A depth map per shadowing light (the first light by default), an orthographic light camera fitted to the scene's
  bounding sphere (molecular scenes are bounded: no cascades), drawn with the `depth` variant (impostors ray-cast in
  it; orthographic through `uIsOrtho`) in a new renderer pass `shadowDepth`, frustum-culled on the CPU by the light
  camera (the GPU culling's Hi-Z is the main camera's).
- Applied deferred, in the compose program: the world position from depth into light space, PCF over the map,
  darkening as the screen-space shadows do. No geometry program changes; a slot of the compose stage. Forward
  application per light in the lit programs (correct per-light diffuse and specular, transparent surfaces shadowed)
  is a later option: a global texture with `usedIf` and a global define that doubles the lit programs.
- Cost: a depth pass of the scene per light whenever the scene or the light's world direction changes, which with
  view-space lights is every rotation; measured before ([sphere-depth-prepass.md](sphere-depth-prepass.md) found a
  depth-only pass about as costly as the impostors without lighting). A light option fixed to the world would make
  the map static while the camera moves.

**Transmission** (`transmission`, `ior`, `thickness`).

- Per object and per group: material uniforms `uTransmission`, `uIor`, `uThickness` (`Material` extended,
  `BaseGeometry` params), and a transmission layer kind ([material-layers.md](material-layers.md)) mixing over them as substance does over the material.
- Drawn in a new renderer pass `transmission` after the opaque pass: a draw fact `Transmissive` keeps them out of the
  opaque pass; before it, the opaque color is copied into a backdrop target (with mips for rough transmission). The
  color variant under `dTransmission` refracts the view ray by the IOR at the surface normal, offsets the backdrop
  lookup by the refracted ray over the thickness, attenuates by the object color (Beer–Lambert) and mixes by Fresnel
  with the lit surface. Thickness: the uniform, or measured: analytic chords for sphere and cylinder impostors, the
  back-face depth for meshes (tracing's `depthOpaqueBack` pass already draws it).
- Transmissive surfaces write depth and count as opaque for the passes after (SSAO, outlines, transparency). What is
  behind them is opaque only: transparent objects behind glass are not seen through it (as in other real-time
  renderers). Illumination refracting in the trace is separate and later.
- Colored transmission in blended transparency without a backdrop is
  [dual-source-blending.md](dual-source-blending.md)'s candidate 1, a cheaper and lesser alternative.

**New screen effects** (modules of §1, in the `image` stage, `phase: 'output'` unless measured otherwise):

- Chromatic aberration: radial per-channel offsets, one quad; the first effect written outside the built-ins (the
  screen-effects extension), the check that the interface suffices.
- Motion blur: outside the built-ins too (the same extension: it needs the view's history and time, not internal
  products), camera motion only, reprojecting depth with the previous view-projection from the view's history
  (no velocity target), timed by the view's `time`. Skipped
  while the camera is still, so accumulation (temporal multi-sampling, illumination) is unaffected. Object motion
  (animations, trajectories) needs a velocity output from the geometry programs: not planned.
- Screen-space reflections: built in (it reads the tracing G-buffer, internal), reads `normals` and depth, marches in
  screen space, weighted by roughness and metalness. The tracing G-buffer has no roughness or metalness: it needs a
  channel there (both backends' tracing outputs). Off under illumination, which traces reflections already.

### 7. Material layers as kinds

Moved to [material-layers.md](material-layers.md) (Design).

## Steps

The effect chain first, so that what composition and video add (the layer points, effects once per frame) is written
once, in the chain, not first in today's two copies of the output chain; then composition and video (the priority);
then the rest. Each step lands with rendering intact; steps 2, 3, 6 and the chain's moves in step 4 change no image.

**Video, first and independent**

0. Measure: a video export's frame split by stage at 1080p with the default video settings, on both backends (done:
   the `video/*` benchmark cases, Today). The cost of a full WebGL state reset against a frame is measured in step 8,
   where the reset is written (none exists to time).
1. Video and images without the refactor (§3): no division on opaque frames; where needed, the division by alpha
   and the flip on the GPU at the image pass's end; pipelined over two targets through `createTextureReader`, the
   encoder's queue as back-pressure; no `ImageData` copy. Measured against step 0. Done: the GPU copy (division
   where transparent, rows stored top-down, `dUnpremultiply`/`dTopDown`), read by `createTextureReader` (`topDown`),
   no `ImageData` copy: a 1080p frame 51.3 → 21.6 ms on WebGL2, 45.3 → 23.8 ms on WebGPU, the read 31 → 2.3 and
   26 → 5.3 ms; opaque images unchanged, transparent ones within 2 levels (rounding instead of truncation). Then
   the `VideoFrame` made from the read bytes, their buffer transferred (Mediabunny's sample from bytes copied them
   twice): 21.6 → 18.1 and 23.8 → 20.0 ms, the first frame decoded the same as before. Not taken: the pipelining
   (the next frame rendered while the last encodes gains nothing on either encoder: the encoder's work holds the GPU
   process, the main thread idle meanwhile); the encoder's hardware hint stays automatic (`prefer-hardware` was
   3.5 ms faster on Windows, the same encoder, but without the software fallback).

**The chain**

2. Output as a parameter: `toDrawingBuffer` becomes the view's `output` inside the plans; `RenderContext` gets
   `viewport`, `output`, `time` and `frameId`; `wrapTarget` over a raw texture or framebuffer with its size and
   stencil; `Canvas3DContext` without a canvas (the headless renderer's, generalized). Done: `RenderContext.output`
   (`'drawing-buffer'`, a `RenderTarget`, or none: the image left in the passes' targets), the drawing buffer alone
   drawn into directly, a target given the finished image as the drawing buffer is under marking (no image changed:
   the visual suite against the last commit's); `wrapTarget` (a `GPUTexture`; a WebGL texture, its framebuffer made
   on first bind, or framebuffer; `readRenderTarget` reads it); `Canvas3D.setOutput` (prepare plans for it: a new
   format's pipelines); `Canvas3DContext.fromGraphicsWithoutCanvas`, the headless renderer's moved. Checked by frames
   into a wrapped texture against the drawing buffer's: headless on Dawn byte-identical (multi-sampling off and on,
   marking and its redraw), and the visual `overlay/passes/*-output` cases on both backends (within a level; WebGPU
   against WebGL2). `viewport` and `time` wait for what reads them (steps 4 and 7): unread, they would only be kept
   in step; `frameId` came with step 3.
3. Products: `DrawPass.plan` and illumination return the table of what the frame drew, with encodings, `frameId`
   and generations; `productsChanged`. The getters stay until step 4 no longer needs them. Done: `FrameProducts`
   (`passes/products.ts`): `color` (the image before marking, marking's base), `depth` (opaque, the helpers' in it
   where drawn), `transparentDepth`, `ssao`, `ssaoTransparent`, each with kind, encoding, `frameId` and generation;
   one reused table per pass (no allocation per frame), filled only while drawing (preparing returns the last).
   Multi-sampling's: its average as `color`, the rest the last sample's (jittered); illumination's: the iteration's
   image, the depth with the frame of the input it traces. Generations by `PassTargets.generationOf` (a texture's
   storage resized or released); `RenderContext.frameId` from `Canvas3D` (a counter of the frames of the scene, not
   marking's redraws); `Canvas3D.products` and `productsChanged` (other textures, generations or encodings than the
   last announced). The Hi-Z levels read `depth`'s presence in place of `opaqueDepthDrawn`. Found by the test: an
   image copied into the drawing buffer is in a target too (`color` present), not only an offscreen one. Checked
   headless on Dawn (the products against the passes' targets per mode, illumination's kept input, the
   announcements) and by the visual post-processing, overlay, transparency, multi-sample and illumination cases
   against step 2's (no image changed).
4. `ScreenEffect`, `EffectBuilder`, `EffectChain` with `EffectIO` and `phase` (`'sample'` for all); CAS and FXAA
   moved first, then SMAA, DOF, bloom, and SSAO, outline and shadow as compose producers; the helpers' overlay after
   the `image` stage; bounds for every chain pass; illumination's output on the chain: one output chain, not two.
   `compute` on `PassBuilder`, the hand-listed kernels in `prepare` replaced. Guarded by the visual suite's
   postprocessing subset with illumination and multi-sample cases added (it has none), and
   `webgpu-pass-target-bytes`.
   In slices, each changing no image: (a) the framework and antialiasing, sharpening; (b) DOF and the helpers'
   overlay; (c) bloom; (d) SSAO, outline and shadow as compose producers; (e) illumination's output on the one chain;
   (f) bounds for every chain pass, `compute`. (a) done: `ScreenEffect`, `EffectInstance`, `EffectIO`,
   `EffectBuilder` (`PassEffectBuilder`, `fullscreen`), `EffectChain` (`canvas3d/effects/`; stages, order, the last
   into the output, the others alternating between two chain targets) with `DefaultEffects`; `AntialiasingEffect`
   (FXAA, SMAA: one effect, its props key `antialiasing`) and `SharpeningEffect` (CAS) replace `AntialiasingPass` in
   the draw pass, illumination and marking (its antialias stage only); one param definition per effect (`param`, its
   value at `postprocessing[id]`: the built-ins' props are mapped values, not groups). The guard: the visual
   `postprocessing/{multi-sample,illumination,illumination-multi-sample}/*` and `combined/dof-fxaa-cas` cases;
   against images of the commit before, the post-processing, overlay, transparency, multi-sample and illumination
   cases unchanged. (b) done: `DofEffect` (stage `image`, reads `depth` and `transparentDepth`), `DofPass` without a
   target of its own; the helpers' overlay the chain's `afterImage` (after the last `image` effect, over its result:
   a chain target where that is last and the output the drawing buffer, returned for the caller to copy), before the
   chain where no `image` effect draws; `plan` returns where the result is. The chain reads the products while
   preparing too: each pass fills a planned table every plan, its `products` copied from it when a frame was drawn
   (illumination: when an iteration's image was). Under illumination the DOF result now lies in a `nearest` chain
   target, not the `linear` output target, before SMAA: no image changed. Checked against the same images. (c) done:
   the compose producers (`canvas3d/effects/compose.ts`, internal): `ComposeProducer` (`isActive`, `create`,
   `compositesBackground`), its instance planning with the renderer (`PassBuilder`) and binding its slot into the
   compose program of the path drawing (`bind`: the draw pass's post-processing, illumination's compose),
   `ComposeIO` (what differs between the paths: the colour read, fogged or lit, the transparent layer read, the
   transparent depth cleared), `ComposeProducers` owned by `PostprocessingPass` (`DefaultComposeProducers`).
   `BloomProducer` first: `PostprocessingPass.bloom`, `DrawPass._renderBloom` and illumination's copy of it gone,
   `renderEmissiveBloom` now `renderEmissive` into a target given. Guarded by two new cases,
   `postprocessing/bloom/illumination-{luminosity,emissive}` (none covered bloom under illumination), against images
   of the commit before; the subset above unchanged. (d) done: `OcclusionProducer` (SSAO), `OutlineProducer`,
   `ShadowProducer`; `ComposeScope` (the path, `ignoreOutline`) decides with the props what draws: under
   illumination SSAO of the transparent layer only, drawn in its `input` phase (once per input, the iterations reuse
   it), outlines unless ignored, no shadows (traced); the draw pass's samples after the first reuse the occlusion
   (`reuseOcclusion`). `PostprocessingPass` keeps the compose program and the background; marking's SSAO shading
   and the `ssao` products from the producer's (`ComposeProducerInstance.products`). Found by the sharded visual run
   (WebGPU threw on a null texture, WebGL read zeros in `occlusion/multi-scale-full-resolution`): a texture swapped
   into a compose program needs its update, a render item reads its textures then; a headless test did not
   reproduce it (the program updated by other changes first). Guarded by
   `postprocessing/{occlusion/illumination-transparent,outline/illumination-ignored}` (new), against images of the
   commit before; the subset above unchanged. (e) done: `DrawPass.planChain`, the one output chain over a composed
   image, called by the draw pass and illumination: the effects, the overlay after the image stage, the last into the
   output (the drawing buffer, a target, the chain's), the image copied into the drawing buffer where no effect draws;
   it returns where the image is. Illumination keeps its compose, the ghost and the overlay before the chain where no
   image effect draws (with the draw pass's helpers: `_renderHelpers`). Found by the products test: an image copied into
   the drawing buffer stays the `color` product. Against the same images, unchanged. (f) in two, `compute` done:
   `PassBuilder.compute(kernels, run)` (and `EffectBuilder`'s): drawing runs, preparing compiles the kernels, the target
   collector skips; illumination's denoiser through it. The renderer's kernels go with its pipelines: `collect`'s
   `kernels` gathers what drawing the objects dispatches (a culler's, `GraphicsRenderable.cullKernels`; the sphere
   raster's with the opaque pass's resolves), a signature's its own (`getSignatureKernels`: a culler's, the Gaussian
   splats' sort where compute shaders run it); the prepare builder compiles each set once, as pending work (a promise of
   its own made the warm-up's frames a microtask late). `prepare`'s hand lists gone; the warm-up now compiles the
   scene's kernels too. Checked headless (the precompile test: the sphere raster's and the denoiser's kernels too) and
   by the renderer, overlay, fallback, merged, raster and compute cases against the commit before (unchanged; a blank
   render once a run, of another case each run and at the commit before too, is the sharded harness). Bounds done: FXAA,
   SMAA (its three passes), CAS, the bloom's blurs and composite and, found by the new stereo cases, the outlines read
   within the view (`uBounds`, `updateBounds`): every read of a rendered texture clamped to the view inset by half a
   texel of the texture read (the blur's input, each bloom level: their own sizes), so a view filling its target reads
   as the clamp to the edge did. Cases `postprocessing/stereo/*` (the chains above, bloom; side-by-side eyes sharing the
   targets): against the shaders before, the seam column alone changes (FXAA's alpha; the outline drawn down the seam on
   WebGL, read from the other eye's undrawn half, not on WebGPU, gone on both); the subset above and the renderer,
   overlay and merged cases unchanged. Step 4 done.
5. Video samples (§3): CAS and DOF to `phase: 'output'` under image comparison (still and video frames,
   multi-sampled, WebGL and WebGPU); antialiasing stays per sample (P5); SSAO reuse measured; the sample level a
   video option. CAS done: `EffectPhase`, `EffectChainIO.phase` and `RenderContext.phase` (`'sample'`: the draw pass
   draws a sample, its chain without the `output` effects); multi-sampling (both modes, per eye) and illumination's
   multi-sampling run the `output` effects on the average into their colour or output target (no copy where they
   draw); without accumulation the chain is unchanged. Judged by eye at level 2 against CAS per sample (the
   `postprocessing/{multi-sample,illumination-multi-sample}/*-cas` cases, the only ones changed): sharper edges,
   taken. DOF done: once on the average with the last sample's depths (`DrawPass.plannedProducts`, also preparing),
   the helpers' overlay after it; but where the overlay is drawn, `image` effects run per sample whatever their phase
   (the chain's `phaseOf`): drawn once after DOF, unjittered and after the per-sample antialiasing, the overlay was
   visibly aliased (judged by eye, `overlay/passes/dof-multi-sample`, new); antialiasing the finished image again
   would blur the scene twice. The scene's DOF cases under multi-sampling change on edges only. SSAO reuse measured
   (`video/1080p{,-level-2}-reuse-occlusion`, ms a frame WebGL2 / WebGPU): level 4 21.5 / 24.3 → 20.5 / 24.0 (the
   samples 7.9 / 9.1 → 7.3 / 8.4), level 2 17.2 / 19.8 → 17.2 / 19.5; not taken, video keeps SSAO per sample. The
   sample level a video option: `encodeVideoAnimation`'s `sampleLevel` (the pass's multi-sampling set for the export
   and restored, `'off'` at 0), the video controls' "Antialiasing samples" (the screenshot's level by default: 4 with
   float targets, else 2); Prism's video export keeps the screenshot's. Step 5 done.

**Composition**

6. Frame scope: `beginFrame`/`endFrame`, the flushes per sample (measured: one flush a frame, the draw pass's per
   sample left to multi-sampling's end, ms a frame median, per sample → per frame: 16-sample video frames' samples
   7.2–7.6 → 9.0–9.6 on WebGL2, 8.1–8.5 → 10.6–11.4 on WebGPU, the GPU idle until the last sample is recorded; 4
   samples about equal; postsyn spheres on the canvas, 4 samples, WebGPU 2.0–2.9 → 1.5 (submits the cost of a light
   frame), WebGL2 4.9–5.0 → up to 6.1; not taken); WebGPU takes an encoder, prototyped first against the per-submit
   bookkeeping (uniform rings, deferred releases, `writeBuffer` order), render bundles and the mid-frame copies;
   `endFrame` returns `onSubmittedWorkDone`. Done: `GraphicsContext.beginFrame`/`endFrame` (§2); the prototype drew the
   same images into a caller's encoder (multi-sampling, the post-processing chain, illumination, Hi-Z, marking) and
   found the reads (Hi-Z's texture reader, the cullers' and the raster's buffer reads) copying before the frame, its
   data then the last frame's: their copies now in the context's encoder, their maps after the submit (`afterSubmit`).
   `endFrame` returns nothing: completion is `waitForGpuCommandsComplete`. Guarded by `webgpu-frame-scope` (the same
   images, a texture and a buffer read of the frame's data, a release in it, the errors).
7. Sync (§2): `frameStarted`/`frameDrawn` with their payload (marking's redraws included, per eye), `wantsFrames`
   with the pending work, `isIdle` under `manualDraw`, `renderView`, camera in with fixed clip planes, `queryDepth`
   and `queryIds` (on `identify` and `createTextureReader`); an example of labels hidden behind the molecule, stacked
   over the canvas, on both backends. Done: `Canvas3D.frameStarted`/`frameDrawn` (`Canvas3DFrame`: one object per
   canvas filled per frame, valid in the callback, built only while observed; `kind` `'scene'` or `'marking'`, the
   views per eye without jitter, the products in `frameDrawn`); `wantsFrames` (computed now, not as of the last
   tick) and `accumulation` (temporal samples, illumination's iterations); `isIdle` from them, under `manualDraw`
   too; `renderView` (the frame where due and the interaction's picks; `tick` calls it); `Camera.setFixedClip`;
   `queryIds`/`queryDepth` over the pick pass (§2). The example is `canvas-sync` in the headless tests (WebGL in the
   medium lane's GL job); the one in `examples/` with step 10.
8. The composition interface (§2): raw handles in and out, the depth conventions, WebGL `invalidateState`, the
   documented hand-over state and the host's defaults, `transfer` as decided by then, and the layer points kept by
   the open decision: `'afterOpaque'` in the three transparency paths (`_renderBlended`, `_renderWboit`,
   `_renderDpoit`), the others in the chain, per sample under multi-sampling where the phase is `'sample'`, per eye.
   Tested on both backends with a host renderer written against the raw API only (no Mol\* import beyond the
   interface): its depth-tested 3D labels in the frame, its opaque mesh at `'afterOpaque'` seen through Mol\*'s
   transparency in each mode (blended, WBOIT, DPOIT) and under multi-sampling, its content surviving a hover redraw,
   Mol\*'s frame drawn into its target, and a host on a second context through `transfer`. A GL state check in
   debug: after a host callback, Mol\*'s next frame against its solo render. Done: `GraphicsContext.hostDraw`,
   `invalidateState`, `rawTexture`, `getCanvas`, `depthRangeConversion`; `Canvas3DLayers` (`Canvas3D.layers`, on
   the `Helper`) at the four points of the table (§2); `createCanvas3DComposition` (`composition.ts`: the layers with
   the platform's handles and converted matrices, the output over raw textures, the products as raw textures,
   `transfer`). Tested by the headless WebGPU suite (`webgpu-composition`: the output, `'afterFrame'` again after a
   hover redraw, `'afterOpaque'` through each transparency mode and multi-sampled, `'afterChain'` labels) and the
   visual cases `composition/**` on WebGL2, WebGL1 and WebGPU with a host on the raw API only (`scenes/raw-host.ts`):
   the plane through a transparent sphere in each mode, multi-sampled and under illumination; labels after the
   chain and after DOF; the state reset, its images by `transfer`. Not done: imported products (the host's textures
   for Mol\* to read), a host on a second context beyond `transfer`'s bitmap.
9. Video without readback on WebGPU (§3): the output an `OffscreenCanvas` on the device, `VideoFrame` from it, opaque
   frames, the crop as the camera's. Measured against steps 0, 1 and 5. Done: `GraphicsContext.createCanvasOutput`
   (WebGPU: an `OffscreenCanvas` configured on the device, opaque, its texture wrapped as a target each frame; none on
   WebGL), `ImagePass.getVideoFrame` (the image copied into it top-down, flushed and the `VideoFrame` made in one task:
   the texture expires with it; undefined on WebGL, without `VideoFrame` or with a transparent background), the crop
   by the camera (`Camera.Crop`: the viewport rendered at its size, not cut from the whole), `addVideoFrame` on the
   backend's session (Mediabunny's), `encodeVideoAnimation` on it where both are, else read back (from the first frame
   that can't be). Measured (`video/*-canvas`, WebGPU, ms a frame, readback → canvas): level 4 21.1 → 18.0, level 2
   17.7 → 14.3, the read 4.8 → 0.2 (the samples 8.0 → 8.9: the GPU's work no longer behind a read); the canvas's frame
   the frame read back byte for byte, the first frame decoded as close as before (1.13 against 1.10 on average). A crop
   (`video/720p-crop-canvas`, 1280×720 of 1080p): aligned with the one cut from the whole (no shift best), 0.2% of
   channels past 8 levels apart, the screen-space effects' (by pixel coordinates from the crop's corner, sampling
   past its edge).
10. Docs (`apps/docs`, v6) for the composition interface and the sync events; the examples of steps 7 and 8 in
    `examples/`. The effect API's docs land with step 16, once the effect list (14) and the example effects have
    settled it. Done: the v6 pages `graphics/host-sync` (the loop driven by a host: `manualDraw`, `renderView`,
    `wantsFrames`, `isIdle`, `accumulation`; the frame events and their payload; HTML placed with the frame's view;
    `queryDepth` and `queryIds`; `setFixedClip`) and `graphics/composition` (sharing a context, the layer points, the
    hand-over state per backend, the depth conventions, the output, the products, `transfer`); `examples/canvas-host`,
    a Vite app of two pages over 1CBS: labels on every tenth residue kept by `frameDrawn` and dimmed by `queryDepth`,
    and a plane under the molecule drawn by a host's own WebGL or WebGPU code at `'afterOpaque'` (a uniform buffer a
    draw on WebGPU: the layer called once a sample on one encoder). Checked in Chrome on both backends: the labels
    placed and the covered ones dimmed, the plane and the molecule hiding each other, Mol\*'s SSAO over the plane.

**The rest**

11. Programs per context (`registerProgram` on both backends, over the module-level registries), the resolve plugin and
    the new `check:backend-bundles` cases. First measured: bytes per effect and per optional pass (marking included) in
    the Viewer and slim bundles (esbuild metafile), programs compiled at Canvas3D creation on WebGL with the default
    props, time to the first frame with and without the eager passes. Measured, the bytes (minified, not gzipped, both
    backends' shaders; `slim-bundle.mjs`'s builds): the effects 128 KiB (SMAA 73, its lookup textures 48 of it; FXAA 17,
    bloom 18, DOF 12, CAS 8), the compose producers 75 (SSAO 45, outline 19, shadow 11), illumination with tracing and
    the denoiser 73, direct volume's graphics 54, marking 36, DPOIT, multi-sample and WBOIT 18: about 380 KiB, 6.5% of
    the Viewer (5,810 KiB) and 10% of the slim plugin (3,841 KiB), which draws none of them. The programs (Chrome,
    WebGL2, an empty scene, cold shader cache): 34 linked at creation, 1,166-1,545 ms with each link waited for, about
    half of it (550 ms) for what the defaults never draw (illumination's trace and composes 346, outlines 62, FXAA 45,
    DOF 36, the volume composite 17, the clip ghost 16, CAS 15, shadows 7, DPOIT 6); with the links in parallel as Mol\*
    runs them, creation 258-312 ms, the first frame 112-135 ms after it while they compile. Without the eager passes:
    step 12 (instances on first use) is what leaves those programs out. The programs per context themselves: not needed
    (§4, decided); the programs registered by their modules (steps 12, 14) met the bundling goal.
12. Instances on first use and their release; the optional non-effect passes (§5), composed by the app (§4: a pass
    set, their fallbacks when absent), marking among them if its measurement allows; `prepare` and precompile over
    the chain. Done of it: the effects' and compose producers' instances made on first use (the chain's when an
    effect is enabled and supported, a producer's when it is active or its product is asked for: SSAO's, by the draw
    pass at creation), FXAA and SMAA each on its own; kept once made, not released: their targets' storage is
    released by `PassTargets` when unused, their programs are cached per context. Measured as in step 11: 25 programs
    linked at creation, from 34 (outlines, FXAA, DOF, CAS, shadows and bloom's three left out; bloom draws only for
    an emissive scene in its default mode). Then the passes of §5 on first use: illumination (its trace, composes and
    targets made on its first plan), WBOIT, DPOIT, the volume pass and the clip ghost (the draw pass's, made when
    drawn; a transparency mode's support read from the pass's static check), multi-sample's compose. Measured so: 18
    programs linked at creation, 622-632 ms with each link waited for (from 976-1,244 with 25), creation 833-848 ms
    (from 1,174-1,498). Marking stays: its programs are linked with the first structure, not at creation. `prepare`
    and precompile over the chain: they plan it, so its instances are made for the props planned; a WebGPU test
    precompiles a list with outlines, DOF and FXAA on, and applying them compiles nothing more. Done. The pass set
    composed by the app (§4) moved to step 14: it sits beside the registry, shares its open decision (per context or
    per `Canvas3D`), and only the slim bundle's check shows it works.
13. History per view: the previous view-projection first, then multi-sample's colour and compose targets, illumination's
    accumulate and compose targets and iteration, marking's base. A test of two `Canvas3D` on one context, each
    rectangle against its solo render, defaults and every effect on, temporal multi-sampling and illumination included.
    Done: `ViewHistory` (`canvas3d/view-history.ts`), per `Canvas3D` (in its context parts, `RenderContext.history`; not
    public): the accumulating passes' state of the view by pass, made on first use (`ViewHistory.get`), the passes
    staying the context's: multi-sampling's average and seed; illumination's iteration, the multi-samples' average, what
    the input drew; tracing's running average and adapted quality (`TracingHistory`). A pass drawing without a view's
    history (an image's) keeps its own. Also the previous view-projection (kept per frame drawn; read by none yet:
    motion blur's). What a view reads of the shared targets in a later frame is drawn again where another view drew
    since (`Passes.lastView`, `PickPass.lastOwner`), not kept per view: temporal multi-sampling's unjittered first frame
    (seeded from, its occlusion reused by the samples), illumination's input, the pick; marking redraws over its base
    only where its view drew last, else the frame is drawn whole. A WebGPU test draws two canvases on one context in
    turns, each into a texture of its own (not rectangles of one), against each drawn alone: no accumulation, temporal
    multi-sampling, illumination, every effect under temporal multi-sampling; equal byte for byte, and without the
    redraws three of the four differ. Per view, not per eye: stereo's eyes are rectangles of one view's targets. Then
    marking (the left item): an accumulation under way (`needsMoreSamples`) was never finished where another view drew
    since: the shared marking pass held the other's state, nothing pending by it, and the view no longer the targets'
    owner (its highlight left at one sample). Decided against the marking layer per view (its drawing buffer's size,
    `fp16` RGBA, per view): the view finishes before the hand-over instead. `Passes.claim(view, finish)` where a view
    draws (its frame, its marking redraw): the last view's `finish` first (its marking's samples left, at once, over its
    base into its output, while the pass still holds them), `release` when a view goes; `wantsFrames` asks for marking's
    samples only for the view that drew last. Tested (`webgpu-shared-views`): a hover of a settled view, the other
    drawing every frame, its samples added (none before), nothing more after.
14. The effect list per view (§1), the compose producers in it; props built from it, kept props of effects not listed;
    the plugin spec's effects and behaviors listing effects; `limitToSupported` from the descriptors. The pass set per
    context (§4, from step 12): `Passes` and the draw pass take WBOIT, DPOIT, the volume pass, the clip ghost,
    illumination and multi-sample from it, not by import, each absent one falling back as an unsupported one does. Then
    the minimal viewer (§4): the slim plugin composing no effect and no optional pass, its exclusions in
    `slim-exclusions.json` (the effects, the compose producers, the optional passes, marking where left out). Done of
    it: `EffectList` (`effects/effect-list.ts`) per `Canvas3D` (`Canvas3D.effects`, `Canvas3DOptions.effects`;
    `DefaultCanvasEffects` where none is given), passed to the passes as `RenderContext.effects` (`DrawPass.useEffects`
    from the planning passes: the chain, the compose producers and marking's antialiasing switch to the view's), its
    `ImagePass`es drawing it too; the instances one per descriptor, kept across the views (a producer not listed has its
    slots bound off). The values of effects not listed kept (`Canvas3D.props` as given), turned off where drawn, so the
    props' checks of the passes (transparent depth, the compose program, the shader variants) do no work for them.
    `limitToSupported` from the listed descriptors' programs (SSAO checked too). Tested: the list's order, changes and
    kept values; the chain and producers drawing a view's list, one instance per descriptor; a WebGPU test of two
    canvases on one context, one listing SSAO and SMAA only with every effect's value on, each against itself drawn
    alone (with the others' values off), equal byte for byte. Then the plugin's: its canvas draws the list of its
    registry entries (`PluginRegistryEntry.canvas3d.effects`, `PluginContext.canvas3dEffects`, the canvas's own list
    object: `Canvas3DOptions.effects` takes a list as well as effects), counted as the registries count
    (`EffectList.add` and `remove`), `DefaultEffects` (`@molstar/plugin/registry/effects`) in `DefaultRegistry` and the
    Mesoscale Explorer's; the slim plugin and the minimal Prism viewer list none. A behavior registers an effect with
    `PluginContext.register`. Props built from the list: `getCanvas3DParams` (the full settings panel, made again on a
    change: the plugin emits `settingsUpdated`), the simple settings hiding the effects not listed, snapshots normalized
    by `normalizeCanvas3DProps` (the values of effects not listed kept). Prism's Canvas card and Settings tab the same
    (`CanvasState.effects`: the card's fields of effects not listed hidden, their change refused, `canvas.lighting`
    turning none on). Then the pass set: `PassRegistry` (`passes/pass-set.ts`, the classes imported by type only;
    `DefaultPasses` in `passes/default-passes.ts`) per context (`Canvas3DContext.Attribs.passes`), read where drawn, so
    a pass added later is drawn from then on and one removed falls back: the transparency modes to blended
    (`DrawPass.resolveTransparency`, again on a change: `syncPasses`, the context emitting `changed`), volumes at full
    resolution, no clip ghost (`DrawPass.isClipGhostEnabled`), `Passes.illumination` and `multiSample` undefined (made
    on first use); their props kept, not reported by `limitToSupported`. The plugin's from its registry entries
    (`canvas3d.passes`, `PluginContext.canvas3dPasses`), `DefaultPasses` (`@molstar/plugin/registry/passes`) in
    `DefaultRegistry` and the Mesoscale Explorer's; the headless plugin's canvas draws the plugin's effects and passes.
    The image pass reads the set and the canvas's effects before each plan (`ImagePass.sync`). Tested: the registry's
    counts and conflicts, the plugin's registration; a WebGPU test of a plugin without the passes drawing as one with
    them, blended and without multi-sampling, and as the defaults once they are registered. Then the minimal viewer
    (§4): a canvas or context without a list draws none (decided: `canvas3d.ts` imports no default; the plugin's
    registry, the headless helper on its own, the visual and benchmark harnesses and the browser pages pass
    `DefaultCanvasEffects` and `DefaultPasses`); the passes' params in `passes/params.ts`, the effects' values and the
    props' checks in `effects/params.ts` (each module re-exporting its own); marking's SSAO shading looked up from the
    view's producers (`ComposeProducer.isProductDrawn`); `updateOcclusionUpsample` in `passes/occlusion-upsample.ts`;
    `limitToSupported` checking multi-sampling by the pass of the set (`MultiSamplePass.programs`); the compose
    program's occlusion off until its producer binds. `slim-exclusions.json` excludes the effects, the compose
    producers, the optional passes (illumination with tracing and the denoiser) and the defaults: the slim plugin
    3,948,388 → 3,804,616 bytes (single file). Left: the programs' sources, about 200 KB of GLSL and WGSL (SMAA, FXAA,
    SSAO, illumination, outlines, DOF, bloom, CAS, the volume composite, the clip ghost), registered by the backends'
    tables (`webgl/programs.ts`, `webgpu/shader/programs.ts`) at module level, not by the modules drawing them (§4: by
    the modules); marking (measured first, §4). Then the programs: each optional pass's (bloom, CAS, DOF,
    DPOIT, FXAA, illumination with its denoise kernel, the clip ghost, multi-sampling's compose, outlines, shadows,
    SMAA, SSAO, WBOIT, the volume composite) registered by its modules per backend
    (`passes/programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`), not by the backends' tables; the app builds of a
    backend set and `check:backend-bundles` stub the other backend's (`getBackendSetPlugin`); the backend-neutral test
    lets a program module import its own backend only; the tests sweeping every program import the default passes and
    effects (else they would sweep fewer). The slim plugin 3,804,616 → 3,646,120 bytes; the Viewer of one backend keeps
    none of the other's. Done; Prism's canvas settings and the SMAA-less and FXAA-only `check:backend-bundles` cases
    (antialiasing was one descriptor of both) done, below. Marking measured
    (§4): it stays required. SMAA everywhere first: its lookup images (PNG) decoded in code (`passes/smaa-lookup.ts`:
    8-bit grey or RGB, core's inflate, the row filters), not by an image element, loaded as arrays, decoded once per
    process; it was unsupported without `HTMLImageElement` (Node), now drawn there (`webgpu-smaa`, headless Dawn), the
    browser's images unchanged (the visual SMAA cases on the three profiles). Found, not from it, fixed:
    `postprocessing/stereo/smaa-dof` failed on WebGPU (384 px, the left eye's last four columns darker) as a page's
    second case, passed as its first: DOF's reads were not bounded to the view (its `uBounds` set, unread), so the left
    eye's blur read the right eye's part of its targets, not drawn yet that frame (zeros in a new page, the last case's
    image after one). Now bounded on both backends (`texture_read_bounded_wgsl`, a `bounded` of its own in GLSL): the
    WebGL images unchanged. Also seen, not from it, fixed: runs of the WebGL profiles alone at times read a blank image
    (all zeros) for a DOF case (`multi-sample/smaa-dof`, `combined/dof-fxaa-cas`): `ImagePass.getImageData` read the
    image after `render`, which scheduled the targets' release (1 s) as it returned, and the read waited for its copy's
    program (linked in parallel, slow under 16 pages): the release came first, the copy read released storage. Now the
    targets are kept until the read (`ImagePass.holdingTargets`, also `getVideoFrame`): with the release at 0 ms the
    cases pass, before `combined/dof-fxaa-cas` read blank each time; tested in `plugin-headless` `webgpu` (the release
    at once, the waits for pending work longer: blank before). Then the antialiasing modes apart (decided: one effect,
    its modes listed; a value naming a mode not listed draws the listed one with its defaults, so a bundle of one
    antialiases the default value): `createAntialiasingEffect(modes)` (`effects/antialiasing-effect.ts`, no pass
    imported), `FxaaMode` and `SmaaMode` (`effects/fxaa-mode.ts`, `smaa-mode.ts`), `AntialiasingEffect` both (the
    default lists). `check:backend-bundles` checks parts besides the backends (the modes' passes and programs): Canvas3D
    with WebGPU and FXAA only has no SMAA code, with WebGL and SMAA only no FXAA code (each with its backend set, as an
    app build of one: the modes' program modules import both backends'). Then the classic UI's canvas settings as
    Prism's Canvas card (its viewer spec): `limitCanvasSettings` (`plugin-ui` `viewport/canvas-features.ts`) over the
    simple settings and the full panel: the optional passes the context does not compose (illumination, multi-sampling,
    volumes' resolution) hidden, what the device can't draw (`getUnsupportedReasons`) disabled with the reason
    (`markParamDisabled`: by the param object, a copy made for the form, `ParameterControls` rendering it disabled with
    the reason under it, nested groups included); the toolbar's illumination button the same (hidden, or disabled with
    the reason in its title).
15. The public calls: the parts exported, the default frame rewritten on them (the layer points become seams between
    them or callbacks of the parts), an example rendering two views into textures in one frame scope. Done (decided: a
    frame spec and four parts, the accumulating passes callers of the draw pass as before): the draw pass's `planFrame`
    (a `FrameSpec`, the pass's own object filled per eye: what follows the scene, so where it draws, the direct path
    among it), `planScene` (the transparency mode's passes, the post-processing compose, the clip ghost, the products),
    `planHelpers` (the debug helpers and the pointer, the overlay and `'afterScene'` where no image effect draws),
    `planOutput` (the chain, the image's `color` product), `planAfterChain` (the host's `'afterChain'` layer),
    `presentMarking`; `planEye`, the default frame, their caller, `'afterOpaque'` and `'afterScene'` callbacks of
    `planScene` and the chain. A host's frame: `Canvas3D.renderView({ plan })` (`ViewPlan`: called per eye with the
    builder, the view, the props and the draw pass; `DrawPass.planWith`), drawn whole (no accumulation, no marking
    redraw over an earlier image). The visual suite unchanged by the rewrite. Tested (`webgpu-frame-parts`): two
    canvases drawn into their textures in one frame scope (`beginFrame`, `renderView`, `endFrame`), the second equal
    byte for byte to itself drawn alone; a frame of the parts composed by the host equal to the default's. Docs in
    `graphics/host-sync`. Not planned (decided): multi-sampling and illumination as callers of the parts; they call the
    draw pass as a whole. What it would bring is a host's frame (`renderView({ plan })`) under accumulation, which none
    needs; it would rewrite the two most complex passes under the visual suite of three profiles. Taken up when a host's
    frame must accumulate.
16. The example effects, outside `packages/graphics` (an extension package, `packages/extensions/screen-effects`, its
    effects listed by its registry entry), and the effect API's docs. First chromatic aberration (`image`, `'output'`):
    what an outside effect lacks opened (the quad vertex shaders and the bounded read of both backends through
    `gl/extend`, internal today; a typed value for an effect not built in, `Canvas3DProps.postprocessing` being closed),
    a visual case on both backends, the slim plugin unchanged; the docs (writing an effect, chromatic aberration the
    worked example). Then camera motion blur: `EffectIO` with the previous view-projection (the view's history keeps it,
    read by none yet) and the frame's time, skipped while the camera is still; image cases of a camera move on both
    backends, a still camera drawing as without it. Chromatic aberration done: `@molstar/screen-effects-extension`
    (`ChromaticAberrationEffect`, its entries `ChromaticAberration` and `ScreenEffects`), lateral (the red image
    enlarged about the view's center, the blue shrunk), its programs in `*.glsl-programs.ts` and `*.wgsl-programs.ts` of
    its own (stubbed by a build of the other backend as the built-ins' are); `gl/extend` gives the quad vertex shaders
    (`quad_vert`, `quad_vert_wgsl`), the reads within the view's rectangle (`bounded_uv_glsl`, a new GLSL chunk;
    `texture_read_bounded_wgsl`) and the other WGSL reads; `effectProps` and `getEffectValue` set and read an effect's
    value typed. Found: props merged or normalized with the static `Canvas3DParams` drop the values of effects not built
    in (the visual harness did, now `getCanvas3DParams` of its list), said in the docs. Visual cases on both backends
    (`chromatic-aberration/on`, `/multi-sample`, `stereo/chromatic-aberration`: each eye its center), the harness's
    canvases listing it; the slim plugin 1,458 bytes larger (the two helpers). Docs: `graphics/effects`. Motion blur
    done: `MotionBlurEffect` (entry `MotionBlur`; `ScreenEffects` lists both), `image` at order 5 (after DOF, before
    chromatic aberration), `'output'`; each pixel reprojected from the opaque depth with the last frame's
    view-projection, read along the way between (`shutter`, `samples`), at most a tenth of the view. `EffectIO.view`
    (`EffectView`: the frame's time, the last frame's view-projection and time, `requestFrame`; `RenderContext.view`,
    set per frame by the frame renderer, the previous frame none in stereo and XR, the view none for an image pass's
    images); `ViewHistory.setDrawn` keeps the time. Decided against skipping itself while the camera is still: the
    chain's on or off is decided before the view is known (the frame spec, multi-sampling, illumination), so the effect
    draws its input unchanged then (a copy), and after a frame of motion asks for one more (`requestFrame`), which
    settles unblurred; more than 250 ms since the last frame is a cut, not blurred. `gl/extend/webgl` gives the scene
    depth (`scene_depth_glsl`: `readSceneDepth`, packed or a depth texture, and `sceneDepthToClipZ`); matrices tagged
    `depthRange` make the reprojection one for both backends. Found: the chain's internal targets were nearest-filtered,
    the composed image linear, so FXAA after an image effect sampled differently (up to 113 levels at edges with a
    pass-through before it): now linear (two visual cases changed, `dof/antialiasing` and `combined/dof-fxaa-cas`).
    Tested: visual cases `motion-blur/turn` (a frame after the camera turned, the harness's `cameraMotion`) and
    `motion-blur/still` on both backends; `webgpu-motion-blur` (headless, Dawn): an effect changing no pixel before FXAA
    equal to none, the camera still equal to the effect off, the frame after a turn blurred and the next settled (drawn
    though nothing changed, equal to the effect off), nothing more after it, a turn after a gap not blurred. Docs: depth
    and the frames before. Found after: with motion blur on, the Viewer drew without end with the camera still (117
    frames in 2 s, 1 without): it told a move by `EffectIO.camera`, which under multi-sampling where the helpers'
    overlay is drawn (the effect then per sample) is a sample's, jittered; `EffectView.viewProjection` (the frame's,
    unjittered, as it began) is compared now. Tested: `webgpu-motion-blur` with temporal multi-sampling and the axes
    (100 frames before, the frames stop now).
17. Screen-space reflections: deferred (below).
18. Transmission per object: deferred (below).
19. Layer kinds: moved to [material-layers.md](material-layers.md), transmission per group with them.
20. The effects' order (§1, Order), before 19 (it changes the public effect API, used by the screen-effects extension).
    First the groups: `EffectStage` `image` split into `optics`, `color`, `look` (a breaking change of the API, v6
    unreleased), DOF and motion blur `optics`, chromatic aberration `look`; the helpers' overlay and the per-sample rule
    of `image` effects (`phaseOf`) keyed on the groups before `antialias`; no image changed. Then the classes:
    `classes`, `after`, `before` on the descriptor, the sort in `EffectList` (the cycle rule, its warning), the
    built-ins' and the extension's classes. Then the priority: `postprocessing.priority` in the canvas props, the sort
    reading it (a view's list sorted per props, not only per list change), the Viewer's settings (advanced) and the
    resolved order shown; Prism's Settings tab after. Tested: the sort (groups, constraints, a cycle, a class no effect
    has, priority between unconstrained effects only, ids last), snapshots keeping the priority, the visual suite
    unchanged by the groups. Docs: `graphics/effects` (choosing a group and classes, the vocabulary). Groups done:
    `EffectStage` `optics`, `color`, `look`, `antialias`, `final` (`EffectStages`), `ImageStages` and `isImageStage` for
    what was `image` (the helpers' overlay after the last of them, their effects per sample where it is drawn: the
    chain's `phaseOf` and `afterImage`, the draw pass's and illumination's checks); DOF and motion blur `optics`,
    chromatic aberration `look`. Tested: the list's order over the five groups, the overlay after the last image group
    (the `color` one alone too), an `output` effect of `look` per sample under the overlay. No image changed (91 cases
    of post-processing, the overlay and the extension's, the WebGL images compared with the commit before). Docs:
    choosing a group. Classes done: `ScreenEffect.classes`, `after`, `before` (`EffectClass`: the standard vocabulary,
    open), `orderEffects` (`effects/effect-order.ts`): per group a topological sort, of the effects whose constraints
    are met the first by `order` and id (no constraints: the order before); a cycle drops the constraints of the effect
    listed last among those left, `EffectList.droppedConstraints`, a warning once. DOF `focus`, motion blur `motion`
    after `focus`, chromatic aberration `fringe`, antialiasing `antialias`, CAS `sharpen`: the chain unchanged. Tested:
    the order without constraints, by classes against `order`, classes no effect has and across groups ignored, a cycle
    by the listing (the other effects' constraints kept), the list's warning once. Docs: classes and constraints.
    Priority done: `PostprocessingProps.priority` (by effect id, empty by default: the effects' `order`), the sort
    reading it (`orderEffects`' `priority`), `EffectList.screenFor(priority)` (kept for the last priority and list
    version), the draw pass's `useEffects` given the props' (the draw pass, multi-sampling, illumination); the settings'
    "Effect Order" (`getPostprocessingParams`): a field per listed effect of the chain, its `order` by default,
    described by its group and the effects it runs after or before by their classes. Decided against showing the
    resolved order live in the settings: the params are rebuilt per list, not per props; what decides an effect's place
    is described instead, the order an API (`screenFor`). Found: the cycle rule could drop the constraints of an effect
    only waiting for the cycle (listed last among those left); now of the effects on it that declare one of its edges.
    Tested: priority within the constraints and groups, a cycle the same whatever the priority, the effect waiting kept,
    the list's cache, the settings' fields; `webgpu` (headless): a render reads the canvas's priority. Prism: the order
    in the Settings tab (its post-processing the generated params); the effects not built in the Canvas card's Effects
    section. Done.

21. Marking per eye after the output effects under stereo and multi-sampling. Today multi-sampling draws a stereo
    view's marking inside each sample (`isSeparateMarking`: `MarkingPass.present` marks one camera, not a stereo one),
    so the `output` effects (CAS, DOF on the average) run over the highlight, sharpening or blurring it; without
    multi-sampling the draw pass presents marking per eye after the chain already. Planned: the samples drawn without
    marking in stereo too; after `planOutputEffects` (the chain per eye), `present` once per eye camera, each over its
    half of the base (`compositeLayer` of the eye's viewport, the layer cleared in the eye's rectangle); stereo marking
    takes its samples at once (no per-eye sample counts: temporal mode adds them over frames for one camera only), its
    redraws off as today; the host's `afterChain` once a frame, before marking, as without stereo. Tested: a headless
    WebGPU case, stereo with multi-sampling and CAS: the highlight's edge as without CAS over it (against the frame with
    CAS off); the stereo visual cases unchanged otherwise. Done: the samples draw without marking
    (`DrawPass.plan`'s `skipMarking`), `MultiSamplePass.presentMarking` presents per eye camera after the output
    effects, all samples at once, the base invalidated after; tested by the order (the output effect per eye, then
    marking per eye: `webgpu-stereo-marking`), the stereo visual cases unchanged (11, WebGL2 and WebGPU).

22. Simple effects in the screen-effects extension, each a module of its own (`effect.ts` and its program per backend,
    `*.glsl-programs.ts`, `*.wgsl-programs.ts`), a registry entry each and listed by `ScreenEffects`, off until turned
    on; once on the accumulated image (`phase: 'output'`); their sliders update while dragged (`immediateUpdate`).
    Planned, in this order:
    - **Colour grading** (`colorGrading`, `color`, class `grade`, after `tone`): exposure (stops), contrast, saturation
      and gamma, per pixel on the unpremultiplied colour (alpha kept, premultiplied again), display-referred as the
      chain is (a linear chain open); identity at the defaults (the bytes unchanged).
    - **Vignette** (`vignette`, `look`, class `vignette`, after `fringe` and `grain`): the edges darkened toward a
      colour, strength, radius and softness, round in the view's aspect (`uBounds`: a stereo eye's own); the alpha of
      a transparent background kept (the colour mixed premultiplied).
    - **Colour vision simulation** (`colorVision`, `final`, class `simulate`, after `sharpen`, so last of all):
      protanopia, deuteranopia, tritanopia (Machado et al. 2009, by severity) and achromatopsia (luminance), a matrix
      per pixel; for checking a figure's colours, its doc saying an export draws it as listed.
    - **Depth tint** (`depthTint`, `color`, class `tint`, before `grade`): the colour shifted toward a tint and
      desaturated with view distance, a depth cue beside fog; reads `depth` (the opaque depth: a transparent object
      takes the tint of what is behind it), start and end as fog's (a fraction of the scene's depth); the background
      untouched.
    Tested: their programs registered on both backends, the entries and `ScreenEffects`, the defaults off; their places
    in the order against the built-ins and each other (`EffectList.screen`: grading before the antialias group,
    vision after CAS, tint before grading); headless WebGPU: grading's identity unchanged bytes, vignette's corners
    darker than its center, achromatopsia grey (r = g = b), depth tint's far pixels toward the tint and the background
    as it was; a visual case each (WebGL2 against WebGPU), the stereo one for vignette. Docs: `graphics/effects` (the
    extension's effects listed, the vision simulation's purpose); the changelog. The Viewer and the Prism app list
    them through `ScreenEffects` (no change there). Colour grading done (off at its defaults: the identity not drawn)
    and the vignette (round by the view's shorter side); the headless tests in `webgpu-image-effects`. The colour
    vision simulation done: Machado's matrices by severity (0 to 1 by 0.1, linear between; `color-vision/machado.ts`,
    from colour-science's dataset), protan, deutan and tritan (the anomalies to the dichromacies) and achromatopsia, on
    linear RGB; presets by prevalence, the anomalies at a moderate 0.6 (a choice: no severity is typical), the most
    common the default. The depth tint done: the view distance by the inverse projection (each eye its own), as a
    fraction from the camera's near to its far plane (the scene's extent, as the clip planes follow it), a smoothstep
    from start to end; desaturation and the tint separate; a visual case in stereo too. Step 22 done.

Shadow maps are deferred, not a step (§6): the steps keep them possible, a renderer pass added to the union, a slot of
the compose program (internal, step 4) reading a map, the light's world direction an input.

Screen-space reflections are deferred (step 17), kept planned: built in and off by default, `normals` a frame product
(the tracing input pass on demand, unless illumination drew it), roughness and metalness a channel of its G-buffer (both
backends), off under illumination; its cost measured. Why deferred: the G-buffer channel reaches every geometry's
programs on both backends, a risk to the visual suite and performance beyond the effect itself.

Transmission per object is deferred (step 18), kept planned as §6 has it. Where it fits: a renderer pass `transmission`
in the pass table (`renderer/pass-draws.ts`), a draw fact `Transmissive` (bit 29 is free), the opaque passes leaving it
out; the backdrop a global texture with `usedIf: ['dTransmission']` (as the dpoit textures), so only transmissive
objects' programs bind it; `uTransmission`, `uIor`, `uThickness` material uniforms next to `uMetalness`. The pass goes
after the opaque pass, its second culling phase and the host's opaque layer, the same point in the blended, WBOIT and
DPOIT paths; a scene with transmissive objects is not drawn straight into the drawing buffer (no backdrop to copy). The
lookup clamped to the view's rectangle (stereo). Slices as sketched: the pass with a uniform thickness and a sharp
backdrop (mesh, texture mesh, spheres, cylinders; cost measured, none without transmissive objects); measured thickness
(impostor chords, the back-face depth of transmissive meshes); rough transmission (backdrop mips by roughness); the glTF
exporter's transmission, IOR and volume, Prism, docs. Open: its params as a group of their own on `BaseGeometry` or in
`Material` (whose fields mirror the substance layer, while per-group transmission is a kind of its own,
[material-layers.md](material-layers.md)); under illumination traced as opaque or drawn over the trace; the slices'
scope.

Breaking changes (`DrawPass`'s public sub-passes, used by the headless plugin and tests; `toDrawingBuffer` in the pass
signatures; `PostprocessingParams` built from the effect list) go into
[../breaking-v6-changes.md](../breaking-v6-changes.md) as they land.

## Decided

- Effect sources resolved per backend at build time, not imported on first enable.
- Effects in a list per view (`Canvas3D.effects`), not per context: plugins and canvases sharing a context never
  conflict; listed by the app (the plugin's spec and behaviors); props built from it. The instances and programs per
  context, one per descriptor; the optional passes per context (single objects of `Passes`).
- The compose producers listed with the effects, their interface internal for 6.0: the compose program's slots
  interact (occlusion before fog, outlines over transparency, bloom over the background) and opening them means a
  program assembled from fragments per backend, stable from 6.0; adding it later breaks nothing.
- A minimal viewer bundles no effect and none of the optional passes, marking not among them (measured, §4); the
  slim plugin's bundle check is the test.
- Transmission per object and per group.
- Effects can be written outside the workspace: their interfaces are public API (layer kinds:
  [material-layers.md](material-layers.md)).
- No render graph: a plan function, declared reads and writes, lifetime classes.
- View frame as `RenderContext` extended, not a second type.
- `compose` internal; `EffectBuilder` narrow, with `compute`; `phase` defaulting to `'sample'`.
- Attachments passed to `begin` instead of attached (60 sites in `passes/`): cleaner, separate work, not a step here.
- Compositing is a goal: the host's labels, annotations and GUI over the overlay interface (§2), not through
  `Canvas3D`; the caller's encoder, wrapped textures and the products are in.
- Composition both ways over an interface of platform types only (WebGL or WebGPU handles), on both backends; WebGL
  sharing through a state reset around the host's calls, not left out.
- Shadow maps deferred; when taken up: applied deferred only or forward per light as well, a light fixed to the
  world.
- A layer point between opaque and transparent (`'afterOpaque'`).
- Antialiasing stays on every multi-sample (P5), in the live view, stills and video; `phase: 'output'` is for CAS,
  DOF and new effects.
- No effect besides antialiasing stays inside accumulation: CAS and DOF once on the average (judged by eye, step 5);
  `image` effects per sample where the helpers' overlay is drawn.
- The effect API and the composition interface are stable from 6.0.
- Flushes (WebGPU submits) per sample, not per frame: measured in step 6.
- `queryDepth` from the pick pass, not the depth product (§2): on every path, the ids and depths of one read.
- The frame events' payload one object per canvas, valid in the callback only: no allocation per frame.
- Layer points: `'afterChain'` before marking stores `base` (kept across hover redraws), `'afterFrame'` after marking,
  called again by Mol\* after each redraw; `'afterScene'` after DOF, with the overlay; no `'beforeScene'` (§2).
- `'afterOpaque'` under illumination composited over the trace from the transparent layer, depth read-only; not where
  depth is packed.
- `transfer()`: an `ImageBitmap` of the canvas in the frame's task (a readback for a target output), no depth.
- Video under illumination: the iterations per frame a video option (`illuminationIterations`, the export's
  "Illumination iterations", shown where the canvas draws with illumination, the screenshot's by default), set on the pass
  for the export and restored, as the antialiasing samples are.
- Video: the samples and the CPU trip are the targets, not a canvas (there is none on the way); the GPU route on
  WebGPU is through an `OffscreenCanvas` on the device.
- The WebGL state Mol\* never sets but depends on (from a probe of every `gl.*` setter it calls) is put back at GL's
  defaults lazily, once after an `invalidateState`, before Mol\*'s next pass, read or upload
  (`WebGLState.restoreUnowned`: rasterizer discard, polygon offset fill, alpha-to-coverage, sample coverage, dither, the
  depth range, the pixel store, the pixel buffer bindings, sampler objects; the drawing buffer's read buffer at its
  reads), not reset per callback: nothing per frame without a host, at most once per callback with one. Left to the
  host: its transform feedback; the values that matter only with a capability on (polygon offset, sample coverage
  value), the line width and hints. WebGPU shares no state but the encoder: the host's rules (passes ended, debug
  groups popped, the encoder not finished or submitted, its submits running first) in `WebGPUHostDrawTarget`. Tested:
  the GL context test (a host's changes, then a pass) and `composition/state-reset` checking them at every hand-over
  (before, a discard left on drew nothing and kept the last image: the case passed).

## Decisions open

- Step 8's rest: imported products (the host's textures for Mol\* to read) and a host on a second context beyond
  `transfer`'s bitmap; in 6.0 (the composition interface stable from it, Decided) or after, by what a host needs:
  waits for a host asking.
