# Plan: Shaders precompiled in idle time

## Status

- **Current**: steps 2 to 4 are built (`packages/graphics/_spec/canvas.md` §5), with the toggles of §1's tier 1 alone;
  tiers 2 to 4 wait for the figures of its first uses.
- **Built otherwise than below**: no second `PendingWork` (§3): the backends collect what a plan asks for as jobs, which
  the canvas's scheduler begins; a frame that asks for one makes it ordinary pending work. No count a scene (§1), only
  one a canvas (256): with one change each a scene's toggles come to few. A WebGL program is finalized at its first use
  (§5), not in a slice: finalized at rest, the frame that blocks at illumination's first use still did (241, 237 ms).
- **Measured** (`node scripts/first-uses.mjs`, 1cbs in the viewer, every shader new, RTX 4070 Ti), ms from the change to
  the first frame drawn with it, before and after a rest:

  | Turned on         | WebGPU    | WebGL2    |
  | ----------------- | --------- | --------- |
  | illumination      | 1072 → 21 | 1726 → 21 |
  | other projection  | 56 → 9    | 55 → 9    |
  | outline           | 145 → 19  | 105 → 20  |
  | transparency mode | 306 → 19  | 163 → 14  |
  | depth of field    | 99 → 19   | 102 → 9   |
  | shadow            | 50 → 19   | 51 → 11   |

  On WebGL2 the page then stands for 240 ms once at illumination (1550 before), by inference ANGLE's compile at a
  program's first draw into several targets (below). The rest takes 54 compiles on WebGPU, 43 and 3.2 s on WebGL2, the
  transparency modes last. Another method of antialiasing is no toggle, so not among them. An effect turned on still
  compiles one pipeline, no frame waiting: the hover's overlay, by the warm-up after the change.
- **On a second visit** (the browser's shader cache warm) as much is gained: illumination 1069 → 8 on WebGPU and 1675 →
  10 on WebGL2 (there the longest gap 1494 → 233), outline 147 → 4 and 111 → 3, transparency mode 273 → 19 and 145 → 3.
  Why: without the rest, a second visit's first use waits about as long as a first one's.
- **A drag that begins while they compile** is as smooth as without: the longest gap between frames 19 ms, 56 frames in
  its first second, on both backends, as before. While the two in flight finish, a frame takes about 0.2 ms more of the
  CPU (`illumination-mesoscale/postsyn-whole`: 1.17 to 1.37 ms; the same as before with nothing compiling). So the
  benchmarks and the visual suite turn it off, as the warm-up.
- **Why**: what the current scene and props draw is prepared already (the warm-up, `prepareObjects`, precompile
  lists); what the user turns on next is not. A feature's first use still compiles while frames are held (up to 1 s)
  or its draws wait: illumination 11 pipelines, the last ready after 315 ms on WebGPU, 6 links and 360 ms on WebGL2
  ([program-switch-frames.md](program-switch-frames.md)); a theme or layer change 1–3 pipelines, 50–90 ms (1.1 s for
  3j3q's cartoon); an added representation whose build is shorter than its compile, held up to 200 ms
  ([pipeline-readiness.md](pipeline-readiness.md) step 7). Idle time after the frames settle can compile the likely
  next variants so that those first uses find them ready.

## What exists

- **Prepared now**: (1) the warm-up (`Canvas3DPreparer.scheduleWarmUp`, attrib `warmUp`): after a commit and after a
  props change, one `requestIdleCallback` (timeout 1 s; `setTimeout(0)` without it) runs `prepare()`, then
  `prepare({ interaction: true })` (pick, marking), everything requested at once; (2) `prepareObjects`: a
  representation's signatures with its data while it builds (not where `parallelCompile` is false); (3)
  `Canvas3D.precompile(list, props[])`: a state's or story's derived list for every snapshot's props, when loaded;
  (4) kernels: the plans' (culling, sphere raster, splat sort) through `PassBuilder.compute`, the GPU
  surfaces' (`MolecularSurfaceKernels`, `BlobSurfaceGpuKernels`, the Gaussian density's, `getIsosurfaceKernels`)
  awaited by the compute before its first dispatch: the first surface appears later, frames go on.
- **Frames while compiling**: `holdFramesUntilPrepared` (props, at most `MaxFrameHoldMs` 1 s) and
  `holdFramesWhileCompiling` (a commit, at most `MaxCommitHoldMs` 200 ms) wait for `pending.whenSettled()`: all work
  pending at that moment. WebGL also skips frames until `ShaderManager.finalizeRequired`. A WebGPU draw whose pipeline
  compiles is skipped.
- **Keys**: programs by the defines with an effect in their render variant (`ShaderCode.ignoreDefine`, both backends):
  WebGL's with the shader code and the declaration hashes (`programCache`), WebGPU's by `name|defines|schemaKey`, their
  pipelines by `renderStateId|target.key|drawMode`; kernels by `getKernelRequestKey`; objects by `getSignatureKey`
  (kind, merged, defines without the variant, linear textures, double-sided, reflection). No cache evicts before the
  context goes: what is compiled once stays, as does its memory.
- **Variant space**: every program of `shaders/coverage`: 2019 WebGPU pipelines (103 s one after the other, median
  45 ms, slowest 260 ms), 950 WebGL2 programs (84 s, median 64 ms, slowest 882 ms)
  ([shader-compile-time.md](shader-compile-time.md)). A scene: 1cbs loads with 32 pipelines, 1grm with its first
  hover about 206, the kinase story's derived list about 150 (1.6 s on WebGPU, 78–86 programs and 1.9–2.2 s on WebGL2).
- **In the way of a background lane**:
  - one `PendingWork` per context: each settled item requests a full frame (`pending.settled` → `requestDraw`);
    `ImagePass`, `precompile` and `prepare` await `whenReady` (everything, also what is tracked while waiting); the
    holds take everything pending when they start;
  - no queue: every request goes to the browser at once; the compiler's threads are shared. Twice extra compiles
    delayed the needed ones (the tree precompile of step 4 dropped; family key reuse removed in 6g);
  - a request for a key already compiling is not tracked again (WebGPU `compilingPipelines`, kernels' `compiling`):
    a hold started later waits for it only because `whenSettled` takes everything;
  - WebGL polls `COMPLETION_STATUS` every 4 ms while any program links; `finalize` (link status, locations, block
    bindings) runs at the first use, synchronously;
  - ANGLE (D3D11) compiles again at a program's first draw into several targets (WBOIT, DPOIT, picking), on the GPU
    process' main thread: linking ahead does not reach it (pipeline-readiness 6h, accepted).

## Goal

The first use of a likely feature, layer or representation compiles nothing: its programs, pipelines and kernels were
compiled in idle time. Idle compiling never holds a frame, never delays a compile a frame needs by more than what is
already in flight, and stops when the user acts.

## 1. What to precompile

- **Now**: the warm-up prepares the current props and scene only. `prepare({ props })` and `planSignatures` can
  already plan other props and signatures without drawing.
- **Change**: candidates in tiers, each a function of the scene and props, re-derived after a commit or a props
  change, deduplicated by key against what is compiled:
  1. **Toggles of the current props**, one change each (`prepare({ props })`): illumination on, the postprocessing
     effects the pass set composes and the device supports (occlusion, outline, shadow, DOF, bloom), the
     antialiasing modes, multi-sampling on; the other transparency mode where the device has it (`precompile` with
     the scene's list and `transparency`).
  2. **Layers of the drawn objects**: the scene's recorded signatures (`getPrecompileList`) on the branches they do
     not draw yet: transparent (an opacity slider is the common first change), emissive.
  3. **Representations not drawn yet** (plugin, `plugin/state/precompile.ts`): per structure in the scene, the types
     the UI offers to add (cartoon, ball-and-stick, spacefill, molecular surface, Gaussian surface) with their
     default props, signatures with the data (`Representation.getSignatures(props, ctx, data)`, as 7b); the
     candidates registered with the canvas by the plugin, so graphics needs no representation registry.
  4. **Kernels of enabled GPU surface paths**: those tier 3's surfaces would dispatch where `isKernelSupported` and
     the props choose the GPU (`getSurfaceKernels`, `getDensitySurfaceKernels`, `BlobSurfaceGpuKernels`).
- **Not**: pairs of toggles, other quality levels, merged variants beyond what 7b resolves, other color themes (the
  color type is a uniform since fewer-defines), clip objects, XR, the interaction of candidates (the warm-up covers
  it once a candidate is used). Why: each multiplies the count for a small chance of use.
- **Bound**: a count per scene generation and per context, by backend (pipelines, programs, kernels), stopping a
  tier where it is reached; the count, not bytes, as no API reports a pipeline's memory.
- **Open**: tier order. Recommended: 1, 4, 2, 3: toggles hold frames when missing; kernels are few and shared by
  every structure; tier 3 is the largest and its build usually outlasts its compile (7c).
- **Open**: the bounds. Recommended to start at 64 pipelines and 16 kernels (WebGPU) and 24 programs (WebGL) per
  scene generation, 256 and 96 per context, and set them from step 1's memory numbers.
- **Open**: tier 1 makes pass instances for props not applied (`prepare` plans the chain), which
  [modular-passes.md](modular-passes.md) §5 moved to first use so that effects never turned on compile nothing (550 ms
  of WebGL links at creation). Recommended: allow it in idle time only, for the passes the app composes (the bundle
  goal is untouched); check that planning allocates no target storage, or that `PassTargets` releases it.
- **Test**: unit: the candidates of a scene and props (each tier, the bounds, deduplication, unsupported toggles
  left out).

## 2. When: idle detection

- **Now**: the warm-up's single idle callback submits everything; nothing checks the camera, input or holds.
- **Change**: a scheduler in `Canvas3DPreparer`. A slice runs in `requestIdleCallback` (no timeout: idle or never)
  when the canvas is idle (`isIdle`: the last tick drew nothing and wants no frames), no hold is active
  (`propsPreparing`, `commitHolding`), foreground work is ready, no input since a quiet period, not presenting XR.
  A slice plans candidates while `deadline.timeRemaining()` is above a few ms (the planning is main-thread CPU:
  stand-in scenes, `planSignatures`) and submits at most what keeps the in-flight count under its limit (§4). It
  starts after the warm-up's work settled.
- **Open**: where `requestIdleCallback` is missing. Recommended: off; a timer cannot tell idle time, and the gain is
  first-use latency only.
- **Open**: the quiet period after input. Recommended: 500 ms, so a pause between drags does not start compiles.
- **Test**: unit with an injected idle scheduler and clock: no slice while the camera moves, a hold is active or a
  frame is requested; a slice stops at its deadline; `dispose` and context loss cancel the scheduled slice.

## 3. Never holding a frame: a background lane

- **Now**: everything tracked goes into one `PendingWork`; tracked idle work would request a full frame per pipeline,
  delay `ImagePass` renders and `precompile` (`whenReady`) and lengthen any hold that starts meanwhile
  (`whenSettled`).
- **Change**: background work tracked apart (`resources.background`, a second `PendingWork` without the redraw):
  not in `isReady`, `whenReady`, `whenSettled` or `settled`, not in `wantsFrames`, so an idle loop stays paused
  (`PauseLoopWhenIdle`). A foreground request for a key compiling in the background promotes it: the same promise
  tracked in `pending` (`requestPipeline`, `trackCompiling`, `prepareKernelPipelines` when the key is in their
  compiling sets), so holds and skipped draws wait for it as for their own.
- **Open**: whether the warm-up moves to the background lane. Recommended: no; its pipelines are what the next frame
  and hover need, and its holds were measured as they are.
- **Test**: unit (`pending-work`): background work never resolves or delays `whenReady` and `whenSettled`; a promoted
  item does. Dawn: while background pipelines compile, a props hold releases when its own are ready; settling them
  requests no frame.

## 4. Deprioritised and cancelled

- **Now**: requests go to the browser at once; neither `createRenderPipelineAsync` nor a WebGL link can be cancelled.
- **Change**: candidates wait in a queue in the scheduler; only a few are in flight (2 by default), so a foreground
  request waits at most behind those (median 45–64 ms each, slowest 260 ms WebGPU, 882 ms WebGL2). Any foreground
  request, input or hold stops submission; the queue is dropped and re-derived at the next commit or props change.
  In-flight items finish and stay cached. The precompile's program items are released once compiled (the caches keep
  the programs).
- **Open**: in-flight limit. Recommended: 2, then measure the longest foreground delay with 1, 2 and 4 (step 1).
- **Test**: unit: a foreground request stops submission, the queue empties on a commit, in flight never exceeds the
  limit.

## 5. WebGL

- **Now**: `linkPrograms` links in parallel with `KHR_parallel_shader_compile`, polled every 4 ms; `prepareObjects`
  is skipped without the extension.
- **Change**: background programs linked only with the extension (without it a link blocks the main thread); polled
  in idle slices, not by the 4 ms timer; finalized in an idle slice once `COMPLETION_STATUS` is true, so their first
  use does not query locations. Never `LINK_STATUS` before completion: it waits for the link.
- **Open**: whether idle time also does 6h's warm draws (a program drawn once into its multi-target layout, which
  compiles ANGLE's shader then). Recommended: no; 6h accepted it as a once-per-browser cost and the warm draw needs a
  near-real draw state.
- **Test**: the GL shim (as `renderer.test.ts`): a background link queries no link status before completion and
  finalizes in a slice.

## 6. WebGPU

- **Now**: `createRenderPipelineAsync` and `createComputePipelineAsync` compile on the browser's threads, into
  program maps keyed as drawing keys them; Chrome caches compiled shaders on disk per browser profile.
- **Change**: pipelines through `preparePipelines` and kernels through `prepareKernels`, tracked in the background
  lane; nothing new per backend beyond the promotion. Skipped on a fallback adapter (`isFallbackAdapter`): compiles
  there are slow and the device is likely weak.
- **Open**: the disk cache makes a second visit's compiles cheap, so the gain is mostly a first visit's. Recommended:
  measure cold (a fresh profile) and warm; keep the feature if either shows a gain that frames see.
- **Test**: Dawn (medium: several pipelines on a fresh device): after an idle run with the illumination toggle,
  `setProps({ illumination: { enabled: true } })` compiles no pipeline and holds no frame; a molecular surface added
  after tier 4 prepares no kernel.

## 7. Headless, Node and tests

- **Now**: the headless tests drive the warm-up by timers (no `requestIdleCallback` in Node); Dawn in Node compiled
  501 pipelines one after the other in 38–41 s.
- **Change**: an attrib `idlePrecompile` beside `warmUp`, on in browser canvases, off in headless canvases and where
  `requestIdleCallback` is missing; the scheduler takes an injectable idle source, so tests step slices.
  `ImagePass` never waits for background work.
- **Test**: the headless WebGPU tests (`webgpu-precompile.test.ts` and alike) unchanged with the attrib off; the new
  Dawn tests turn it on with a stepped idle source.

## 8. Measurement

- **First-use latency**: in Chrome (the Viewer, 1cbs and 3j3q, 1280x800, both backends, cold and warm shader cache,
  three runs), after 3 s idle: the hold after toggling each tier-1 prop (`setProps` to the first full frame, the
  program-switch-frames script), the commit-to-full time of an added surface (7a's), the first GPU blob and molecular
  surface's time to appear; with and without the feature.
- **Cost**: what idle time compiled (count, wall time, timing-mode logs), the GPU process' memory before and after
  (Chrome's task manager), the longest frame gap when a drag starts mid-run, and that no frame is held or redrawn by
  background work.
- **What a change must show**: a first-use hold or wait gone or clearly shorter on at least one backend; no frame gap
  above what in-flight compiles give; memory within the bounds.

## Order

1. **Measure** (§8) the first uses as they are, and the memory per pipeline and program, to set the bounds and drop
   candidates that show no wait.
2. **Background lane** (§3): `PendingWork` apart, promotion; no behaviour change while nothing uses it.
3. **Scheduler** (§2, §4): idle detection, slices, the queue and in-flight limit, the attrib (§7); tier 1 only.
4. **Backends** (§5, §6): WebGL polling and finalizing in slices, the fallback adapter skipped.
5. **Tiers 4, 2, 3** (§1), each measured before the next; tier 3 in the plugin.
6. **Measure again** (§8) and update pipeline-readiness's open question on likely next props, which this answers.
