# Plan: Shader backgrounds

## Status

Steps 1–6 done (underlays, the pointer, runtime programs and output-only frames in graphics; the effect in its package; its settings in both viewers; presets). Goal: a background drawn by a user's fragment shader (procedural skies, noise, patterns),
live, with time, the pointer and the camera as inputs; on WebGL and WebGPU, in the canvas's settings, sessions and
MVS. Built as an extension (`extensions/shader-backgrounds`) on the screen-effect API, with a few generic additions to
it in graphics. Decisions taken.

## Question

Does a shader background need a new background variant in graphics, a background extension point of its own, or can
it be an extension on what exists? And what does a live background cost a frame, and what happens to accumulation?

## Current state

- `BackgroundPass` (`canvas3d/passes/background.ts`): one compute renderable on a full-screen quad,
  `BackgroundParams.variant` a closed `PD.MappedStatic` (skybox, image, two gradients); drawn by
  `PostprocessingPass.render` into the compose target beneath the scene, which is composited premultiplied over it
  (`DrawPass.isTransparentBackground`, `draw.ts:1478`: the scene drawn with a transparent background where the
  background is enabled, or bloom composites the solid colour). Not extensible.
- Screen effects (`canvas3d/effects/effect.ts`, `extensions/screen-effects`): descriptors listed per canvas
  (`Canvas3DOptions.effects`, a `PluginRegistryEntry`), their props built from the list, ordered by stage, class and
  priority; programs by name through `@molstar/graphics/gl/extend/*`, per props where they vary (`programsFor`);
  `phase: 'output'` runs once on an accumulated image (multi-sampling, illumination); `EffectView` gives the frame's
  time, the view-projection and `requestFrame()` (motion blur settling), undefined for an image pass.
- Pointer: `canvas3d.input` (`InputObserver`, CSS pixels from the canvas's top-left); nothing reaches a pass.
- Programs: the caches are keyed by the program's name (WebGL `shaderCode.id`, WebGPU `name|defines|schemaKey`), not
  its source; `unregisterWgslProgram` exists, no GLSL counterpart; compile errors are logged (WebGL `console.warn`,
  a throw on link; WebGPU `takeErrors`, debug only), not reported to the caller. The only runtime-generated program
  is grid3d (WebGL).
- A requested frame (`requestFrame`, `wantsDraw`) draws the whole scene again: there is no frame that only reruns the
  output chain.
- No GLSL↔WGSL translator (wgsl-strategy.md: Mol\*'s own programs hand-written; `.v6/designs/webgpu.md`: none at
  runtime).

## Decisions

1. **An extension, on the effect API: no new background variant, no background extension point.** A background
   effect (`ShaderBackgroundEffect`, in a package of its own, `extensions/shader-backgrounds`: its wrappers, presets
   and settings are more than a screen effect's) draws its shader and composites the effect's input (the scene, premultiplied, with a
   transparent background) over it. As an effect it gets, without new code: listing and bundling per app, props in the
   canvas's settings, the order (underlays first, decision 2: depth of field blurs it as it blurs the background
   today), stereo eyes and view rectangles (`io.viewport`), the image pass, the HDR chain's linear input
   (`io.linear`), time and `requestFrame`, and `phase: 'output'` (decision 4). A separate background extension point
   would repeat all of that. The built-in variants stay in `BackgroundPass` and belong to the scene: drawn over an
   underlay, they cover it where opaque and show it through where their opacity is below 1 (an image at half opacity
   over a shader); no code keeps them apart.
2. **Graphics gets generic additions only**, each useful beyond backgrounds:
   - `ScreenEffect.underlay`: while one draws, the scene is composed premultiplied with a transparent background
     (`DrawPass.isSceneTransparent`, used by the draw and illumination passes; `EffectChain.hasUnderlay`), and the
     underlays run first in the chain whatever their stage (`orderEffects`). What is transparent in the output stays
     the user's `transparentBackground` (marking, the image pass's unpremultiply).
   - `EffectView.pointer`: the pointer over the canvas in device pixels of the drawing buffer from the top-left (the
     neutral convention, as `ICamera.viewport`; the wrapper turns it into the view's uv), the buttons held and where
     the last press began; a move draws the view again only where an effect reading it draws
     (`ScreenEffect.readsPointer(props)`).
   - Runtime programs (`gl/runtime-program`, neutral: the sources are strings in `runtime-program-sources.ts`, which
     the backends' registries read, so an extension imports neither backend): `acquireRuntimeProgram(prefix, { glsl,
     wgsl })` gives a full-screen program (the fragment stage; the backend adds its quad vertex stage) named by the
     sources' hash, shared, removed with its last `release()` (WebGPU drops its modules and pipelines; WebGL's
     reference cache frees with the render items). `GraphicsContext.getProgramStatus(shaderCode)`: `unused`,
     `compiling`, `ready`, `error` with the errors in the source's lines (the preprocessor's `keepLines`, the GLSL
     source not normalized, the lines before it counted out). A failed program never draws, on WebGL also a built-in
     one (the link status checked at finalize). The compile is pending work: drawn when it settles, an export waits.
   - Chain-only frames (decision 4).
3. **Our own contract, not Shadertoy's.** The user writes one function per language:
   `vec4 background(BackgroundInput i)` in GLSL, `fn background(i: BackgroundInput) -> vec4f` in WGSL, with
   `BackgroundInput` holding `uv` (0–1 in the view, bottom-left), `pixel` (device pixels), `resolution`, `ray` (the
   world direction through the pixel, a perspective copy for orthographic cameras, as the skybox), `time`, `delta`,
   `frame`, `pointer` (uv) and `pointerDown`, and the camera (`position`, `direction`, `up`, `view`, `projection`,
   `near`, `far`, `fov`). The wrapper declares the inputs from the schema, builds the struct, calls the function and
   applies the post-steps (opacity, the composite of the scene); a line offset maps errors to the user's lines. The
   colours returned are display values, decoded where the space is linear, unless the source asks for linear output
   (`output: 'linear'`, light above 1 kept in the HDR chain).
4. **A live background reruns the output, not the scene.** `requestFrame` draws the scene again and restarts
   accumulation (temporal multi-sampling and illumination would never converge). `EffectView.requestOutputFrame()`
   asks for the `output` effects alone (`'output'` frames, `Canvas3DFrame.kind`): while multi-sampling or illumination
   accumulate, their frames go on (the output effects drawn with them); once done, `presentOutput` of either draws the
   output effects again over the kept average (multi-sampling's compose target, `kept`; illumination's 'on' average or
   its last composite, the whole chain over it), then the host's layer and marking (its layer kept, composited). A
   single sample keeps no image before its effects: a whole frame. A camera move or a scene change draws everything as
   now. Underlays keep their phase where the helpers show and are not under them (`underHelpers`): the helpers are drawn
   with the scene, over the underlay; with depth of field per sample an `output` underlay stays sharp. A pointer move
   asks for an output frame where only `output` effects read it (`readsPointer`). The request wakes an idle canvas
   (the effect's timer calls it: `requestFrame` alone did not).
5. **Live only where the source reads time.** A source that names no time input (checked on the user code, comments
   stripped) draws once; one that reads `pointer` draws on moves only. Otherwise the effect asks for frames, capped
   (`frameRate`, default 30) and switchable (`animate`, `speed`, a frozen `time` for exports and tests).
6. **Two languages, no translator.** GLSL on WebGL, WGSL on WebGPU; a source in only the other language is
   unsupported on that backend (`isSupported` false: the built-in background or the colour, the settings saying why).
   A source may carry both; the presets do. No GLSL↔WGSL translation, as for Mol\*'s own programs
   (wgsl-strategy.md).
7. **Errors are state.** The effect exposes the compile (or load) status of its current source (decision 2) for the settings
   form; a failing source draws nothing (the background underneath shows) and never throws out of the draw.
8. **Sources: a preset, custom code or a URL** (`source: PD.MappedStatic`):
   - `preset`: a registered preset by id, its params (each preset declares its own: colours, speed, scale) beside it.
     The state stores the id and the params, not the code: a session keeps following an improved preset. An unknown id
     (a preset of an extension not bundled) draws nothing and the settings say which id is missing.
   - `custom`: the code inline, per language (`glsl`, `wgsl`), stored in the state; the settings offer a preset's code
     as its start ("edit a copy"). Capped in size (64 KB a language) where it goes into a session; a URL state takes
     only `preset` and `url` sources, its length limited.
   - `url`: a `.glsl` or `.wgsl` file (or a JSON with both) loaded through the asset manager, as the image and skybox
     backgrounds load theirs (`Asset`, readiness: an export waits), a load error shown as a compile error.
   - Presets are not a closed list: a `ShaderBackgroundPreset` (`id`, `label`, code per language, a luminance hint for
     themes); the effect is made from a list (`createShaderBackgroundEffect(presets)`, the default
     `ShaderBackgroundEffect` of `DefaultShaderBackgroundPresets`), an app offering more lists its own effect of the
     same id. Open: a per-plugin registry filled by `PluginRegistryEntry`s (the effect's `param` is built from the list,
     so it would be rebuilt on a change), and params per preset (colours, scale: uniforms the wrapper passes).
   - Code written by the AI assistant is a `custom` source; the compile status (decision 7) is what it reads back.
9. **Trust follows the source.** A shader cannot read other origins, tabs or files, only the inputs it is given; its
   risk is a hang (a context loss, on some systems a driver reset). Presets are our code. Custom code typed in the
   settings or set through the API runs. Custom and `url` sources arriving with a session, MVS or a URL state run too,
   guarded: a context loss within a few frames of a new source turns it off and the settings say so; a plugin option
   (`ShaderBackgrounds.FromState`: `run` | `presets-only` | `off`) lets an app that shows untrusted state restrict
   them. No confirmation prompt: a heavy session can hang a tab as well, and a prompt on every shared session gets
   clicked through.

## Steps

1. **Graphics: `underlay` and `pointer`** (done). `ScreenEffect.underlay`, `EffectChain.hasUnderlay`,
   `DrawPass.isSceneTransparent`, the underlays first in `orderEffects`; `EffectView.pointer` from `canvas3d.input`
   (`updatePointer`, `readsPointer`), the effect docs (`apps/docs/.../v6/graphics/effects.md`). Unit: the pointer
   (device pixels, the press), `readsPointer`, the order, `hasUnderlay`. The scene's transparency under an underlay is
   checked by step 3's visual case.
2. **Graphics: runtime programs** (done). The registry, the backends' lookups, `getProgramStatus`, the line mapping
   on both backends, failed programs skipped, WebGPU's removal; the effect docs (programs written at runtime). Quick:
   the registry and the GLSL log parser, WebGPU on a stub device (status, the line through the declarations and the
   quad stage, the removal); Dawn (headless, `webgpu-runtime-program.test.ts`): a WGSL error on its line; medium
   (native GL): a GLSL error on its line, through a comment and a conditional, a failed program drawing nothing (not
   run locally: no native `gl` on this machine).
3. **The extension: the effect** (done). `extensions/shader-backgrounds`: `ShaderBackgroundEffect` (id
   `shaderBackground`, an underlay, `phase: 'output'`, first in `optics`), params `source` (`preset` | `custom` |
   `url`), `animate`, `speed`, `time`, `frameRate` (a timer asks for the next frame), `output`; the wrappers
   (`wrapper.ts`: `BackgroundInput`, the scene composited over the colour, the colour decoded where linear); the
   read-time and pointer detection; presets `sky` (still, turning with `ray`) and `waves` (animated); `url` loads by
   `fetch`, shared and tracked as the context's pending work (an image waits); the cap (64 KB a language). It draws
   once its program is `ready`: until then `isSupported` is false, so the chain skips it and the scene is not made
   transparent; `getShaderBackgroundState(graphics)` gives loading, compiling, ready, unsupported (no code in the
   backend's language) or the errors in the user's lines. Graphics: a runtime program's WebGPU module compile is
   pending work (the frame after it draws). Tests: unit (reads, the wrapper's lines, the sources, `url` by a stubbed
   `fetch`); Dawn (headless, `webgpu-shader-background.test.ts`): the sky around the block, the block as it was, a
   frozen time, a compile error on the user's line drawing nothing, GLSL-only code skipped. Not as the plan said:
   pixel checks on Dawn in place of a visual case (as the screen effects'), no WebGL rendering test yet (no native
   `gl` here); `resolution` below 1 moved to step 4 (a target of its own); the URL load by `fetch`, not the asset
   manager (an effect gets none; the plugin may pass one later).
4. **Graphics: output-only frames (decision 4)** (done), before the settings. Measured on Dawn (headless, 1280x800,
   this machine's GPU), ms a frame from the tick to the GPU done, median of 40, the animated `waves` preset:

   | scene, multi-sampling            | no background | whole frames (before) | output frames |
   | -------------------------------- | ------------- | --------------------- | ------------- |
   | 4V6X ball-and-stick, temporal    | 1.91          | 1.99                  | 0.31          |
   | 3j3q spacefill, temporal         | 1.87          | 1.96                  | 0.32          |
   | either, off (whole frames still) | 1.7           | 1.8                   | 1.8           |

   PetWorld not measured (not on this machine). `resolution` (0.25–1, the extension): the background drawn into a
   target of its own at the fraction, the scene composited over it by `shader-background-composite`; for the cheap
   `waves` no gain (0.36 ms at 0.5: the second quad costs what the smaller one saves), for costly shaders. Fixed on the
   way: the background's time counted from its first frame on a context (the canvas's clock is absolute: after days of
   uptime, times the speed, single precision dropped the frames' steps). Tests: Dawn (headless): output frames once
   temporal multi-sampling and once illumination converged, the background moving and the block as it was; whole
   frames without multi-sampling; half resolution about the full one, not equal; unit: `readsPointer`'s frame kind, the
   wrapper without the scene. Deterministic: the effect's timer faked (`setTimeout` only), the canvas's clock by hand.
5. **Settings** (done). Both apps list `ShaderBackground` (the Viewer's registry, the Prism viewer's data extensions).
   Graphics: `ScreenEffect.status(graphics, props)` (pending or error, the user's code's errors by line) and
   `ScreenEffect.luminance(props)`, generic, so a UI reads them without importing the extension. Prism: the underlays
   are the Canvas card's Background section's, after its fixed fields (`underlayEffectParams`, `CanvasState.underlays`;
   not the Effects section), edited through `canvas.settings`; under the section an underlay that waits or fails says
   so (the `effectStatus` source, a `watchedState` re-read after frames; `UnderlayStatus`); the chrome follows an
   underlay's luminance (`CanvasState.underlayLuminance`, `CanvasBackgroundProps.underlayLuminance`). The code is a
   multiline text field (Prism's textarea). The classic Viewer shows the effect in its full settings with the other
   effects, without the status line. Changelog: `.v6/changelogs/shader-backgrounds.md`. Tests: Prism unit (the
   Background section's params, values and props; the status line with an error's line; the theme), the extension's
   `statusOf` and luminance, both apps' registries. Left: "edit a copy" of a preset (the custom code starts as the first
   preset's), params per preset, a code editor with highlighting.
6. **Presets** (done). Six, written for Mol\*, each in GLSL and WGSL: `sky` (the default: still, turning with `ray`),
   `stars` (cells on the sphere of directions, twinkling: turns with the view), `clouds` (value noise in five octaves,
   drifting), `aurora` (bands waving), `spotlight` (follows the pointer, brighter while pressed: no time, so drawn on
   moves only), `waves` (animated). Their luminance hints measured on Dawn (the rows around a small scene at the
   default view). Tests: unit (both languages, unique ids, the same reads in both: still, live, pointer); Dawn (each
   compiles and draws around the block, on the side of the theme its hint is); medium (native GL,
   `webgl-shader-background.test.ts`): each preset's GLSL compiles, a GLSL error in the user's line (not run here: no
   native `gl`; its first run is CI's medium job). Not as the plan said: no params per preset (open, step 5's list), a
   Dawn pixel check per preset in place of a visual case.
7. **Trust (decision 9).** The turn-off after a context loss, the `FromState` plugin option and what the settings
   show for a source turned off or restricted. Unit: a restricted app loads a session's custom source as off.
8. **Later.** Textures as inputs (images, the skybox cube); MVS support (a proposal for its spec: `preset` and `url`
   first).
