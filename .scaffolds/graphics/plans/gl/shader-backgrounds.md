# Plan: Shader backgrounds

## Status

Steps 1–8 done (underlays, the pointer, runtime programs and output-only frames in graphics; the effect in its
package; its settings in both viewers; presets; params per preset and presets from registry entries). Goal: a background drawn by a fragment shader (procedural skies,
noise, patterns), live, with time, the pointer and the camera as inputs; on WebGL and WebGPU, in the canvas's settings,
sessions and MVS. Presets only (decision 8): Mol\* is not a shader editor. Built as an extension
(`extensions/shader-backgrounds`) on the screen-effect API, with a few generic additions to it in graphics. Decisions
taken.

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
- No GLSL↔WGSL translator (wgsl-strategy.md: Mol\*'s own programs hand-written; `.scaffolds/graphics/plans/design-webgpu.md`: none at
  runtime).

## Decisions

1. **An extension, on the effect API: no new background variant, no background extension point.** A background effect
   (`ShaderBackgroundEffect`, in a package of its own, `extensions/shader-backgrounds`: its wrappers, presets and
   settings are more than a screen effect's) draws its shader and composites the effect's input (the scene,
   premultiplied, with a transparent background) over it. As an effect it gets, without new code: listing and bundling
   per app, props in the canvas's settings, the order (underlays first, decision 2: depth of field blurs it as it blurs
   the background today), stereo eyes and view rectangles (`io.viewport`), the image pass, the HDR chain's linear input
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
     (`ScreenEffect.readsPointer(props)`). Moves outside the canvas after the one that left are ignored (the input
     observer reports the window's); a release (`interactionEnd`) clears the buttons without a move. Open: a press
     without a move (the observer has no press event: the buttons change on the next move).
   - Runtime programs (`gl/runtime-program`, neutral: the sources are strings in `runtime-program-sources.ts`, which
     the backends' registries read, so an extension imports neither backend): `acquireRuntimeProgram(prefix, { glsl,
     wgsl })` gives a full-screen program (the fragment stage; the backend adds its quad vertex stage) named by the
     sources' hash, shared, removed with its last `release()` (WebGPU drops its modules and pipelines; WebGL keeps its
     linked programs as every program, and the same sources acquired again get the same `ShaderCode`, so they are
     reused, not linked again). `GraphicsContext.getProgramStatus(shaderCode)`: `unused`, `compiling`, `ready`,
     `error` with the errors in the source's lines (the preprocessor's `keepLines`, the GLSL source not normalized but
     its comments blanked, the lines before it counted out; warnings left out), or why it could not be made (a
     directive the preprocessor does not know). A failed program never draws, on WebGL also a built-in one (the link
     status checked at finalize). The compile is pending work: drawn when it settles, an export waits.
   - Chain-only frames (decision 4).
3. **Our own contract, not Shadertoy's.** A preset is one function per language:
   `vec4 background(BackgroundInput i)` in GLSL, `fn background(i: BackgroundInput) -> vec4f` in WGSL, with
   `BackgroundInput` holding `uv` (0–1 in the view, bottom-left), `pixel` (device pixels), `resolution`, `ray` (the
   world direction through the pixel, a perspective copy for orthographic cameras, as the skybox), `time`, `delta`,
   `frame`, `pointer` (uv) and `pointerDown`, the camera (`position`, `direction`, `up`, `view`, `projection`,
   `near`, `far`, `fov`, its target and distance to it: `cameraTarget`, `cameraDistance`), the scene's lights
   (`lightCount`, `lightDirection[]` toward each light in the world, `lightColor[]`, `ambientColor`: all key lights, in
   display values, from `EffectIO.light`), and the preset's own params (`params`: a `BackgroundParams` struct generated
   per preset, left out where it has none). `follow` off gives the camera inputs of a fixed view (from +z toward the
   origin) with the camera's field of view: the background stays whatever the camera does. An image without a view
   (an image pass's) runs at its own time where it has one (`EffectIO.time`, `ImagePass.time`: a video's frame) from
   the last view frame's on. The wrapper declares the inputs from the schema, builds the struct, calls the function and
   applies the post-steps (the composite of the scene); a line offset maps errors to the preset's lines. The colours
   returned are display values, decoded where the space is linear, unless the preset returns light
   (`ShaderBackgroundPreset.output: 'linear'`, light above 1 kept in the HDR chain): how its code is written, not a
   setting.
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
5. **Live only where the code reads time.** A preset that names no time input (checked on its code, comments
   stripped) draws once; one that reads `pointer` draws on moves only. Otherwise the effect asks for frames, capped
   (`frameRate`, default 30) and switchable (`animate`, `speed`, a frozen `time` for exports and tests).
6. **Two languages, no translator.** A preset has GLSL for WebGL and WGSL for WebGPU, either or both (none refused):
   a backend without its language's code says so in the status and does not draw it. No GLSL↔WGSL translation, as for
   Mol\*'s own programs (wgsl-strategy.md). The built-in presets' code is in program modules
   (`presets.{glsl,wgsl}-programs.ts`, `biology-presets.{glsl,wgsl}-programs.ts`, registered by id: `preset-code.ts`),
   so that a build of one backend, which stubs the other's program modules, carries only its own
   (`check:backend-bundles`).
7. **Errors are state.** The effect exposes the compile status of its preset (decision 2) for the settings, the errors
   in the preset's lines (for an app writing its own presets); a failing preset draws nothing (the background
   underneath shows) and never throws out of the draw.
8. **Presets only.** The setting is a preset, by id, with the values of its params (`preset`, a mapped param:
   `{ name, params }`): the state stores the id and the values, not the code, so a session follows an improved preset.
   An unknown id set directly draws nothing and the settings say which; a session's is normalized to the first preset
   (`PD.normalizeParam` maps a name not listed to the default, as for any mapped param), so a session of a preset not
   registered loads with the default. No code of the user's (typed in the settings or loaded from a file): Mol\* is
   not a shader editor, and with only code that ships with Mol\* or the app there is nothing to guard (a hang, a
   context loss) in shared sessions. A `ShaderBackgroundPreset`: `id`, `label`, its code per language, its params,
   a luminance hint for themes (a number, or a function of the params' values where its colours make its look).
   - **Params** (`params.ts`): numbers, colours (display rgb 0–1, as a colour written in the code) and switches, each
     a uniform (`uBgParam_<name>`, in the item's schema) the code reads as `i.params.<name>`; another kind or a name
     not an identifier is refused (`checkBackgroundParams`). A change is a uniform's: the program is the code's, never
     compiled again.
   - **Presets from registry entries** (`registry.ts`): the presets are an extension kind
     (`ShaderBackgroundPresetKind`, `definePluginExtensionKind`), `ShaderBackgroundPresets(presets)` an entry of them
     (`PluginRegistryEntry.kinds`): plugin core counts them per plugin, a different preset of a listed id or one
     of params a shader cannot read (`validate`) a conflict, in the plugin's one conflict error and undone with the
     entry. The kind derives the effect of the plugin's presets (in the order registered, the first the default), an
     entry core registers in the same transaction, in the last one's place. `ShaderBackground` is the default presets'
     entry; the effect listed directly (`canvas3d.effects`) conflicts with the derived one.
     A canvas outside a plugin lists `createShaderBackgroundEffect(presets)` (`ShaderBackgroundEffect`: the defaults').
     A descriptor no list holds any more has its instances dropped (`EffectUnlisted`): one made again per
     registration does not keep its programs.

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
   `shaderBackground`, an underlay, `phase: 'output'`, first in `optics`), params `preset`, `animate`, `speed`, `time`,
   `frameRate` (a timer asks for the next frame); the wrappers (`wrapper.ts`: `BackgroundInput`, the scene
   composited over the colour, the colour decoded where linear); the read-time and pointer detection; presets `sky`
   (still, turning with `ray`) and `waves` (animated). It draws once its program is `ready`: until then `isSupported`
   is false, so the chain skips it and the scene is not made transparent; `getShaderBackgroundState(graphics, props)`
   gives compiling, ready or the errors (an unknown preset, the compile's in the preset's lines), per props: a plan
   for other props (`Canvas3D.prepare`, a snapshot's precompile) writes its own state and makes its own program, never
   in place of the live one's (the programs kept per code and composite, those the views drew last pinned, a few
   more kept); a state marked with the instance that set it last, which removes only its own when disposed. Per view:
   its timer, frame count, last time and speed (two canvases on one context each animate, the time from one origin
   per context); an image pass draws at the time and pointer of the last view frame. A speed change goes on from the
   time reached. Graphics: a runtime
   program's WebGPU module compile is pending work (the frame after it draws). Tests: unit (reads, the wrapper's
   lines); Dawn (headless, `webgpu-shader-background.test.ts`): the sky around the block, the block as it was, a frozen
   time, an app's preset failing on its line and drawing nothing, an unknown preset said so. Not as the plan said:
   pixel checks on Dawn in place of a visual case (as the screen effects'); `resolution` below 1 moved to step 4. Custom
   code and files, once sources too (`custom`, `url`), were removed (decision 8).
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
   underlay's luminance (`CanvasState.underlayLuminance`, `CanvasBackgroundProps.underlayLuminance`). The classic
   Viewer shows the effect in its full settings with the other effects, without the status line. Changelog:
   `.changelogs/unreleased/shader-backgrounds.md`. Tests: Prism unit (the Background section's params, values and props; the
   status line with an error's line; the theme), the extension's `statusOf` and luminance, both apps' registries.
6. **Presets** (done). Five, written for Mol\*, each in GLSL and WGSL: `sky` (the default: still, turning with `ray`),
   `stars` (cells on the sphere of directions, twinkling: turns with the view), `clouds` (value noise in five octaves,
   drifting), `spotlight` (follows the pointer, brighter while pressed: no time, so drawn on
   moves only), `waves` (animated). Their luminance hints measured on Dawn (the rows around a small scene at the
   default view). Tests: unit (both languages, unique ids, the same reads in both: still, live, pointer); Dawn (each
   compiles and draws around the block, on the side of the theme its hint is); medium (native GL,
   `webgl-shader-background.test.ts`): each preset's GLSL compiles, an app's preset's GLSL error in its line (not run
   here: no native `gl`; its first run is CI's medium job). Not as the plan said: a Dawn pixel check per preset in place
   of a visual case.
7. **Params per preset, presets from registry entries** (done, decision 8). The five presets' params at defaults of
   today's looks (colours to 8 bits); `sky`, `clouds` and `waves` hint their luminance from their colours. Plugin core:
   extension kinds (`PluginRegistryEntry.kinds`, `definePluginExtensionKind`: `validate`, `derive`). Graphics:
   `EffectUnlisted`, the chain dropping the instance of a descriptor no list holds. Tests: unit (the wrapper's struct
   and lines, the params' kinds and names, each preset's params read in both languages, luminance of colours; the
   kind: order, counting, conflicts, undo, one rebuild per registration; plugin core's kinds: counting, conflicts,
   derived entries swapped in one step, a clash or a throwing `derive` leaving the plugin as it was; the chain's drop);
   Dawn: a colour param changing the sky with no compile.
8. **Presets of biology** (done, `biology-presets.ts`): `cell` (inside a cell: membrane folds, lamellae,
   mitochondria, drifting vesicles), `tissue` (an epithelium of Voronoi cells, their nuclei) and `blood` (red cells,
   platelets and white cells ray-marched in their frames after electron micrographs, tumbling, lit by the scene's
   lights). Their layers are spheres around the camera's target of radii in camera distances: parallax as the camera
   orbits, the same size at any zoom. A sphere's cells are searched in the neighbours of the ray's point on it; an
   object fades with its own depth from the sphere before it could leave them (no cut edges), and the two nearest of a
   layer are blended (a fading one lets the one behind show). The pointer brightens what is near it, never moves it.
   Tests: unit (the reads, the params in both languages); Dawn (each compiles and draws on its hint's side).
9. **Later.** Textures as inputs (images, the skybox cube); MVS support (a proposal for its spec:
   the preset by id).
