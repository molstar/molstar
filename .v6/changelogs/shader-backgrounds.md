## Graphics: shader backgrounds

- A background drawn by a shader: the `@molstar/shader-backgrounds-extension` (`ShaderBackground`, in the Viewer and
  the Prism viewer's Canvas card, Background section; off until turned on), a choice of presets: `sky` and `stars`,
  turning with the view; `clouds`, `aurora` and `waves`, animated; `spotlight`, following the pointer; and three of
  biology, in layers around the scene that move against each other as the camera orbits: inside a cell (membranes,
  mitochondria, drifting vesicles), a tissue of cells, and a blood stream (red cells, platelets and white cells after
  electron micrographs, tumbling, lit by the scene's lights). `follow` off keeps a background as seen from a fixed view
  whatever the camera does. An animated background moves on in exported videos. It is live only
  where its code reads the time, and draws once its program compiled, never holding a frame. `resolution` draws it at
  a fraction of the view for costly shaders. An app adds presets of its own (`createShaderBackgroundEffect`): a
  `background` function of a `BackgroundInput` (the position in the view, the ray through the pixel, the time, the
  pointer, the camera) in GLSL for WebGL and WGSL for WebGPU, its compile errors shown in its lines.
- Screen effects get the scene's lights (`EffectIO.light`: all key lights and the ambient, in display values) and an
  image's own time (`EffectIO.time`, `ImagePass.time`: a video's frame), and `BackgroundInput` the camera's target and
  distance and the lights (`cameraTarget`, `cameraDistance`, `lightCount`, `lightDirection`, `lightColor`,
  `ambientColor`).
- Each preset has params of its own in the settings (the sky's colours, the stars' density and twinkle, the clouds'
  scale and coverage, ...): uniforms of the same program, changed without a compile; a session keeps the preset's id
  and its values. An app's preset declares its params (numbers, colours, switches) and reads them as `i.params.<name>`.
- Presets from registry entries: `ShaderBackgroundPresets(presets)` adds an app's presets to the default ones (or
  others' entries), counted and undone with the entry, a different preset of a listed id a conflict.
- Extension kinds (`definePluginExtensionKind`, `@molstar/plugin/extension-kinds`): an extension's own kind of
  provider in registry entries (`PluginRegistryEntry.kinds`), counted per plugin (`PluginContext.extensionProviders`),
  checked for conflicts with the rest of a registration and undone with it; a kind may derive an entry of its
  providers (e.g. an effect of presets), registered in the same transaction.
- A live background no longer draws the scene again: once multi-sampling or illumination converged, its frames draw
  the output effects alone over the kept image (4V6X ball-and-stick, 1280×800: 1.99 → 0.31 ms a frame), and the
  accumulation goes on instead of restarting.
- Screen effects can draw beneath the scene (`ScreenEffect.underlay`), read the pointer (`EffectView.pointer`,
  `ScreenEffect.readsPointer`), ask for frames of the output effects only (`EffectView.requestOutputFrame`, `'output'`
  frames in `Canvas3D.frameDrawn`), and tell their status and luminance for the settings (`ScreenEffect.status`,
  `luminance`).
- Programs written at runtime: `acquireRuntimeProgram` (`@molstar/graphics/gl/runtime-program`) takes a full-screen
  fragment stage per language, named by its sources' hash, shared, removed with its last use.
- [Breaking] `GraphicsContext` implementations add `getProgramStatus` (unused, compiling, ready, or the compile errors;
  a runtime program's in the lines of its source). A WebGL program that fails to link no longer draws.
