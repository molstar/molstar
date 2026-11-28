## Graphics: shader backgrounds

- A background drawn by a shader of your own: the `@molstar/shader-backgrounds-extension` (`ShaderBackground`, in the
  Viewer and the Prism viewer, off until turned on). Its code is a `background` function of a `BackgroundInput` (the
  position in the view, the ray through the pixel, the time, the pointer, the camera) in GLSL for WebGL and WGSL for
  WebGPU: a preset's (`sky` and `stars`, turning with the view; `clouds`, `aurora` and `waves`, animated;
  `spotlight`, following the pointer), your own, or a file's (`.glsl`, `.wgsl`, `.json`). It is live only where its
  code reads the time, and draws once its program compiled, never holding a frame; its compile errors are shown in the
  lines of your code (the Prism viewer's Canvas card, Background section).
  `resolution` draws it at a fraction of the view for costly shaders.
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
