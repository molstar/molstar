## Graphics: frames into outside targets, faster video export

- [Breaking] The passes take where the finished image goes from `RenderContext.output` (the drawing buffer, a target,
  or none) instead of a `toDrawingBuffer` argument; `GraphicsContext` implementations add `wrapTarget`.
- `GraphicsContext.wrapTarget` makes a render target over a target from outside: a `GPUTexture` of the device, or on
  WebGL a texture or framebuffer of the context (its size given). `readRenderTarget` reads it.
- `Canvas3D.setOutput` draws frames into such a target instead of the drawing buffer, marking and its hover redraws
  included; the same bytes as the drawing buffer gets.
- `Canvas3D.products`: what the last frame drew (the image before marking, the opaque and transparent depths, SSAO)
  with encodings, frame and storage generation; `Canvas3D.productsChanged` when they are other textures or storage
  than before (resized, released, other props). `DrawPass.plan`/`render` and `IlluminationPass.plan`/`render` return
  them.
- [Breaking] The output chain's effects are modules: `ScreenEffect` descriptors run in stage order by an
  `EffectChain` (`canvas3d/effects/`); DOF, antialiasing (FXAA, SMAA) and sharpening (CAS) are the first, `AntialiasingPass`
  is gone (`DrawPass.chain`); SSAO, outline, shadow and bloom are drawn by compose producers (`PostprocessingPass.producers`). Props
  unchanged.
- `Canvas3DContext.fromGraphicsWithoutCanvas`: a context without a canvas or input, as the headless renderer's, for a
  host that draws Mol\*'s frames into its own targets.
- Images and video frames are divided by alpha and flipped on the GPU, and read without a copy: the division only
  where the background is transparent, the CPU's `divideByAlpha` skips opaque pixels. The video export encodes a
  `VideoFrame` made from the bytes read, without Mediabunny's two copies. A 1080p frame at the default settings:
  51.3 → 18.1 ms on WebGL2, 45.3 → 20.0 ms on WebGPU (RTX 4070 Ti). Transparent images round instead of truncating
  (at most 2 levels apart in semi-transparent pixels).
- Side-by-side stereo: FXAA, SMAA, CAS, bloom, DOF and the outline pass read only their eye's half, no bleed along the
  seam between the eyes; the compose's widening of thick outlines too, and spherical DOF focuses each eye by its own
  coordinates.
- Under multi-sampling (images, video, the live view's temporal samples), sharpening (CAS) and depth of field run
  once on the averaged image instead of on every sample: crisper edges, one pass a frame. DOF stays per sample while
  something is drawn over the image after it, which would otherwise lose its antialiasing: the corner axes (on by
  default, so DOF is per sample in the default viewer), the scale line, the helpers' overlay (gizmos) or a host's
  `'afterScene'` layer.
  `ScreenEffect.phase` (`'output'`) marks such effects; `RenderContext.phase` tells the draw pass it draws a sample.
- `GraphicsContext.beginFrame`/`endFrame`: a frame scope; on WebGPU a host's `GPUCommandEncoder` the frame records
  into, submitted by the host (reads started in the frame map after it, awaited reads throw inside it).
- `Canvas3D.frameStarted`/`frameDrawn`: an event per frame drawn, marking's redraws included, with its views'
  cameras (per eye, without jitter, the clip planes as fitted) and products. `wantsFrames` and `accumulation` tell
  a host driving the loop whether to keep ticking; `isIdle` holds under `manualDraw` too; `renderView` draws a frame
  now. `queryIds`/`queryDepth`: the ids and view depths at many points from one pick read, to hide labels behind the
  molecule. `Camera.setFixedClip` fixes the near and far planes.
- Composition with a host's own WebGL or WebGPU code, platform types only (`createCanvas3DComposition`): its
  draws at points of the frame (after the opaque pass, after the image stage, before marking, after the frame),
  depth-tested against Mol\*'s and seen through its transparency, on the shared context or device with documented
  state; frames into the host's textures; the products as raw textures; `transfer()` of the frame as an
  `ImageBitmap`. `Canvas3D.layers` holds the callbacks.
- [Breaking] `GraphicsContext` implementations add `hostDraw`, `invalidateState`, `rawTexture`, `getCanvas`,
  `depthRangeConversion`, `beginFrame` and `endFrame` (and optionally `createCanvasOutput`).
- Video export: an "Antialiasing samples" setting (the multi-sample level of each frame) and `encodeVideoAnimation`'s
  `sampleLevel`; by default level 2 (4 samples a frame, `DefaultVideoSampleLevel`), below a screenshot's 16: smooth
  edges on a frame seen for a moment, the render about half the cost. Prism's export uses it too. An "Encoding mode"
  setting (quality, as before, or realtime). Hardware acceleration "Automatic" (the default) now uses a hardware
  encoder where the device has one for the codec, else lets the encoder choose: about 3 ms a 1080p frame faster
  where measured, the same file; the former automatic is "No preference". While a video exports, the progress says
  about how long is left. Prism's export (`video.export` and its form) takes a codec: automatic (the format's first
  the browser can encode, as before) or H.264, VP8, VP9, H.265 or AV1, refused when the format cannot hold it or the
  browser cannot encode it at the size and frame rate.
- Video export on WebGPU without a readback: each frame drawn into a canvas on the GPU device and handed to the encoder
  as a `VideoFrame` (`ImagePass.getVideoFrame`, `GraphicsContext.createCanvasOutput`, the backend session's
  `addVideoFrame`); opaque frames (a transparent background is read back as before), a part of the frame rendered by
  the camera at its size. A 1080p frame 21.1 → 18.0 ms at the default settings (RTX 4070 Ti); WebGL reads back as
  before.
- Docs: driving the canvas from a host (its loop, the frame events, HTML over the canvas, depth queries) and
  composition with a host renderer (the layer points, the hand-over state, depth, outputs, products), with
  `examples/canvas-host`: labels kept over the canvas, and a plane drawn into the frame by a host's own WebGL or WebGPU
  code.
- Post-processing effects and compose producers (outlines, shadows, bloom, DOF, sharpening, FXAA or SMAA) and the
  optional passes (illumination, WBOIT, DPOIT, the volume pass, the clip ghost, multi-sample's compose) are made when
  first drawn, not with the canvas: on WebGL 18 programs linked at creation with the default settings instead of 34,
  Canvas3D creation about 840 ms instead of 1,170-1,500 (Chrome, a cold shader cache).
- Several canvases on one context (`Canvas3D.create` on a shared `Canvas3DContext`) accumulate apart: temporal
  multi-sampling, illumination, hover redraws and picks of one no longer read or overwrite another's.
- [Breaking] Each canvas has its own list of post-processing effects (`Canvas3D.effects`, given to `Canvas3D.create` as
  `options.effects`): effects are added, removed or replaced at runtime, and an effect not listed is not drawn, its
  settings kept and applied once it is listed. Canvases sharing a context share the effects' instances and programs.
- [Breaking] A plugin's effects come from its registry entries (`canvas3d.effects`; `DefaultEffects` in the default registry): a
  spec lists the effects its canvas draws, a behavior registers more at runtime, and the settings panels show only
  those listed. Specs composing their own registry add `DefaultEffects` to keep the built-in ones.
- [Breaking] The optional passes (WBOIT, DPOIT, the volume pass, the clip ghost, illumination, multi-sampling) are
  composed by the app: a context's set (`Canvas3DContext.Attribs.passes`), a plugin's from its registry entries (`canvas3d.passes`;
  `DefaultPasses` in the default registry). Each absent one falls back as an unsupported one does (blended
  transparency, volumes at full resolution, no clip ghost, illumination and multi-sampling not drawn, their settings
  kept); one registered later is drawn from then on.
- [Breaking] A viewer composing no effect and no optional pass bundles none of their code or shaders (the slim plugin 3,948 → 3,646
  KB); a build of one backend has the effects' and passes' shaders of that backend only. A canvas or context made
  directly draws the effects and passes it is given: `DefaultCanvasEffects` and `DefaultPasses` for the built-in ones.
- A host composes a view's frame of the draw pass's parts (`planFrame`, `planScene`, `planHelpers`, `planOutput`,
  `planAfterChain`, `presentMarking`) with `Canvas3D.renderView({ plan })`; the default frame is written on them. Docs: several views
  drawn into textures in one frame scope, and a frame composed of the parts.
- Screen effects written outside Mol\*: `@molstar/screen-effects-extension` with chromatic aberration (a canvas lists
  `ChromaticAberrationEffect`, a plugin the entry `ChromaticAberration` or `ScreenEffects`); `gl/extend` gives the
  chunks of a full-screen pass for both backends; `effectProps` and `getEffectValue` set and read the value of an effect
  not built in. Docs: writing a screen effect.
- Camera motion blur in the screen-effects extension (`MotionBlurEffect`, entry `MotionBlur`): the image blurred along
  the camera's motion since the last frame, reprojected from depth. Effects read their view's frames (`EffectIO.view`:
  the last frame's view-projection and time, `requestFrame`) and, through `gl/extend/webgl`, the scene depth.
- Colour grading in the screen-effects extension (`ColorGradingEffect`, entry `ColorGrading`, in `ScreenEffects`):
  exposure, contrast, saturation and gamma of the image, in the colour group after a tone mapping; not drawn at its
  defaults. A vignette (`VignetteEffect`, entry `Vignette`): the edges toward a colour, round in each view's rectangle
  (a stereo eye its own), a transparent background's alpha kept. A colour vision simulation (`ColorVisionEffect`, entry `ColorVision`): protan, deutan and tritan by severity, from the anomalous trichromacies to the dichromacies (Machado et al. 2009's matrices, linear between their tabulated severities), and achromatopsia, last of all, for checking a figure's colours; presets by prevalence (deuteranomaly first, and the default). A depth tint (`DepthTintEffect`, entry `DepthTint`): the scene desaturated and toward a colour with view distance, from a start to an end of the scene's depth (the near to the far clip plane), a depth cue beside fog; by the opaque depth, the background untouched, in the colour group before grading. Tone mapping (`ToneMappingEffect`, entry `ToneMapping`): AgX, ACES or Khronos PBR Neutral over the image, white kept white; the exposure relative to each operator's middle grey, so 0 keeps the image's brightness with the operator's contrast and colour, higher rolls the brights off (e.g. the cores of a bloom toward white); first in the colour group. Dither and grain (`DitherEffect`, entry `Dither`): gradients without banding (the small steps of the 8-bit image averaged away, edges kept, then a dither of about a level; black and white kept exact) and optional film grain, after sharpening. Pixelate (`PixelateEffect`, entry `Pixelate`): the image in square blocks (each the average across it, laid from the view's center, a stereo eye its own), optionally few colour levels per channel.
- Bloom reaches as far as the image asks: a dual-filter chain (down by halves to a level of about 4 texels high, at most
  7 levels, the first Karis-weighted against flicker; up by a tent, each level added) instead of five Gaussian levels at
  fixed sizes; `radius` (default 0.5) sets the levels used and the tent's spread, up to about a quarter of the image;
  the luminosity threshold has a soft knee (`knee`), `strength` goes to 5. Its targets are half-float where the context
  renders into and filters them, so a wide, faint halo does not band.
- Glow light (`glowLight` in the post-processing settings, off by default): emissive objects light the geometry near
  them, falling off with the distance in the scene (`radius`, in Å: the reach; `intensity` the brightness next to an
  atom-sized emitter) and tinted by their colour, e.g. a ligand's glow on its pocket; screen space from the emissive render, not shadowed, not under illumination (whose tracing lights the
  scene from emissive surfaces itself). Gathered at half the resolution and upsampled by depth (`halfResolution`, on by
  default), about half of SSAO's cost; bloom and the glow light share one emissive render of the scene. Transparent
  objects cast the light and receive it on their front surface (`transparency`, on by default), in every transparency
  mode.
- SMAA in Node: its lookup textures decoded in code, not by an image element, so headless rendering (screenshots,
  tests) draws SMAA where it drew no antialiasing; the browser's images unchanged.
- The antialiasing modes apart: `createAntialiasingEffect([FxaaMode])` (or `SmaaMode`) lists one, so a bundle of one
  leaves the other's code out; a value naming a mode not listed draws the listed one. `AntialiasingEffect` lists both.
- The Viewer lists the screen-effects extension's effects (chromatic aberration, camera motion blur) in its canvas
  settings, off until turned on.
- The Prism viewer app ships them too: the Canvas card's Effects section, off until turned on.
- The effects' order: groups (optics, color, look, antialias, final) and classes (`after`, `before`) on the effect
  descriptors; the user's priority (`postprocessing.priority`, the settings' "Effect Order") orders what they leave
  open.
- Video export under illumination: the path-tracing iterations per frame an option of the export ("Illumination
  iterations", by default the screenshot's), for quick previews and converged final videos.
- The canvas settings show what the canvas draws: illumination, multi-sampling and the volumes' resolution not shown
  where the viewer does not compose their passes; what the device can't draw shown disabled, with the reason.
