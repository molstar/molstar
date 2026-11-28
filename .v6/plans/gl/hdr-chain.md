# Plan: HDR and linear colour chain (the range and the space, one output step)

## Status

Steps 1 (the colour type and the demand), 2 (a render target's type in place), 3 (the scene's colour targets by the
demand), 4 (the output step in core), 5 (illumination), 6 (cost and images), 7 (the linear colour space), 8 (its images,
docs), 9 (the display transform: the extended range; Display P3 deferred) and 10 (bloom in linear light) done; 11 (HDR
exports): the gain-map JPEG done; video and OpenEXR deferred; 12 (one light setting, HDR automatic) done. Follows [glow.md](glow.md) (bloom, the glow light and tone mapping work on a
clamped image: a glow cannot exceed white, tone mapping is a look, not a mapping) and the open decision of
[modular-passes.md](modular-passes.md) ("A linear or HDR chain"). Two axes, designed together and switched apart: the
range (light above 1 kept to the output step: on demand, the images at the defaults today's) and the space (lighting and
blending in linear light, sRGB encoded at the output step: a canvas setting, display by default, it changes every
image). Both decide the colour targets' type and end at the same output step, so they are one design; the range comes
first (no image changes), the space after it behind its setting. The output step ends in a display transform (the
canvas's colour space and range: sRGB or Display P3, standard or extended), so an HDR or wide-gamut canvas needs no
redesign: a later step.

## Today

- Display-referred: the theme colours are used as they are (no sRGB decode; `sRGBToLinear` and `linearTosRGB` exist in
  `common.glsl.ts`, unused by the draw programs). The lit colour is clamped to 0.01 to 0.99 (`apply-light-color`:
  specular artefacts on a transparent background), the emission added after the clamp (`color * emissive`), then the
  renderer's exposure (`uExposure`, a factor, default 1).
- 8-bit colour targets along the chain: the draw pass's opaque and transparent colour, the compose target
  (`PostprocessingPass.target`), the screen-effect chain (`EffectChain`: its target and two internal ones),
  illumination's output. Half-float or float already: bloom's and the glow light's own targets, the multi-sample
  accumulation (`MultiSamplePass.composeTarget`, by type), wboit and dpoit, illumination's multi-sample compose.
- So light above 1 is cut at the first 8-bit store: an emitter's `color * emissive`, bloom and the glow light added in
  the compose program.
- Tone mapping is the screen-effects extension's (`ToneMappingEffect`, first of the colour stage, once on the
  accumulated image): it decodes sRGB, scales by its exposure (in stops, relative to the operator's grey), applies AgX,
  ACES or neutral, divides by the curve at white (a white background white) and encodes again: a curve over a clamped
  image.
- The products know `premultiplied-rgba16f` (`FrameProductEncoding`, `colorEncoding`), so a half-float colour product
  is already described.
- About 20 uses of the draw pass's colour textures hold them directly (the compose IO, the copy, postprocessing's
  renderable, multi-sample's compose, illumination, the image pass, the headless screenshot).

## Design

- **The output step, in core**: one built-in step of the chain, the boundary between scene light and display values:
  the exposure, a tone curve (`none`: a clamp; AgX, ACES, neutral: the extension's operators moved into graphics),
  then the encode (sRGB where the space is linear). First of the colour stage, where tone mapping is today: the
  `optics` stage (depth of field, motion blur) before it sees the scene's light (HDR, linear), the colour stage's looks
  after it (depth tint, grading, the vignette), `antialias` and `final` (FXAA's and SMAA's luma edges, CAS, dither) see
  display values in 0..1 as today. With an 8-bit display chain and the curve `none` it draws nothing (no program, as
  today). The extension's `ToneMappingEffect` is removed (its programs, operators, grey exposures and tests move); the
  extension keeps its looks.
- **The output step's settings** (`PostprocessingParams.toneMapping`, shown with the canvas's effects): `operator`
  (`none` default: today's images), `exposure` (stops before the curve, relative to the operator's grey: as the
  extension's), `white` (default 1: the light up to it rolled off, above it clipped; the curve divided by its value at
  `white`, a white background white). The renderer's `exposure` (a factor in the light) stays as it is.
- **Range on demand**: the colour targets up to the output step are half-float while light above 1 is made or mapped
  (`isHdrRequired`: bloom or the glow light draws, so with something emissive; the output step's operator not `none`),
  8-bit otherwise (memory, bandwidth). Bloom is on by default (emissive mode), so an emissive scene's chain is
  half-float at the defaults, its image today's: with no effect before the output step, its clamp is the clamp of the
  first store. A scene with nothing emissive stays 8-bit.
- **Space as a runtime setting**: `colorSpace: 'display' | 'linear'` (the renderer's, so a canvas prop; default
  `display`). Colours are decoded where the shaders read them, by a define (switching recompiles the programs once, as
  other defines do; no representation's colour data is made again): the theme colours (`assign-color-varying`,
  `assign-material-color`, the site and interior colours), the renderer's uniform colours (highlight, select, fog, the
  clip and marking colours, outlines), the background (its colour, images and skybox), text, volume transfer colours.
  Lighting, fog, occlusion, transparency blending, illumination's tracing and the compose in linear light; sRGB encoded
  by the output step. Exports and the drawing buffer stay 8-bit sRGB.
- **The colour type**: half-float while HDR is required or the space is linear (8-bit linear bands in the darks), 8-bit
  otherwise. Where the context has no half-float render target it filters (`halfFloatRenderTarget`,
  `halfFloatTextureLinear`: the colour targets are sampled linearly): 8-bit always, HDR not kept (the chain as today)
  and linear unsupported (said as the canvas says other unsupported features). Blending into half-float needs no
  capability of its own (WebGL2's `EXT_color_buffer_float` blends 16-bit floats; only 32-bit needs `EXT_float_blend`;
  WebGPU `rgba16float` blends).
- **Switching the type in place**: a render target's type changes as a resize changes its size
  (`RenderTarget.setType`: WebGL re-specifies the storage of the same texture object, WebGPU makes a new texture and
  bumps its generation, its pipelines keyed by the target's format already), so the textures held by the other passes
  stay valid. Switching re-allocates the colour targets once; pass targets are made and released on use
  (`pass-targets.md`). Plans switch through their builder (`PassBuilder.setType`, `typeOf`): drawing makes the switch,
  preparing records it and describes the targets as of it (`describeTarget`'s `types`), so a prepare for other props or
  a stand-in scene leaves the live targets and their contents as they are. The frame's colour type is decided by
  `DrawPass.planFrame` (`colorTypeFor`) and switched by `planScene`. A commit that changes it (the first emitter)
  prepares the whole scene and holds the frames until that is ready: the objects drawn so far have no pipelines of the
  new formats. The other colour targets follow: the volume pass's the image it is composited onto, the emissive renders
  the scene's, the tracer's input half-float in linear light (its lit colour clamped at 1, as its 8-bit storage did).
- **The display transform**: the output step's last stage, by the canvas's output colour space (`srgb` default,
  `display-p3`) and range (`standard` default, `extended`). P3: the linear colour converted to P3 primaries (a 3x3
  matrix) before the encode, the canvas configured as P3 (WebGL `drawingBufferColorSpace`, WebGPU `configure`'s
  `colorSpace`); without the conversion every colour is oversaturated. It gains little while every input is sRGB (the
  themes' 24-bit colours: lighting, blending and bloom mix inside the sRGB gamut); worth it with saturating looks
  (grading above 1) or wide-gamut colours (a later change of the colour type). Extended: an `rgba16float` canvas with
  extended tone mapping (WebGPU's `toneMapping: { mode: 'extended' }`, where the browser has it; WebGL's half-float
  drawing buffer where it has it, else standard), the light above 1 shown above white on an HDR screen in place of a
  tone curve: the glow of emitters, bloom and the glow light as light. Exports (images, video) stay sRGB and standard,
  tone mapped by the output step's curve whatever the canvas shows (an image or frame is drawn through the output step
  with the standard transform).
- **Bloom and the glow light**: their targets are half-float already; they add into an HDR compose, so a glow can exceed
  white until the output step. Bloom's threshold stays relative to display white (1); emitters above 1 (an emissive
  strength above 1) bloom more.
- **What stays**: the lighting clamp at 0.99 (its reason holds; a specular above white is a later choice), marking
  (drawn after the chain, display colours), exports (8-bit sRGB); the drawing buffer 8-bit sRGB until the display
  transform's step.

## Steps

1. The colour type and the demand: `getHdrColorType(graphics)` (`fp16` with `halfFloatRenderTarget` and
   `halfFloatTextureLinear`, else `uint8`) and `isHdrRequired(props, scene)` (bloom, the glow light drawing); unit
   tests. Done (`passes/hdr.ts`); the output step's operator joins the demand in step 4.
2. A render target's type in place: `RenderTarget.setType(type)` on both backends (WebGL: the texture's format,
   internal format and type re-specified, the GL object kept, its framebuffer attachments valid; WebGPU: a new texture
   of the format, the generation bumped), its byte count by type. Tests: unit (the byte count), headless WebGPU and
   WebGL (a draw after a switch reads back; the holders of the texture see the new storage). Done: `Texture.setType`
   (optional: 2d colour textures of both backends, `ubyte`, `fp16`, `float`; the kind with it), `RenderTarget.getType`
   and `setType` (the drawing buffer's and outside targets' fixed, `FixedTargetType`); tests: headless WebGPU (3 kept
   in half-float, the same texture, a new view; back to 8-bit clamped), WebGL medium (the same GL object re-specified,
   drawn into after a round trip: the native backend is WebGL1, its half-float storage checked by its specification).
3. The draw pass's colour targets (opaque, transparent), the compose target and illumination's output by the colour
   type, switched per frame where the demand changes; the compose program's output unclamped (the emission, bloom and
   the glow light above 1); the products' encoding by type (`colorEncoding` already). Tests: a headless WebGPU readback
   of the compose product (an emitter of strength 3: above 1 there); the default visual cases unchanged. Done:
   `DrawPass.setColorType` per frame in `planScene` (half-float while the post-processing pass composes and
   `isHdrRequired`), the generation of a texture bumped by a type change (`PassTargets`); the compose program had no
   clamp of its own (the 8-bit store was it). The headless screenshot reads through the image pass's copy
   (`ImagePass.getImagePixels`: any type to rgba8), not `readRenderTarget` (rgba8 only). Illumination's output moved
   to step 5 (it composes bloom itself). Tests: headless WebGPU (an emitter fully emissive: red above 1.5 in the
   half-float product with bloom on, 255 on screen; 8-bit without bloom, the same screen after). Images (the
   postprocessing cases against the draw pass forced to 8-bit): most within 2 levels (rounding); transparent emitters
   keep their hue (an orange emitter no longer clipped to yellow, up to about 100 levels) and the glow light takes
   the emitters' light above 1 (an emissive surface, the caps: up to 11), intended; but without the output step every
   chain effect reads light above 1 (grain no longer darkens a bright emitter: up to 205), fixed by step 4.
4. The output step in core: tone mapping moved from the extension into graphics (`effects/tone-mapping.ts`, its GLSL
   and WGSL programs, operators, grey exposures, tests), with `none`, `white` and its input unclamped, as a built-in
   step (always listed, first of the colour stage; no program for `none` on an 8-bit chain); the chain's targets typed
   per stage (half-float up to the output step, 8-bit after); the extension's `ToneMappingEffect` and `ToneMapping`
   entry removed, `ScreenEffects` without it. Tests: the order; unit (white 1: the extension's grey exposures);
   headless (an emitter above 1 rolled off below 1 by AgX, not clipped); FXAA and SMAA images unchanged at the
   defaults. Done: `toneMapping` (on/off, off the default: `none` as off) in `PostprocessingParams` with `white` (in
   linear light: an emitter's display 2 is about 5), `ToneMappingEffect` in `DefaultEffects`, per sample (the
   extension's ran once on the accumulated image: per sample the samples are averaged as displayed and antialiasing
   sees display values); `isHdrRequired` with tone mapping on. The chain's boundary (`EffectChain.setHdr`, by the
   draw pass's colour type and the image `planChain` is given): the output step drawn where the input is half-float
   (a clamp where off; not once on an accumulated image), the effects before it into half-float targets of their own
   (`internalHdr`, made on use), the step and after into 8-bit ones. Prism shows it under Advanced. The headless
   screenshot's reader released after each image (`getImagePixels` `release`: no read buffer kept). Tests: unit (the
   descriptor, the default, the demand; the chain: forced on half-float input, the target types, not in the output
   phase), headless WebGPU (white 1 clipped, 16 rolled off below white). Images against 8-bit: grain back within 2
   levels; tone mapping over bloom rolled off (the cores white, not clipped yellow), intended.
5. Illumination and multi-sample under HDR: the accumulation already float (no clamp to remove: checked); stereo and
   multi-sample visual cases. Done: the traced light goes above 1 by itself (an emitter's colour times twice its
   strength added on the lit colour, the light it casts on what it hits; only the ambient and directional light of a
   bounce is capped at 0.99), so the tracer's compose target, illumination's output and its transparent layer switch
   by the same demand (`IlluminationPass.setColorType` per `plan`); the compose program has no clamp, the denoiser
   reads the float accumulation. Multi-sampling: the output step per sample (step 4), its accumulation half-float
   already. Tests: headless WebGPU (traced red above 1.5 in the half-float compose target with tone mapping on;
   white 16 rolled off; 8-bit again when off). Images (postprocessing, illumination, clip ghost, transparency cases on
   three profiles) unchanged against the commit before: one pixel of 6 levels.
6. Cost and images of the range: memory at 2560x1440 (a half-float colour target 29.5 MB against 14.7: about five of
   them on demand), frame time (`passes/*`, bloom and glow light on); the visual suite at the defaults unchanged, the
   bloom, glow light and tone mapping cases by eye (a strong glow rolled off, not a white blot). The canvas settings
   (classic and Prism) show the output step's settings. Measured (RTX 4070 Ti, 2560x1440, `passes/*` with `--gpu-timing
   --byte-notes`, against the draw pass forced to 8-bit): memory +42 MiB in HDR frames (the opaque, transparent and
   compose colour targets half-float, 14 MiB more each; +56 MiB with the transparent glow light), none otherwise
   (`passes/spheres`, `passes/emissive` without bloom: the same); frame time +5 to 10 % at 1440p (bloom 0.79 -> 0.87 ms
   WebGL2, the glow light 1.20 -> 1.26, the glow light with bloom 1.31 -> 1.37 ms GPU; WebGPU 1.41 -> 1.43 ms GPU), the
   output step's clamp 0.02 ms. Images by eye: tone mapping over bloom rolls the emitters' cores off (white 1: to white,
   not clipped yellow; white 8: their hue kept), the same on WebGPU and WebGL (`tone-mapping/bloom-white`). The classic
   simple settings and Prism show tone mapping under Advanced. `white` keeps the mid-tones: the grey exposure solved per
   operator and white on the CPU (`getToneMappingGreyExposure`, `tone-curves.ts`: the programs' curves, bisection,
   cached; at white 1 the calibrated -2.26, -0.66, 0.16), where the curve normalised at white alone darkened them (white
   8 about a stop); a higher white then lowers the contrast of the brights instead.
7. The space: `colorSpace` (renderer prop, runtime), the decode define and its uses in the draw programs (both
   backends), the uniform colours, the background, the output step's encode; the colour type half-float while linear;
   unsupported without half-float. Tests: unit (the prop recompiles once, the define), headless (a mid-grey theme
   colour, unlit, reads back as the same display grey with `linear` and the curve `none`: decode and encode round trip),
   the visual suite at `display` unchanged. Done: `RendererProps.colorSpace` (`display` default, `linear`), the global
   define `dLinearColor` (`GlobalDefineSchema`, every renderable, `Scene.setGlobals`, the precompile's globals and key;
   ignored by the variants without colour but emissive), switching recompiles once. Decoded where the colour is final,
   after overpaint (`assign-material-color`, `material.wgsl`, the emissive colour), in direct volume and image (after
   the palette), text's background and border, the interior colour; splats encode the material, add their view-dependent
   colour (display values, as 3D Gaussian splatting) and decode the sum. Uniform colours decoded on the CPU
   (`colorToVec3`, core's `Color.toVec3Linear`: not quantized): the renderer's (background, fog, lights, ambient,
   highlight, select, dim), the compose's (fog, outline, occlusion), illumination's and tracing's (fog, the renderer's
   ambient), the clip ghost's; the background pass by a uniform (`uLinearColor`, its image, skybox and gradients). The
   output step encodes (`uInputLinear` from `EffectIO.linear`: linear up to and into the step), as a clamp where off;
   the colour type half-float while linear (draw pass, illumination); display with a console note where the context has
   no half-float target it filters. The classic simple settings and Prism show it under Advanced. Helpers: the overlay
   (after the output step) drawn with the renderer's colour uniforms in display values (`Renderer.withDisplayColors`:
   fog, lights as set, highlight), so it looks as in display; the debug helpers and the pointer (into the scene's image,
   before the output step) with the scene's colour space (`dLinearColor` on their scenes, `Scene.setGlobals` a no-op
   where unchanged). Products: a colour product in linear light says so (`premultiplied-linear-rgba16f`, `-rgba32f`,
   `colorEncoding`'s `linear`, by `EffectChain.resultLinear` and `DrawPass.chainLinear`). Tests: unit
   (`Color.toVec3Linear`; the shaders compiled with `dLinearColor`), headless WebGPU (an unlit mid-grey 0.216 in the
   half-float image, 128 on screen in both spaces; lit, the shading differs). Multi-sampling, after: in linear light the
   output step runs once on the accumulated image (`EffectChain.phaseOf`), the samples averaged in linear light (a dark
   edge on white no longer darkens: up to 57 levels on `renderer/multisample/on`), the per-sample chain keeping the
   light (its effects and its own target half-float, what is accumulated); per sample still where the helpers' overlay
   is drawn (it follows the image stages).
8. The space's images: new visual cases at `linear` (transparency, fog, SSAO, illumination, bloom), judged by eye
   against `display`; docs (what changes, when to use it); the setting in the canvas settings. Done:
   `color-space/linear/*` (ten cases of the postprocessing and renderer groups in linear light, WebGPU matching WebGL).
   By eye, with the light settings as tuned for display, linear was flat (an unlit side ambient 0.4 shows as 0.66 once
   encoded: the light term shows as about its 1/2.2 power) and SSAO weaker; so the light intensities are converted in
   linear (`getLightIntensities`): the ambient `a` to `a^2.2`, the key lights scaled so that `a + K` becomes `(a +
   K)^2.2`, the unlit and fully lit sides as in display (halfway 0.77 against 0.70), no new setting. Bloom, stronger
   in linear: step 10. Docs:
   `v6/graphics/color-and-light` (light above white, tone mapping, the linear colour space).
9. The display transform (later, after steps 4 and 7): the output step's last stage by the canvas's colour space and
   range; extended range on WebGPU where the canvas supports it (feature-detected; standard otherwise, said), the
   output step's curve then off for the screen and on for exports; Display P3 output as an option (the primaries'
   matrix, the canvas configured). Tests: headless (P3: an sRGB primary converted to its P3 coordinates; extended: a
   value above 1 reaching the canvas texture), exports unchanged by the canvas's transform.

   The extended range done: `Canvas3DContext.Props.displayRange` (`standard` default, a runtime prop as the
   resolution: switched to compare), `GraphicsContext.setDisplayRange` returning the range in effect
   (`Canvas3DContext.displayRange`). WebGPU: the canvas configured again (`rgba16float`, `toneMapping` extended),
   extended only where `getConfiguration` confirms it (an unknown `toneMapping` is ignored: the half-float canvas then
   clamps as a standard one); without a canvas a half-float drawing buffer; the pipelines drawing into it made for its
   format (cached by the target's formats). WebGL: none (no browser shows a WebGL canvas above white). The canvas's
   passes only (`DrawPass.setExtended`; an image pass's never: exports standard): the scene half-float, the output step
   keeping the light (no curve or clamp, the exposure alone, sRGB extended past 1), the targets after it half-float
   (the chain's, multi-sampling's colour target, illumination's by the demand). The 8-bit reads of the drawing buffer
   clamp (`readDrawingBuffer`); `readDrawingBufferData` keeps the values. The effects after the output step clamp to
   1 only in the standard range (`EffectIO.extended`: colour grading, dither and grain, the colour vision simulation
   took the light back to white, seen on a phone; grain's mid-tone weight bounded at white); the rule for effects in
   the docs (Writing a screen effect, Light above white). The viewer logs an extended range asked for
   and not available (`PluginContext.setCanvas3DContextProps`). Tests: headless WebGPU (the emitter above 1 in the
   drawing buffer plain, multi-sampled, temporal, in linear light, tone mapped, bloomed, traced; the 8-bit read and an
   export unchanged; standard again clamped), visual `color-space/extended/*` (five cases on an extended canvas, the
   capture the same as each case's; Chrome confirms the range on WebGPU), the standard range unchanged. To judge by
   eye: an HDR screen (whether Safari on iOS confirms extended is to be seen there).

   Display P3 deferred: on its own it shows the same picture. Every input colour is sRGB (themes, palettes, the
   background, images) and lighting, blending, fog and bloom only mix them, so nothing leaves the sRGB gamut; sRGB
   converted to P3 coordinates on a P3 canvas is what the browser shows of an sRGB canvas (colour managed). It pays
   off with colours outside sRGB: wide-gamut input (P3 in the themes and colour params, a change of the colour type:
   Decisions open) or looks saturating past sRGB (grading's saturation), and then only if the image keeps the values
   outside the gamut to the end (half-float, no clamp at 0: the 8-bit targets and the clamps cut them today). Its
   design when it comes: the conversion as the last stage before the canvas, over everything drawn into it (the
   helpers' overlay, marking and the effects after the output step are sRGB too), a final pass per backend before
   presenting; the canvas configured as P3 (WebGPU `colorSpace`, WebGL `drawingBufferColorSpace`), a runtime prop as
   the range.
10. Bloom in linear light (done). Linear bloom is stronger and wider than display bloom at the same settings (the
    montage of step 8: most on black under tone mapping). Why: bloom adds its blurred light, and the encode lifts small
    linear values most (0.05 linear shows as 0.25): the halo's faint tail, invisible in display, shows far out. Not a
    strength factor (the lift is a power, as the lighting's, step 8: a factor matching the core leaves the tail too
    wide, one matching the tail dims the core). Design: in linear, the bloom chain works on display values, its result
    decoded where the compose adds it. The luminosity pass (its threshold already relative to display white) encodes
    its input (the scene colour or the emissive render, `tColorOpaque`, `tEmissive`, linear in linear) to sRGB, the
    down and up chain blurs display values as in display, and the compose (`postprocessing.frag`, illumination's
    `compose.frag`, both backends) decodes the bloom before adding it (a uniform, `uBloomLinear`, as the background's
    `uLinearColor`). On black the result is display's exactly (the encode undoes the decode); over a lit surface the
    halo adds slightly less than display's (light sums, not sRGB values: the physically right part kept). Light above
    1 kept (the encode and decode take values above 1). The glow light unchanged: it lights surfaces (times their
    colour), right in linear as it is; checked by eye with the bloom. Steps:
    a. Measure first (the reason for the design): the radial profile of the halo around an emitter on black
       (`bloom/emissive-wide`) and over white (`bloom/emissive`), display against linear; half-maximum radius and
       the tail's reach (the distance to 1 level), in a scratch script over the visual cases' images.
    b. The luminosity pass's encode and the composes' decode by the uniform (set from `RendererProps.colorSpace`
       where the bloom producer binds, `BloomProducer`, as the outline's and occlusion's colours); the bloom targets'
       type unchanged (half-float with linear filtering, else 8-bit: display values in 8-bit as before).
    c. Tests: headless WebGPU (an emitter on black: the halo at three distances within 2 levels of display's in
       linear; over white less than display's, not more); the `color-space/linear/*` bloom cases by eye against
       display (bloom on white, wide on black, under tone mapping, transparent emitters), the visual suite at display
       unchanged.
    d. Docs: the Colour and light page's bloom note (no longer "lower its strength"), the plan, the changelog.

    Done. Measured (the halo at 8 / 24 / 48 px from the emitter's edge, on black): display 50 / 16 / 9 levels, linear
    123 / 72 / 53 before, display's after. Over white the halo added as light all but vanishes (white plus light
    stays white), while display's glow covers the background with its colour (a peach halo); so the compose takes the
    glow's cover of the background (the alpha) from its display value, its light from the decoded one: the halo shows
    on white as a paler haze, not peach (matching display's would need the background colour in the compose: not for
    gradients, images or a transparent background). Headless WebGPU: the halo on black within 2 levels of display's
    at every pixel of a row (the emitter itself shaded in linear: its specular differs). Visual: only the three linear
    bloom cases changed (display unchanged on all profiles, WebGPU matching WebGL). The glow light needed nothing (it
    lights surfaces; its case unchanged).

11. HDR exports (b done; c and d deferred). Images and videos keep the light above white for an HDR screen, the standard export
    unchanged. Why: the extended range shows it on the canvas only; a figure or a frame shared from it is standard.
    a. Groundwork: an image pass in the extended range (its draw pass `setExtended`, as the canvas's: the light above
       1 kept through the chain, the output step by the exposure alone), its result read as half-float
       (`readTextureData`); the standard image of the same frame drawn as today (tone mapped as set). The two from
       one scene state, the camera and samples the same.
    b. The gain-map JPEG ("Ultra HDR", JPEG/R; Android's Ultra HDR Image Format v1.1, Adobe's `hdrgm` and ISO 21496-1):
       the base is the standard image as a JPEG (any viewer shows it), the gain map a second JPEG appended after it,
       per pixel `log2((hdr + 1/64) / (sdr + 1/64))` in linear light normalised between the content's min and max
       boost (gamma 1), one channel (the max of rgb) at a quarter of the size or full where edges need it (measured).
       Metadata: the primary's XMP (`hdrgm:Version` and the `Container:Directory` naming the gain map's length), the
       gain map's XMP (`GainMapMin`/`Max` as log2, offsets, `HDRCapacityMin` 0, `HDRCapacityMax` the max boost) and
       ISO 21496-1 in both (APP2: the primary a version-only block, the gain map the fractions, big-endian), the MPF
       APP2 in the primary (two entries, the gain map's offset from the TIFF header). A setting: the headroom, the
       most light above white kept (default 4x, 2 stops), the boost clamped to it. Before writing: the constants not
       yet checked against libultrahdr's headers (the MPF tag IDs, types and attribute bits, the ISO flag bits,
       whether the ISO identifier ends in a NUL). JPEG encoding as the image export's (the browser's or the
       headless one's), the segments inserted after it.
    c. OpenEXR (deferred, on demand): linear light (the extended image decoded), half-float RGBA, scanlines, no or ZIP
       compression: for compositing (Blender, Nuke, Photoshop), not for viewing. Deferred: Mol*'s exports are figures
       and slides, which no viewer of EXR serves, and showing HDR is the gain-map JPEG's; the users are animators who
       composite, who want image sequences, best with depth and mask passes beside the colour (depth of field and fog
       in post): a feature of its own.
    d. Video (deferred): the browser's 10-bit encoders checked first (`VideoEncoder.isConfigSupported`: HEVC Main10,
       AV1 and VP9 profile 2 with BT.2020 primaries and HLG or PQ), the result reported; HDR video only where they
       exist, HLG by default (degrades better on a standard screen), the frames converted in a shader before the
       read-back.
    e. Tests: unit (the container parsed back: segments, XMP, ISO bytes, MPF offsets; the gain map decoded and
       recombined at full headroom within a tolerance of the HDR image), headless WebGPU (an emitter's
       recombined value above white, the base equal to the standard export). By eye: the iPhone's Photos (a
       gain-map JPEG shown brighter than white), Chrome on an HDR screen.
    f. Docs: the Colour and light page (exports), the image export's settings; the changelog.

    a and b done. `ImagePass.getHdrImagePixels`: the image pass's draw pass extended for the render, the image copied
    top-down into a half-float target and read as floats (`readTextureData`, the rectangle on the CPU); standard again
    after. `@molstar/io/writer/gain-map-jpeg`: `computeGainMap` (three channels, the metadata one: libultrahdr's
    default; the per-channel gain keeps an emitter's hue), `writeGainMapJpeg` (the constants as libultrahdr writes them:
    MPF big-endian, `MM`, the ISO identifier with its NUL, flags 0x40, the fractions by continued fractions),
    `applyGainMap` (the reader's recombination, for tests). The screenshot helper's format `jpeg-hdr` (quality, headroom
    1.5 to 16, default 4): both renditions, the base and the gain map encoded by the browser, a plain JPEG where nothing
    is above white or there are no half-float targets (logged); Prism's Image export too (`export.image` format
    `jpeg-hdr`, `headroom`). The map at full size (libultrahdr's default; a smaller one not measured). Found: with
    multi-sampling the renditions differ at an emitter's edge (the standard averages its samples clamped at white, the
    HDR their light: brighter, as the extended canvas); per sample they are the same (tested within 2 levels, bloom on).
    Checked: a Chrome export parsed and decoded in Python (the MPF offset on the gain map's SOI, the XMP and ISO values,
    both images decoding). Tests: unit (the map recombined within a level, the container parsed back, the ISO bytes, the
    fractions), headless WebGPU (the HDR rendition above white, a crop, the standard read after unchanged, the
    renditions the same per sample). By eye: the iPhone's Photos, to be seen.

12. One light setting, HDR automatic (done). Why: three settings (`colorSpace`, `toneMapping`,
    `displayRange`) make a puzzle of which only three combinations make sense, and the extended range set on a standard
    screen is worse than standard (the curve skipped, the light clipped by the screen), with nothing telling the
    person.
    a. A light mode in the canvas settings (Lighting, first): `classic` (display, no tone mapping, standard: today's),
       `natural` (linear, neutral), `hdr` (linear, neutral, the range automatic). A preset over the three, not a fourth
       setting the renderer reads: picking one sets them, changing one of them by hand shows the mode as `custom`
       (the three stay in Advanced for that). Session files keep the three, as today.
    b. `displayRange: 'auto'` (the canvas context's): extended where the screen shows HDR
       (`matchMedia('(dynamic-range: high)')`, followed as it changes: a window moved to another screen, HDR switched
       off) and the canvas confirms it (`getConfiguration`), standard otherwise; `hdr` mode sets it. `extended` kept
       for testing (forced). The curve then serves both: skipped where the range is extended, the standard screen
       tone mapped, so moving between screens never clips. The default stays `standard`.
    c. What is in effect shown beside the setting: "HDR: on (this screen)", "HDR: not available (standard screen)",
       "HDR: not available (needs WebGPU)"; the log line of `setCanvas3DContextProps` kept for scripts.
    d. The image export's JPEG HDR offered first where `hdr` mode is on (the export's choice, not the screen's: a gain
       map is made on any screen).
    e. Tests: unit (the preset sets the three; a hand change shows `custom`; `auto` by a faked `matchMedia` and
       canvas: extended, standard, and back on a change), headless WebGPU (`auto` without a screen: standard). By
       eye: the iPhone (HDR on, the mode switched), a standard screen (`hdr` mode as `natural`).
    f. Docs: the Colour and light page led by the three modes (what each is for), the settings named by them.

    Done before it: the operators. Neutral the default (when tone mapping is on), as it keeps the hues; a fourth,
    extended Reinhard on luminance (`reinhard`, Reinhard et al. 2002 eq. 4: `L (1 + L / white^2) / (1 + L)`, the
    colour scaled with its luminance), a standard operator for data colours. Measured on Mol*'s colours (element and
    chain colours, 8-bit, the change of the worst channel), at white 1: neutral up to 50 (orange; the toe saturates mid
    colours, darkens dark ones), AgX up to 53 (the nitrogen blue toward cyan, sulfur yellow washed), Reinhard 0 (the
    identity, as off); at white 4: neutral 56, AgX 70, Reinhard per channel 55, Reinhard on luminance 17 but 52 on
    bright yellow (a channel past 1, clipped). An emitter (2, 1.2, 0.2) at white 8: Reinhard's red passes 1, clipped
    toward yellow. Tried and dropped: a curve of our own (the identity below a knee, the brightest channel compressed
    above it: at most 11 at white 4, an emitter kept orange), better on these numbers but not a standard operator
    (decided: standard ones only, citable in a figure's methods). Visual: `tone-mapping/reinhard` (the primitives
    within a level of tone mapping off), `tone-mapping/bloom-white-reinhard`; the AgX cases pinned to AgX (their look
    described), not the default.

    Done: `canvas3d/light-mode.ts` (`LightModeParam`, `getLightMode`, `lightModeProps`, `describeDisplayRange`): the
    modes as exact presets (tone mapping on, neutral, exposure 0, white 1), any other value `custom`; a mode picked sets
    its three (re-set where unchanged: the same values), `custom` sets nothing. The mode spans the canvas's props (the
    colour space, tone mapping) and its context's (the display range: the drawing buffer's, shared by the context's
    canvases, so the context's alone: tried as a canvas prop handed to the context, dropped as a setting in two
    places): `getLightMode(props, displayRange)`, `lightModeProps(mode)` `{ canvas, context }`,
    `PluginContext.setLightMode` (both, one `settingsUpdated`) and `lightMode`. `auto` by `isHdrScreen`
    (`(dynamic-range: high)`), its `change` followed by the canvas context, the plugin passing the context's changes
    on as `settingsUpdated` (the status kept up); none without a canvas (standard). The plugin logs a range it can't
    show where asked: forced extended, or `auto` on an HDR screen; not `auto` on a standard screen. The classic
    settings: Light first under Lighting (both parts), the display range under Advanced as before, the status in their
    descriptions; Prism: Light in the Lighting section (`CanvasState.displayRange`, `sectionContextProps`), the status
    in its description (`CanvasState.hdr`), the display range in Performance as before. Checked in Chrome with
    `(dynamic-range: high)` faked (CDP does not emulate it): `auto` standard, extended when the screen turns HDR,
    standard again. Tests: unit (the modes read back from what they set, a hand change `custom`, the status texts; the
    plugin's mode and log), headless WebGPU (`auto` standard without a screen, forced extended, the modes set and read
    back). d: `lightModeImageFormat(mode)` (`light-mode.ts`), JPEG HDR in `hdr`, PNG otherwise: the format of the
    classic export (`ViewportScreenshotHelper`, on `settingsUpdated`) and Prism's (its form, on `CanvasState.light`)
    follows the mode until one is picked (another format there stays). Tests: unit (both: the mode switched back and
    forth, a picked format kept).

## Decisions open

- The default operator: tone mapping stays off by default (today's images); when on, neutral (decided: the hues kept;
  extended Reinhard for data colours). The default light mode: classic (decided: today's images).
- Linear targets: half-float (decided: one type for range and space). sRGB 8-bit targets (`rgba8unorm-srgb`,
  `SRGB8_ALPHA8`) not taken: they would pay off only if tone mapping alone stopped requiring the range (Natural and HDR
  set it on), for 42 MiB at 2560x1440, at the cost of a new type and a whole-scene prepare on the first emitter in
  Natural.
- The renderer's exposure next to the output step's: kept apart (recommended: the light's factor and the curve's stops
  do different things) or merged.
- A specular above white (the 0.99 clamp lifted with HDR): later, with the space.
- Wide-gamut colours (P3 in the themes and colour params): a change of the colour type, not planned here; Display P3
  output (step 9, deferred) comes with it.
