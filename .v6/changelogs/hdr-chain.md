## Graphics: light above white kept to an output step

- While bloom or the glow light draws, or tone mapping is on, the canvas's colour images are half-float, so light
  brighter than white (an emitter's colour plus its emission, bloom, the glow light, the light traced under
  illumination) is kept until the output step; 8-bit
  otherwise, as before. A transparent emitter keeps its hue (an orange one no longer clipped to yellow) and the glow light
  takes the emitters' full light.
- Tone mapping is built into the canvas as its output step (`postprocessing.toneMapping`, off by default), no longer an
  effect of the screen-effects extension (`ToneMappingEffect` moved to
  `@molstar/graphics/canvas3d/effects/tone-mapping`, its params to `@molstar/graphics/canvas3d/effects/params`; the
  extension's `ToneMapping` entry removed). It maps the light kept above white (AgX, ACES, neutral), with a
  `white` setting for the light shown as white; off, it clamps at white. Depth of field and motion blur run before it,
  the colour looks, antialiasing, sharpening and grain after it on display values; per sample under multi-sampling. In
  Struct*'s canvas settings, its Tone mapping section.
- `RenderTarget.setType` and `Texture.setType`: a render target's colour switched between 8-bit and half-float in
  place.
- A linear colour space (`renderer.colorSpace: 'linear'`, `display` by default, switched at runtime: the programs
  compiled again once): colours decoded from sRGB where the shaders read them (themes, overpaint, palettes, images,
  the background, the renderer's and the passes' colours), lighting, fog, occlusion and blending in linear light, and
  encoded to sRGB again by the output step; half-float colour targets while on, display where the context has none.
  The light intensities are converted in linear so that the shading's contrast stays as in display (only how light
  mixes changes). Bloom is blurred in display values and added as light, so its halo is as in display on a dark
  background (a paler haze on a light one). In the classic canvas settings under Advanced, in Struct*'s under Lighting; docs: Colour and
  light.
  `Color.toVec3Linear` (core): a colour decoded to linear light, unquantized. The helpers look the same in both spaces;
  a frame's colour product in linear light says so (`premultiplied-linear-rgba16f`, `premultiplied-linear-rgba32f`).
- An extended display range (`Canvas3DContext` prop `displayRange: 'extended'`, `standard` by default, switched at
  runtime): on an HDR screen the canvas shows light above white (emitters, bloom, the glow light) brighter than white,
  where WebGPU and the browser support it (`Canvas3DContext.displayRange` tells the range in effect; the viewer logs it
  when not available); exported images and videos stay standard. `GraphicsContext.setDisplayRange`, and the WebGPU
  context's `readDrawingBufferData` (the drawing buffer's values above 1 kept). In the classic viewer's canvas settings
  under Advanced, in Struct*'s under This device › Graphics backend and Settings › Advanced.
- HDR images: the image export's format JPEG HDR (gain map), in the classic viewer and Struct*'s Export (`export.image` with `jpeg-hdr` and `headroom`): a JPEG of the standard
  image any viewer shows, with a gain map that shows the light above white on an HDR screen (iPhone and Android Photos,
  Chrome); its HDR headroom setting is the most light above white kept (4x by default). The export's format in the HDR
  light mode until another is picked (`lightModeImageFormat`). `ImagePass.getHdrImagePixels`
  (the image in the extended range, as floats), `@molstar/io/writer/gain-map-jpeg` (`computeGainMap`,
  `writeGainMapJpeg`).
- Tone mapping's operator is neutral by default (AgX before: it shifts saturated blues and yellows), and a new one,
  extended Reinhard (on luminance) for data colours: with its white at 1 the colours exactly as given, above it the
  light compressed with its hue.
- A light mode in the canvas settings (first under Lighting, in the classic viewer): Classic (as before, the default),
  Natural (linear light, neutral tone mapping) and HDR (as natural, the display range automatic); Custom where the
  colour space, tone mapping or display range are set otherwise; its description says whether HDR is on. The canvas
  context's display range takes `auto`: extended where the screen shows HDR and the browser supports it, following
  the screen. `PluginContext.setLightMode` and `lightMode`, `@molstar/graphics/canvas3d/light-mode` (`getLightMode`,
  `lightModeProps`), `Canvas3DContext.hdrScreen`.
