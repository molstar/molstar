# Text

Labels and annotations as text geometry (`geo/geometry/text/`): glyph quads from a page of signed distance fields, a
background plane and tethers, drawn by the text renderable in WebGL (`gl/webgl/shader/text.vert.ts`) and WebGPU
(`gl/webgpu/shader/text.wgsl.ts`).

## 1. Sizes

- **World units by default**: a unit of a label's size (the size theme's, times `sizeFactor`) and of its offsets
  (`offsetX`, `offsetY`, `offsetZ`) is an Å, scaled by `uModelScale`; a label grows and shrinks with zoom.
- **Or constant on screen**: `Text.Params.screenSize` > 0 (`uScreenSize`) makes a unit that many CSS pixels at any zoom,
  as `Mesh.Params.screenSize` does for meshes: one name, one unit, one meaning across geometries. Not hidden: a label's
  size on screen is a person's setting. Why: a label that must read at any zoom is otherwise resized by its caller every
  frame.
- **One formula**: a unit on screen is `uScreenSize` times the view size of a CSS pixel at the label's depth
  (`cssPixelSize` in the common GLSL and WGSL chunks, which meshes use too; the overlay camera's `getScreenSizeScale` is
  its TypeScript twin). The corners and the in-plane offsets take it at the depth the label is drawn at (after its depth
  offset), so its pixels are exact; `offsetZ` at the label's own depth.
- **An item's depth stays in world units**: the depth a label is drawn toward the camera by (the builder's `depth`, e.g.
  the radius of what it labels) is a length of the scene, not of the text.
- **The same layout on both backends**: the WebGL and WebGPU shaders place the quad, the background plane and the
  offsets identically.

## 2. Bounds

- **World units, sized on screen too**: a screen-sized text keeps the bounds of world units (its labels grown by their
  corners at the size theme's size). Why: they are what the scene's planes and a camera's fit hold; without the corners
  a lone label at a point has bounds of no extent and the planes cut its quads.
- **Not culled by them**: its size in the world depends on the camera (`uScreenSize` > 0: `DrawFact.CameraBounds`).
- **The overlay's planes** fit screen-sized text at its bounds grown by its depth offset at the size a unit has at the
  bounds' far side (`overlay-helper.ts`): its quads face the camera at their labels' depths, so only that offset reaches
  further in depth on screen.
- **The main scene's planes do not hold the depth offset of screen-sized text**: there it is `offsetZ` times the view
  size of a CSS pixel at the label's depth, unbounded as the view zooms out, and the planes are fitted from the world
  bounds alone (only the overlay adds the offset). So a label drawn in the main scene with `offsetZ` > 0 can pass the
  near plane and be cut zoomed out. Why: the scene's bounds stay independent of the camera (a camera's fit and the
  culling read them). A label that must not be cut is drawn in the overlay, or with `offsetZ` 0.

## 3. Atlas and fonts

### 3.1 One page of glyphs

- **Every font draws into one page** (`GlyphPage`), one image and one shared texture a context. Why: an atlas for each
  font was 43 MB on the CPU and again on the GPU, for a dozen glyphs.
- **A `FontAtlas` is a font's face**: metrics, text measure, and a map from grapheme to cell. `getFontAtlas(props)` keys
  by the CSS font alone (`getFontAtlasFont`), not by other Text props. The scratch canvas and distance-field arrays are
  shared by the faces.
- **Size**: 4096 texels wide, 512 rows, doubled up to 8192 (`GlyphPageSize`). The image object and the cells stay as the
  page grows, so texts are not rebuilt; its texture is uploaded whole once, otherwise only the rows written are (all of
  it past half the page or 64 glyphs, `TextureChanges`).
- **Shelves, each of one cell height**: qualities mix without waste. A cell includes the buffer its distance field
  needs, so cells touch.
- **Texture coordinates are in texels**, divided in the fragment shader by the size of the texture bound
  (`TextureSpecOptions.texels`). Why: a text is right before and after the growth is uploaded. WebGL1 has no
  `textureSize`: its render item sets a uniform from the texture at each draw, as another item may have grown it.
- **A background's coordinates are far below 0** (`TextBackgroundCoord`), tested against half of that. Why not `< 0`: a
  multisampled edge extrapolates a glyph's coordinates past its cell, by many texels in small text.
- **A full page is turned by the text that does not fit** (`turnGlyphPage`): that text moves whole to a new page, as it
  has one texture; earlier texts keep the old page until they go or rebuild. Texts whose glyphs the page has do not turn
  it. A text that alone fills a page draws placeholders, remembered, so that building it again does not turn pages.
- **The page's texture stays without a label** (`TextureImage.kept`), so a hover label coming back uploads nothing. A
  context frees a turned page's when it next acquires a shared texture, or when it is destroyed.
- **A web font that arrives drops its face**: its glyphs are drawn again into the page, the fallback's cells unused
  until the page is turned.

### 3.2 Fonts

- `fontFamily` stays a `PD.Select` of the generic families (`sans-serif`, `monospace`, `serif`, `cursive`): states, MVS
  and the UIs are unchanged. What a family draws with is `FontFamilyFonts[family]`, a CSS font-family list, generic
  last. Defaults are `@molstar/ui`'s theme stacks (`--msui-font-sans`, `--msui-font-mono`). Why not a free font param: a
  table keeps `PD.Select` and every state unchanged.
- `setFontFamilyFonts(family, fonts)` changes an entry, at startup: texts already built keep their glyphs until they
  rebuild.
- A family string not in the table (an old state, a value set through the API) is used as is.

### 3.3 Web fonts load when an atlas needs them

- An entry may name a web font: CSS `@font-face`, a Google Fonts stylesheet, a `FontFace` added to `document.fonts`.
  None downloads until used; adding a `FontFace` is how a font by URL is offered.
- Text visuals wait before building (`withFontAtlasFonts(props, build)`): `document.fonts.check(font)`, else
  `document.fonts.load(font)`, one download per font however many wait. Wired into the structure label visual, the loci
  shapes (label, distance, angle, dihedral), MVS custom and annotation labels and MVS primitives; their `createGeometry`
  / `getShape` may return a promise.
- The wait is at most 3 s (`FontLoadTimeoutMs`): a font behind a slow or silent network must not hold the state update
  that builds labels. Past it, labels draw a fallback, and keep it until something rebuilds them after the font arrived:
  nothing triggers that rebuild.
- A text built before its font arrived gets an atlas of fallback glyphs: built while the font was in flight (the camera
  helper, which does not wait; a visual past the timeout), or before the page knew the face at all (a stylesheet or
  `FontFace` added later: `check` is true for a family with no face). Whatever atlas is cached for the font is dropped
  when it arrives, in the reaction that settles the download, before any waiting visual runs: a visual that waited never
  gets a fallback atlas.
- `clearFontAtlasCache()` drops every atlas, the page and the load state: tests restore the module with it, and an app
  that changed its fonts can call it.
- A download that fails (or loads and still does not match) marks the font failed: no more waiting, and the fallback
  atlas stays cached. Why: `check` stays false after a failure, so without the mark every rebuild would wait again and
  draw every glyph again.
- A font list the canvas cannot parse (`Source Serif 4, serif`: an unquoted name with a token starting with a digit)
  leaves the canvas at the 10 px it is reset to; the atlas warns and draws the generic family instead.
- No `document` (Node, workers): nothing to wait for. node-canvas resolves the family list itself (Pango); register a
  font file with its `registerFont` before drawing.
- `load` is asked with the default text, so of a font split by `unicode-range` (Google Fonts) only the first subset is
  waited for. A glyph from another subset (`Ř` from latin-ext) is drawn with a fallback, which starts its download; the
  glyph stays a fallback for that atlas's life, and pairs measured after the subset arrived use the real font. Open:
  load with the label's text.

## 4. Layout

- A label's text is split into graphemes (`splitGraphemes`, `Intl.Segmenter`; ASCII by code unit): an emoji with its
  modifiers, a letter with combining marks, an astral character are one glyph each.
- Each grapheme's pen position comes from `TextMeasure` (`@molstar/core/util/text-measure`, adapted from pretext's
  `pair-context` fit, MIT, attribution in the file): the advance of a grapheme after another is the two measured
  together less the first, so the pair's kerning is in it. Widths are cached per atlas. Why: advancing by the atlas cell
  width (rounded up, clamped) put no kerning and uneven gaps in every label.
- A glyph's cell holds its ink (`actualBoundingBoxLeft/Right`) plus the field's buffer on both sides;
  `FontAtlasMap.left` is where the pen starts in it. Why: ink left of the pen (`j`) or past the advance (`f`, italics)
  was clipped. A cell is at most 1.5 lineheights wide: wider ink (`﷽`, an emoji sequence drawn as several emoji) is
  still clipped on the right, while the advance stays right.
- Spaces get a quad like any glyph. Why: skipping them leaves fewer quads than groups, and `createGroupMapping` sizes
  its buckets by the quad count.
- Not done: shaping across graphemes (ligatures, Arabic joining, Indic clusters), bidi, line breaks.

## 5. Rendering (WebGL and WebGPU alike)

- Coverage is anti-aliased over one pixel: `sdfPerPixel` is the screen-space change of the field (`length(dFdx, dFdy)`,
  sampled at the top of `main`, before anything can discard: derivatives need uniform control flow, WGSL rejects them
  otherwise), coverage `clamp((sdf - 0.5) / sdfPerPixel + 0.75, 0, 1)`. Why: a hard `sdf < 0.5` discard gave
  stair-stepped edges and broken thin strokes at small sizes.
- The +0.75 (not +0.5) puts the edge a quarter pixel out: one-pixel stems of small text stay solid, large text is
  unchanged to the eye.
- The fractional edge has alpha < 1 and is drawn in the transparent pass (`check_transparency` splits by alpha; text
  counts as half transparent in `opacityAverage`, so the pass runs whenever text is shown). Interior fragments stay in
  the opaque pass with depth.
- The border mixes into the fill by the fill's coverage; fill fragments at coverage ≥ 0.5 are pushed forward in depth as
  before, so a neighbouring glyph's border never covers them.
- Pick, marking, emissive and depth variants keep the hard edge at the field's middle.

## Open

- A device whose textures end below 8192 texels cannot take a page grown past its limit.
- Minification: no mipmaps on `tFont`; text a few pixels tall samples the 256 px field sparsely.
- Multi-channel SDF (MSDF) would keep corners sharp on very large labels; not needed at today's sizes.
- Multi-line labels (`\n`) and shaping (§4).
