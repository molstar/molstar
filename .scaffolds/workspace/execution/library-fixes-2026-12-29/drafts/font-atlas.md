# Draft: one glyph texture for all labels

**Status: agreed 2026-12-29.** At its close it goes into the graphics scaffold's text design and `_spec/text.md` §3.1.

## What stands

Labels of one font already share a texture: `tFont` is a shared texture spec, held once per atlas image and context, and
new glyphs upload only their rows. What is left is copies of other kinds. Measured at the default quality with a
stand-in canvas (glyphs half the font size wide), counting the bytes given to the texture:

| Case | Uploaded |
|---|---|
| first label | 43.1 MB |
| a second one while the first is there, new glyphs | 2.7 MB |
| a third, no new glyphs | 0 |
| a label after the last one went (hover on and off), no new glyphs | 43.1 MB |
| a first label in bold (the scale line's) | 43.1 MB |

- **An atlas is allocated for 350 glyphs up front**: 43 MB on the CPU and again on the GPU. Twelve glyphs fill 2.7 MB of
  it, all of ASCII 8 MB.
- **Each font has its own**: family, style, variant, weight and quality each make another 43 MB pair. Labels and the
  scale line are two: 86 MB on the GPU, 86 MB on the CPU.
- **The texture goes with its last label**, so a lone label that comes and goes uploads all of it each time.
- **A full atlas stays full**: later glyphs are placeholders for as long as the atlas is cached.

## Decision

**Glyphs of every font go into one page that grows.** Uploading only the filled rows of today's atlas is not enough: it
saves the transfer and keeps every copy.

- **Page**: one `TextureImage`, 4096 wide, starting at 512 rows (2 MB), its height doubled when a glyph does not fit, up to
  8192 rows (33.6 MB, about as many glyphs as an atlas holds today). It is the same image object after it grows, so every
  text holding it stays right and the shared texture reloads once for all.
- **Fonts**: `FontAtlas` keeps its API and becomes a light face: its metrics, text measure and map from grapheme to cell.
  Its `texture` is the page. The scratch canvas and distance-field arrays are shared by the faces, not one set each.
- **Packing**: shelves, each of one line height, so qualities mix without waste. The cells and their buffer do not change,
  so the picture does not.
- **Texture coordinates in texels**: they are divided by the texture's height today, which growth would break. The text
  stores texels and the shader divides by the size of the texture bound (`textureSize`, `textureDimensions`), so a text
  is right before and after the growth uploads. WebGL1 has no such call: it gets a size uniform from the backend, set
  with the texture, as data textures do.
- **The background's marker** (coordinate 10, tested as `> 1`) becomes a negative coordinate.
- **A full page is turned**: texts begun after it use a new page and the faces' maps start again; the old page lives until
  its texts go. A text that fills a page while it is built draws placeholders for the rest, as today, and warns once.
- **The current page's texture is kept** by a context when its last label goes, until the page is turned or the context
  destroyed, so a hover label uploads nothing when it returns.
- **Web fonts**: a font that arrives drops its face, so its glyphs are drawn again into the page. The fallback's cells stay
  as waste until the page is turned.

## What it gives

| | Now | Then |
|---|---|---|
| first label, on the GPU and on the CPU, each | 43 MB | 2 to 4 MB |
| labels and the scale line, each | 86 MB | 4 to 16 MB, by the glyphs used |
| a hover label coming back | 43 MB uploaded | 0 |

The second column is computed from the cell sizes; the lane measures it.

One CPU copy stays: a grown texture, a restored context and a second context are uploaded from it. Contexts are different
devices, so each has its own texture; several `Canvas3D` of one context share it.

## Alternatives

- **Upload the filled rows only**: less transfer, every copy kept.
- **A smaller atlas for each font that grows**: most of the memory back with less change, but a texture for each font
  still, and the shader change is needed all the same.
- **An array of pages, a layer each**: nothing is ever turned, but it needs a page index in each glyph and has no WebGL1
  form.
- **Smaller glyphs**: changes the picture.

## Tests

- Quick: two fonts and two qualities in one image, no cells overlapping; growth keeps the image object, the cells and their
  bytes; a turned page leaves old texts whole; a font's arrival redraws; counted uploads for the five cases above.
- Quick: a texture kept with no holder is held again without an upload, and freed on a turn and with the context.
- Medium, native GL and Dawn: a text drawn before a growth and again after it gives the same image; regular and bold in
  one frame; the text images as before. WebGL1 through its own path.

## Risks

- **Recorded draws** hold the old storage after a growth. The shared textures' `version` covers it; the Dawn test proves
  it for a text whose own values did not change.
- **Texel coordinates change `Text.textData`**: whoever writes it without `TextBuilder` must follow. Only the
  builder does in this repository; the changelog says so.

## Decided

One page for all fonts; its texture kept when no label is left; a text that alone fills a page draws placeholders.
