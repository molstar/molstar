## Graphics

- Labels of every font draw from one glyph texture per graphics context, which grows with the glyphs used, instead of a
  43 MB atlas and texture for each font: a first label 43.1 → 2.1 MB on the GPU and on the CPU, with a second font 86.2
  → 4.2 MB. A label that comes back after the last one went (a hover label) uploads nothing (it uploaded 43.1 MB), and a
  full texture is replaced for the text that does not fit instead of drawing placeholders from then on
- `FontAtlas.texture` is the image shared by every font, and the texture coordinates in `Text.textData` are in its
  texels (negative for a background): code that writes `textData` without `TextBuilder` gives them so.
  `TextureSpecOptions.texels` has a texture of a renderable schema sampled that way; `TextureImage.kept` keeps a shared
  texture without a holder
