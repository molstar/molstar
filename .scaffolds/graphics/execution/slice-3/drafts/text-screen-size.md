# Draft: text sized in screen pixels

For [text](../../../design/text.md); folded into it when agreed.

## X1: `screenSize` on text

`Text.Params.screenSize`: CSS pixels a unit of the text's size at any zoom; 0 (the default) world units, as today. The
same name, unit and meaning as `Mesh.Params.screenSize` (`geo/geometry/mesh/mesh.ts:738`), a `uScreenSize` value
updated with the props. Why: one meaning for one name across geometries; a host labelling many objects sets a size a
person reads, not a size the camera changes.

## X2: both shaders

Where `uScreenSize > 0` the glyph's scale is `uScreenSize` times the world size of a CSS pixel at the label's depth
(perspective: by `-mvPosition.z`; orthographic: by the camera's scale), as the mesh's position chunk computes it, in
`text.vert.ts` (the commented `FIXED_SIZE` sketch at `:79–85` replaced) and `text.wgsl.ts` (`:80–83`). The offsets scale
with it; the background plane too.

## X3: bounds

Screen-sized text reaches further than its world bounds when far: the overlay layer's depth range reads `uScreenSize`
already (`canvas3d/helper/overlay-helper.ts:130–150`); in the scene the object's bounding sphere is grown as Gate 0
question 4 answers.

## Defaults

`screenSize` 0: every label as today. Set: a label's glyph height is `screenSize × size` CSS pixels at any distance, the
same in light and dark, at the widest and closest view; crowded labels overlap as world-sized ones do.

## Tests

- Quick: the values carry `uScreenSize`; the GLSL and WGSL compile in the shader tests.
- Dawn and native GL: a label drawn at distances d and 2d: its height in pixels equal (±1 px) with `screenSize` 12,
  halved with 0.
