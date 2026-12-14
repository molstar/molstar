# Geometry

The geometries (`geo/geometry/`) and their builders: what a builder adds, what a geometry says of itself to the passes.

## 1. Builders

- **A cylinder of no length adds nothing to a mesh** (`mesh/builder/cylinder.ts`: equal points, a length or a scale of
  0). Why: it has no direction, so its matrix is singular (warned of) and its triangles have no area; callers with
  points that may coincide (a model's atoms) need no check of their own.

## 2. Opaque images

- **What makes an image says whether it is opaque** (`Image.opaque`): every fragment drawn takes the object's alpha,
  since no texel drawn has an alpha below 1 or an iso level cuts the image. It is never read from the texels. Why:
  reading them costs every update, and only the maker knows.
- **At alpha 1 an opaque image is drawn by the opaque pass alone** and counts as opaque in the scene's averages; any
  other is drawn by both the opaque and the transparent pass, each keeping its own fragments. Why: an image counted as
  transparent asks the transparent passes and their depth of a scene with nothing transparent.
- **In its values, not its state** (`imageOpaque`, read with the draw table's facts). Why: the state is made from the
  props alone, and the geometry changes in place.
- **An interpolated alpha within half a texel's step of 1 is 1** (the image shaders, every image without an iso level).
  Why: a division that rounds below 1 would drop an opaque image's fragment from the only pass that draws it. In an
  image with transparent texels (a cutout) such a fragment is drawn by the opaque pass and writes depth, as one of alpha
  1 does: less than a step of 8 bits from opaque, it hides what is behind it, and drawn by the transparent pass it would
  leave holes in the depth of an opaque part.
