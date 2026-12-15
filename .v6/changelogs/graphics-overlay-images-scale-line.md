## Graphics: the overlay, images and the scale line

- An overlay object that draws nothing (hidden, only picked) no longer costs the overlay's passes and the transparent
  depth they read.
- Images (planes, volume slices) whose texels are all opaque are drawn by the opaque pass alone at alpha 1: a scene with
  one has no transparent pass for it.
- An image or screenshot is cut by the fixed clip of the canvas's camera, as the canvas is.
- Scale line: add `unit` (`auto`, `angstrom`, `nanometer`).
- [Breaking] Headless images show the canvas's marking and what is marked on it; a marking set on the image pass stays.
- Fix `addCylinder` adding degenerate geometry for a cylinder of no length.
