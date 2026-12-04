## Graphics: clip objects and visual sets

- `Clip` objects have an optional `tag` (not used to clip): a clip manager's cut is the objects sharing its tag
  (`RepresentationClip.sameCut`).
- `ClipVolumesShape3D` draws a representation's clip objects as a shape (translucent walls, solid edges);
  `ShapeProvider.transparency` gives a shape per-group transparency (applied by `ShapeRepresentation3D`).
- `VisualSet` (`@molstar/graphics/util/visual-set`) holds representations drawn outside the state tree (gizmos, guides,
  shadow molecules); `InteractivityManager.clickOwners` lets a tool own its representations' clicks.
- The component manager's clip objects (its options) are replaced in place, the representations' own kept; fewer of
  them leave a `none` object holding a place, so a representation's own objects keep their indices.
- A representation moved by its transform keeps its bounds (the camera's near and far planes, culling, picking).
