## Struct\*: forms that read the state as it is

- A representation's Type, Color theme and Size theme list every type and theme that applies to the structure (v5's
  Putty, Backbone, Point, Ellipsoid, Label, Orientation, Plane and Gaussian volume on demand), loaded on pick; the form
  follows a newly loaded type.
- The Unit cell's properties in its inspector (opacity, quality, reference, attachment and the advanced ones).
- Assembly symmetry is one action: Show (or the eye) fetches and draws; the Symmetry picker only with more than one.
- The adaptive selection color is an option (Settings › Marking, "Adapt the selection color"), off by default: the
  mark is the color set.
- A panel whose code fails to load says so instead of staying empty.
- `@molstar/struct-plugin`: `structure.update-unit-cell`; `SceneNodeParams.pending`; `CanvasLook.marking.adaptive`.
