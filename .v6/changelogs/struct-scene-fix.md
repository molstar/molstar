## Struct*: Scene's extension rows and presets

- An extension's Scene row can show a compact body under it (Assembly symmetry's symmetry select, PAE's Open); the row
  keeps its icon, and its controls never pick the row.
- v5's "Assembly Symmetry" preset is in the preset catalog and menu before the extension loads. It applies the automatic
  look, then the axes and the cluster coloring; on structures the service doesn't cover it keeps the look.
- Assembly symmetry's axes are a node under their structure's Other group, with their params edited in Scene's
  inspector.
- Updates by path (representations, volumes, particles, extension nodes) refuse prototype keys, unknown choices and
  values their param refuses (`struct.representation.bad-value`).
- Model Archive's quality presets are now `ext:model-archive-plddt` and `ext:model-archive-qmean`, so they appear in the
  Preset menu; the old ids still resolve.
