## Struct\*: Model Archive's PAE plot

- The PAE box: a small box moves when dragged from its middle (its edges were all grabbed at once and it collapsed to a
  cell); a press off the box clears it; Escape during a drag ends it with the box as it was; a ✕ on the box's top-right
  corner clears it (kept inside the plot at its edge); the crosshair goes when the pointer leaves; no scored stroke on the
  diagonal running past the box; axis numbers no longer drawn over a chain's letter ("80B0").
- `@molstar/ui`: `OverlayButton` (`components/button/button`), a named round chip for a control on a drawing.
- The PAE box's two ranges are drawn in 3D in two tones: aligned in the highlight color, scored in
  `config.interaction.marks.tones.secondary` (default `#e8730c`); the plot's outline, axis bars and summary swatches
  read the same tones.
- Graphics: a marker's bit 4, the highlight's second tone (`MarkerAction.HighlightSecondary` /
  `RemoveHighlightSecondary`, cleared by `Clear`), drawn in the renderer's new `highlightSecondaryColor` where neither
  the highlight nor the select is (WebGL and WebGPU); `LociHighlightManager.highlightSecondary`;
  `MarkerActions.isAdding` / `isRemoving`.
