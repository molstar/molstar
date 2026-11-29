## Struct\*: Model Archive's PAE plot

- The PAE box: a small box moves when dragged from its middle (its edges were all grabbed at once and it collapsed to a
  cell); a press off the box clears it; Escape during a drag ends it with the box as it was; a ✕ on the box's top-right
  corner clears it (kept inside the plot at its edge); the crosshair goes when the pointer leaves; no scored stroke on the
  diagonal running past the box; axis numbers no longer drawn over a chain's letter ("80B0").
- `@molstar/ui`: `OverlayButton` (`components/button/button`), a named round chip for a control on a drawing.
- The PAE box's two ranges are drawn in 3D in their tones and stay there while a hover (the plot's crosshair, a
  residue) is drawn over them: aligned `config.interaction.marks.tones.primary` (default `#f2b400`), scored `.secondary`
  (default `#e8730c`); the plot's outline, axis bars and summary swatches read the same tones. The marks channel no
  longer takes part in the one 3D highlight (`config.interaction.channels.marks` is gone).
- Graphics: a mark's two tones as marker bits of their own, 8 primary and 4 secondary (`MarkerAction.MarkPrimary` /
  `UnmarkPrimary`, `MarkSecondary` / `UnmarkSecondary`, cleared by `Clear`), drawn in the renderer's new
  `markPrimaryColor` and `markSecondaryColor` under the highlight and the select (WebGL and WebGPU, the marking pass's
  fill and edges too); `LociHighlightManager.markTone` / `clearMarkTones`; `MarkerActions.isAdding` / `isRemoving`.
