## Struct\*: Model Archive's PAE plot

- The PAE box: a small box moves when dragged from its middle (its edges were all grabbed at once and it collapsed to a
  cell); a press off the box clears it; Escape during a drag ends it with the box as it was; a ✕ on the box's top-right
  corner clears it (at another corner, or inside the box, where it would cover a handle); the crosshair goes when the pointer leaves; no scored stroke on the
  diagonal running past the box; axis numbers no longer drawn over a chain's letter ("80B0"); a short chain in a big
  complex keeps a number where one fits.
- `@molstar/ui`: `OverlayButton` (`components/button/button`), a named round chip for a control on a drawing.
- Seq\*: `StructureSide.onChannel` (`linkStructure`): a structure viewer's own lit ranges on Seq\*'s highlight channels
  by name; the Struct\* band lights the PAE box's ranges in their tones that way.
- The PAE box's two ranges are drawn in 3D in their tones and stay there while a hover (the plot's crosshair, a
  residue) is drawn over them: aligned `config.interaction.marks.tones.primary` (default `#c026d3`, fuchsia), scored `.secondary`
  (default `#8d6e63`, brown: apart from pLDDT's bands, the highlight and the select); the plot's outline, axis bars and
  summary swatches and the sequence band read the same tones. The marks channel no
  longer takes part in the one 3D highlight (`config.interaction.channels.marks` is gone).
- Graphics: a mark's two tones as marker bits of their own, 8 primary and 4 secondary (`MarkerAction.MarkPrimary` /
  `UnmarkPrimary`, `MarkSecondary` / `UnmarkSecondary`, cleared by `Clear`), drawn in the renderer's new
  `markPrimaryColor` and `markSecondaryColor` under the highlight and the select (WebGL and WebGPU, the marking pass's
  fill and edges too; a seam between a hovered and a selected part no longer reads as a tone there);
  `LociHighlightManager.markTone` / `clearMarkTones`; `MarkerActions.isAdding` / `isRemoving`.
