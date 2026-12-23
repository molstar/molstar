## Graphics: representations layered by distance

- `VisualBands` (`@molstar/graphics/repr/visual-bands`): the `lod` ranges of representations that hand over at given
  distances, and what shows at a distance.
- `setParticleLayers`, `clearParticleLayers` (`@molstar/engine/state/helpers/particle-layers`): a particle list shown as
  layers, handing over by distance or over each other, updated in place.
- Particle targets fade their distance range (`lod`) by the copy, or by the fragment (`lodFadeBy`).
- The camera is reset by new content only where it reaches past the old bounds by more than 15% of the smaller radius:
  changing a representation keeps the view.

## Graphics: culling, levels of detail and memory

- `Canvas3D.readDrawnLevels`: the copies in the current view at each level of detail, by the kind of geometry
  (`DrawnLevels`), also of objects culled on the GPU, which `stats.instanceCount` leaves out.
- `Canvas3D.whenLevelsMade`: settles once the finer levels of detail the current view wants are made; with `anew` the
  view is drawn the same however the camera came to it.
- Particle targets drawn as cartoons (WebGPU): farther off than the strips a target is one octahedron, from where its
  reach covers `lodFarPixels` (6 by default), as surfaces are.
- Particle targets are drawn by size class where culled on the GPU: a list of a cell's targets as a cartoon, whole,
  5,458 draw calls → 383.
- `stats.calls` counts the indirect draw calls and those replayed by render bundles (`indirect`, `replayed`,
  `replayedIndirect`).

## Model

- `Particle.create`: a `ParticleList` made by hand, from coordinates and targets.

## Extensions: geometry export

- [Breaking] `RenderObjectExporter` has `addAll`, all objects as they are at the call
- Particle lists drawn by the page store are written; what is removed or rebuilt while a file is written is in it as it
  was at the start.

### Migration

An exporter of your own that implements `RenderObjectExporter` needs `addAll`; both exports call it instead of `add` for
each object, so objects changed while a file is written are taken as they were.
