# Marking

Hover and selection mark parts of what is drawn: a marker an element, an object's aggregates standing for its layer
(`repr/visual.ts` `Visual.mark`, `geo/geometry/marker-data.ts`), edges drawn by the marking pass
([effects.md](effects.md) §1).

## 1. Markers

- **A marker an element** (`tMarker`, a byte an element or an instance); an object's `markerAverage` (the share of
  marked entries) and `markerStatus` (0 none, a bit pattern everywhere, -1 mixed) stand for the layer where they can
  (`uMarker`). Why: the scene reads only whether the average is above 0 (the pass) and whether it is 1 (dimming).
- **No layer until something is marked**: `createMarkers` gives zeros shared by all layers (`getSharedZeros`, never
  written, let go with the last that reads them); `Visual.mark` gives a layer an array of its own as it first writes to
  it, kept until `createMarkers` is called again. A merged object is laid out with one element where no member has its
  own, and with every member's part at the first that gets one; that layer stays until the object is laid out again, its
  bytes on the GPU also after. An object not merged holds its zeros on the GPU (an expanded one reads them where a copy
  is marked). On the page store the same ([particle-store.md](particle-store.md) §4). Why: a byte an instance a layer,
  90 MB on the GPU and as much in the page for the yeast cell's three, for a scene nothing is marked in.
- **Bindings as if it were made** (`DataArray.expected`): the merged object's layers go to the data pages they are in
  with the markers made, and one that would not fit is refused at once. Why: another layout is another program, so an
  object would be missing for some frames as something of it is first marked.
- **A mark costs what it marks**: `Visual.mark` applies an action by ranges and reads the ranges alone; it counts the
  marked instances by range where the layer has `markerInstanceCounts`.
- **The average from a count where kept**: a layer that carries `markedCount` (its marked entries) has it kept by
  `Visual.mark` (each range read before and after the action) and its average that count's share, exact; its owner keeps
  the count wherever it writes the markers otherwise. Without it, the average is the action's where it tells it, else
  counted over the layer (`getMarkersAverage`). Why: a mark of a few entries of a layer of millions is otherwise a pass
  over all of them.
- **Status from the count**: a count of 0 is status 0; a known status where the action tells it, else -1.

## 2. Edges

- **Dimming at silhouettes**: a resolved pixel of an opaque object on a solid background already contains its coverage.
  Resolve the dim colour against the same background before blending at the requested strength. Weighting the blend by
  coverage again leaves a rim of the original colour.
- The dim texture's alpha is area, independent of opacity and fog. SMAA blends that area linearly and RGB with exponent
  2.2. Keep the attenuation in red relative to that area's encoded value. A jitter sample just outside the silhouette
  contributes the background, within one texel of the silhouette. Four bilinear reads at the pixel corners cover all
  eight neighbours without crossing the view bounds.
- Keep the regular overlay where a mark or a transparent layer contributes, and where the background cannot be inferred
  (transparent output, an underlay, a background effect or an outline).
- **An edge where the marked coverage changes**: the marking pass's overlay reads the mask (red 0 where marked) at four
  texels `uEdgeScale` apart; marked parts that touch are one region, with no edge between them, and a mark's kind
  colours an edge but makes none. Why: the outline is of what is marked, not of each part.
- **A gap narrower than the edge is closed** (`MarkingParams.closeGaps`, on by default): a sample is marked where marked
  coverage lies within two `uEdgeScale` steps on both sides of it, along either axis (half covered counts), before the
  edge is read; wider gaps keep an edge on each side, and the fill is not closed. It reads up to three `uEdgeScale`
  steps out of the pixel, clamped to the view's sides ([effects.md](effects.md) §5). Why: two edges across a narrower
  gap merge into one line, a lattice between marked parts.
- **An edge where an unmarked occluder crosses a mark** (`MarkingParams.occluderEdges`, on by default): where two
  opposite samples are both marked and one is hidden (the mask's green) and the other not, an edge of the visible
  sample's kind, at full strength, its inner side the visible mark's (`innerEdgeFactor`). Why: the outline of what is
  seen of a mark is closed.
- **Hidden edges at `ghostEdgeStrength`**: a mark's silhouette behind other geometry; without the depth test
  (`ghostEdgeStrength` 1, no dimming) every marked texel reads hidden, so no occluder edge is drawn and the whole
  silhouette is; the closing still applies. Why: what is behind is seen only as much as asked.
- **The two options are on by default, each can be turned off**: off, the overlay is compiled without them (the defines
  `dMarkingCloseGaps`, `dMarkingOccluderEdges`), the edges as the coverage alone draws them; a change rebuilds the
  overlay's program. They are marking params, so the canvas settings list them with the other marking params (the
  classic UI's settings panel, Marking). Why on: the outline of what is seen of a mark is closed and single; why
  switchable: a viewer may keep the plain edge (a thin unmarked part between marked ones, outlined only without the
  closing).

## 3. What hides a mark

- **The scene's depth is read, not drawn again** (`MarkingPass.getSceneDepth`): the base image's opaque depth and, where
  unmarked transparent objects are less transparent than `transparentThreshold`, its front transparent layer. With
  illumination these are the depths of the traced input, for all the iterations that add to it. Why: drawn again, the
  scene costs a hover as much as one of the image's own passes over it; read, a quad.
- **Drawn again only where that depth lacks something or holds too much**: no depth texture (packed), direct volumes,
  transparent objects that hide marks or are dimmed and no transparent layer drawn, dimming over shifted samples (the
  farthest of four texels erodes the silhouettes), and with illumination the debug or pointer helpers on (they draw into
  the input's depth, and would hide marks).
- **Shifted by the jitter it was drawn with** (`opaqueDepthJitter`): a sample of the layer reads the depth where its own
  jitter puts the pixel, the farthest of the four texels around. A traced input has its sample's jitter. Why: edges of
  what is in front would be up to a pixel off in every sample.
- **An image's marks take each sample with the input of its jitter, a canvas's one an iteration.** Read unshifted, the
  depth hides a mark to the pixel. Why not on a canvas: with 32 iterations and 4 samples its marks would stay jagged for
  24 frames; edges of what is in front are up to a pixel off in 3 of the 4, as without illumination and as of marks made
  at rest.
