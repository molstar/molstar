# Marking: markers by element, an object's average and status, edges drawn by a pass

## Intent

Hover and selection mark parts of what is drawn; the marking pass (`canvas3d/passes/marking.ts`) draws an edge around
what is marked, and the scene dims or tints by the markers. A mark should cost what it marks and draw an edge a reader
can follow.

## Precedents

- Outline by an ID or mask buffer and an edge filter (screen-space selection outlines in DCC tools and engines): taken,
  a marker image and an edge pass; occluded outlines faded (`ghostEdgeStrength`).

## Decision

### Markers and their aggregates

- **A marker an element** (`tMarker`, a byte an element or an instance), with an object's `markerAverage` (the share of
  marked entries) and `markerStatus` (0 none, a bit pattern everywhere, −1 mixed) standing for the layer where they can
  (`uMarker`).
- **`Visual.mark`** (`repr/visual.ts`) applies an action by ranges, counts the marked instances by range where it has
  `markerInstanceCounts`, and takes a partial average where the action and status tell it
  (`getPartialMarkerAverage`); else it counts the layer (`getMarkersAverage`, a pass over every entry).
- **The scene's average** (`Scene.markerAverage`) gates the pass (`> 0`) and dimming (`< 1`).

### Edges

- **Edges in heights of the image** (`edgeWidth`, `effects.md`, section 1); highlight and select colors and strengths;
  `innerEdgeFactor`; `ghostEdgeStrength` the opacity of edges behind other geometry, a depth-tested pass where it is
  below 1 or dimming.
- **An edge where an unmarked occluder crosses a mark**: where two opposite samples are both marked and one is hidden,
  an edge of the visible sample's kind at full strength (not `ghostEdgeStrength`: it bounds what is seen). Why: the
  outline of what is seen of a mark is closed.
- **Gaps narrower than the edge close**: each sample's coverage is closed (marked coverage within two edge steps on
  both sides, along either axis) before the edge is read, only where the raw coverage differs across the samples; the
  fill is not closed. Why: two edges across a gap narrower than one merge into a lattice, not a boundary.
- **Both on by default, each switchable** (`occluderEdges`, `closeGaps`), compiled in by defines: off, the shaders are
  the plain edge's. Why: a closed, single outline is what a highlight should draw; a viewer may keep the plain edge.

### What hides a mark

- **The depth of the image marked is read, not drawn again**: its opaque depth and, where one was drawn, its front
  transparent layer; with illumination the traced input's. The marking depth pass draws the scene only where that depth
  lacks something of it, or holds what is not of it (the helpers). Why: a hover costs a quad, not a pass over the scene.

## Defaults

As built: edges 0.0019 of the image's height (2 px at 1080), highlight pink and select green at strength 1, ghost edges
at 0.3, inner edges ×1.5, transparent objects below 0.4 opacity hiding marked ones behind them, marked invisible parts
outlined; occluder edges and closed gaps on. **Mock**: none (a design of what stands). **Precedent**: the editors' selection outline.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `edgeWidth` | 0.0019 | 2 px at 1080, a size of the image | CSS pixels (master's `edgeScale`) |
| `ghostEdgeStrength` | 0.3 | what is behind seen, faint | 0 (none), 1 (one pass less) |
| `occluderEdges` | on | the outline of what is seen of a mark closed | off: the plain edge, open where an occluder crosses |
| `closeGaps` | on | no lattice across gaps narrower than an edge | off: an edge each side of every gap; thin unmarked parts outlined |

## Rejected alternatives

- Edges by object (an id an object in the mask): a seam between marked objects is no boundary of the mark; the mask's
  channels are full.
- A wider closing: fills real gaps between separate marks.

- An average kept per action without the layer: right for `EveryLoci` and known statuses, wrong after mixed actions.

## Consequences

- A mark falls to a pass over the object's whole marker layer where no partial average applies and no counts are kept.
- Edges are found in the marker image: touching marked parts share no edge; with `closeGaps`, nor parts nearer than an edge's width.

## Tensions

- An exact average against its cost: the scene needs only `> 0` and `=== 1`.

## Self-check

The claim: a mark costs what it marks. Negated: a mark costs the layer. That world explains a hover of a few slots
costing a long task on a store of millions.

## In the specs

| Decision | Where |
|---|---|
| Markers and their aggregates | marking › 1. Markers |
| Edges: widths, colors, strengths | effects › 1. Params are physical |
| Edges along occluders; narrow gaps closed | marking › 2. Edges |
| What hides a mark | marking › 3. What hides a mark |
